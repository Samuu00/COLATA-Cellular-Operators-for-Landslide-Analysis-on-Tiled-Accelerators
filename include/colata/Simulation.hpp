#pragma once

#include <mpi.h>

#include <algorithm>
#include <chrono>
#include <functional>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "AsciiGrid.hpp"
#include "Backend.hpp"
#include "Config.hpp"
#include "Decomposition.hpp"
#include "Grid.hpp"
#include "Halo.hpp"
#include "Metrics.hpp"
#include "Mpi.hpp"
#include "Neighborhood.hpp"
#include "Scenario.hpp"

namespace colata{
    // Il DEM come lo vede il simulatore: nodata interno, geografia e (facoltativo) maschera dei sentieri.
    struct Terrain{
        Grid grid;
        Georef geo;
        std::vector<Real> z;
        std::vector<unsigned char> trails;  // vuoto se non ci sono sentieri; altrimenti 1 = sentiero
    };

    Terrain makeTerrain(const AsciiGrid& dem, const AsciiGrid* trails);
    void broadcastTerrain(Terrain& t, MPI_Comm comm);

    struct InitialState{
        Grid grid;
        std::vector<Real> z, h;
        double droppedThickness = 0;  // spessore di sorgente caduto su celle nodata, quindi scartato [m · celle]
    };

    InitialState makeInitialState(const AsciiGrid& dem, const AsciiGrid& source);

    struct RunResult{
        int stepsDone = 0;
        bool stoppedEarly = false;
        std::vector<StepRecord> history;
    };

    // Totali dell'intero dominio: somme per riga di ogni rank, messe insieme da tutti nello stesso ordine
    // (riga 0..globalRows-1). Il risultato è lo stesso con qualsiasi numero di rank, bit per bit, e uguale su tutti.
    // Non si passa a MPI_Allreduce: sommare i parziali dei rank cambia l'ordine delle addizioni e quindi i bit.
    template <ModelBackend B>
    StepTotals globalTotals(const B& backend, const Grid& g, const ModelParams& p, MPI_Comm comm){
        const CommInfo ci = commInfo(comm);
        if(ci.size == 1) return backend.reduce(g, p);  // stesso ordine, senza allocare (modo scenari: ogni passo)

        std::vector<RowTotals> local(static_cast<std::size_t>(g.localRows));
        backend.rowTotals(g, p, local);

        std::vector<int> counts, displs;
        for(int r = 0; r < ci.size; ++r){
            const Strip s = stripOf(r, ci.size, g.globalRows);
            counts.push_back(static_cast<int>(s.rows * sizeof(RowTotals)));
            displs.push_back(static_cast<int>(s.firstRow * sizeof(RowTotals)));
        }
        std::vector<RowTotals> all(static_cast<std::size_t>(g.globalRows));
        MPI_Allgatherv(local.data(), counts[ci.rank], MPI_BYTE, all.data(), counts.data(), displs.data(), MPI_BYTE, comm);
        return sumRows(all);
    }

    template <ModelBackend B>
    RunResult runDomain(B& backend, const Grid& g, const RunConfig& cfg, const std::function<void(int step)>& onSnapshot = {},
                        MPI_Comm comm = MPI_COMM_SELF){
        using Clock = std::chrono::steady_clock;
        auto seconds = [](Clock::time_point a, Clock::time_point b){ return std::chrono::duration<double>(b - a).count(); };

        // Una striscia diversa da quella di stripOf sfaserebbe halo e riduzioni tra i rank senza errori visibili.
        if(const CommInfo ci = commInfo(comm); ci.size > 1){
            const Strip s = stripOf(ci.rank, ci.size, g.globalRows);
            if(s.firstRow != g.firstRow || s.rows != g.localRows)
                throw std::invalid_argument("runDomain: la Grid non è la striscia di questo rank (usare localGrid)");
        }

        auto halo = [&](HaloField field){
            exchangeHalo(g, backend.haloRows(g, field), comm);
            backend.commitHalo(g, field);
        };

        RunResult result;
        halo(HaloField::Elevation);  // z non cambia: una volta sola
        result.history.push_back({0, globalTotals(backend, g, cfg.params, comm), 0.0, 0.0});

        double secondsCompute = 0, secondsHalo = 0;
        for(int step = 1; step <= cfg.steps; ++step){
            auto t0 = Clock::now();
            halo(HaloField::Thickness);
            auto t1 = Clock::now();
            backend.computeOutflows(g, cfg.params, 0, g.localRows);
            auto t2 = Clock::now();
            halo(HaloField::OutflowsSouthNorth);
            auto t3 = Clock::now();
            backend.updateThickness(g, 0, g.localRows);
            backend.swapThickness();
            auto t4 = Clock::now();
            secondsHalo += seconds(t0, t1) + seconds(t2, t3);
            secondsCompute += seconds(t1, t2) + seconds(t3, t4);
            result.stepsDone = step;

            const bool record = step % cfg.reduceEvery == 0 || step == cfg.steps;
            StepTotals t;
            if(record){
                const auto r0 = Clock::now();
                t = globalTotals(backend, g, cfg.params, comm);
                secondsCompute += seconds(r0, Clock::now());  // con più rank include l'Allgatherv
            }

            if(cfg.snapshotEvery > 0 && step % cfg.snapshotEvery == 0 && onSnapshot) onSnapshot(step);

            if(record){
                result.history.push_back({step, t, secondsCompute, secondsHalo});
                secondsCompute = 0;
                secondsHalo = 0;

                if(t.totalOutflow < cfg.stopOutflowEpsilon){
                    result.stoppedEarly = true;
                    break;
                }
            }
        }
        return result;
    }

    // Risultato aggregato del modo scenari. Pieno solo sul rank 0 (negli altri vuoto).
    struct ScenarioOutput{
        std::vector<ScenarioResult> results;  // ordinati per id
        std::vector<int> reachCount;          // per cella: quanti scenari la raggiungono (hMax > reachThreshold)
        std::vector<Real> hMaxAll;            // per cella: il massimo di hMax su tutti gli scenari
    };

    // Il rank r simula gli scenari di posizione i ≡ r (mod size) sulla zona intera, senza halo. Il backend è costruito
    // su terrain.grid. Alla fine i conteggi (interi) si sommano e i massimi si prendono: il risultato non dipende
    // dal numero di rank.
    template <ModelBackend B>
    ScenarioOutput runScenarios(B& backend, const Terrain& t, const RunConfig& cfg, std::span<const Scenario> scenarios, MPI_Comm comm){
        using Clock = std::chrono::steady_clock;
        const CommInfo ci = commInfo(comm);
        const Grid& g = t.grid;
        const std::size_t cells = t.z.size();
        const int rows = g.globalRows, cols = g.cols;
        const bool hasTrails = !t.trails.empty();

        // Sorgenti di TUTTI gli scenari, controllate subito da ogni rank (costano poco): un errore si vede all'inizio,
        // non dopo ore di calcolo, ed è lo stesso su tutti i rank, qualunque sia quello a cui tocca lo scenario.
        std::vector<std::vector<std::size_t>> sources;
        for(const Scenario& s : scenarios){
            sources.push_back(sourceCells(s, t.geo, t.z, g.nodata));
            if(sources.back().empty())
                throw std::runtime_error("scenario " + std::to_string(s.id) + ": nessuna cella valida nel raggio della sorgente (fuori dalla zona o su nodata)");
        }

        std::vector<Real> z = t.z, h(cells, Real(0)), hFinal(cells), hMax(cells), hMaxAll(cells, Real(0));
        std::vector<int> reach(cells, 0);
        std::vector<ScenarioResult> mine;

        // Bordo della zona: le celle del rettangolo esterno e quelle valide con un vicino nodata (un DEM ritagliato
        // con margine nodata, o il mare). Lì la colata si ferma contro un muro: il risultato è troncato.
        std::vector<unsigned char> edge(cells, 0);
        for(int r = 0; r < rows; ++r)
            for(int c = 0; c < cols; ++c){
                const std::size_t idx = static_cast<std::size_t>(r) * cols + c;
                bool e = r == 0 || r == rows - 1 || c == 0 || c == cols - 1;
                for(int n = 0; n < kNeighbors && !e; ++n)
                    e = t.z[static_cast<std::size_t>(r + dRow(n)) * cols + (c + dCol(n))] == g.nodata;
                edge[idx] = e;
            }

        for(std::size_t i = static_cast<std::size_t>(ci.rank); i < scenarios.size(); i += static_cast<std::size_t>(ci.size)){
            const Scenario& s = scenarios[i];
            const std::vector<std::size_t>& src = sources[i];
            const auto t0 = Clock::now();

            // La sorgente si sottrae dalla quota prima del primo passo (MASTER_PLAN §2.1).
            for(const std::size_t c : src){
                h[c] = s.thickness;
                z[c] = t.z[c] - s.thickness;
            }
            backend.upload(g, z, h);

            RunConfig scenarioCfg = cfg;
            scenarioCfg.params = s.params;
            const RunResult run = runDomain(backend, g, scenarioCfg, {}, MPI_COMM_SELF);
            backend.download(g, hFinal, hMax);

            ScenarioResult row;
            row.id = s.id;
            row.steps = run.stepsDone;
            row.finalMass = run.history.back().totals.mass;
            for(int r = 0; r < rows; ++r){
                for(int c = 0; c < cols; ++c){
                    const std::size_t idx = static_cast<std::size_t>(r) * cols + c;
                    hMaxAll[idx] = std::max(hMaxAll[idx], hMax[idx]);
                    if(!(hMax[idx] > cfg.reachThreshold)) continue;
                    ++reach[idx];
                    ++row.invadedCells;
                    if(hasTrails && t.trails[idx]) ++row.trailCellsHit;
                    if(edge[idx]) row.touchedBorder = 1;
                }
            }

            // Ripristino esatto: z si copia dall'originale, non si rifà "+ thickness" (z - h + h può differire da z).
            for(const std::size_t c : src){
                h[c] = Real(0);
                z[c] = t.z[c];
            }
            row.seconds = std::chrono::duration<double>(Clock::now() - t0).count();
            mine.push_back(row);
        }

        ScenarioOutput out;
        if(ci.size == 1){
            out.results = std::move(mine);
            out.reachCount = std::move(reach);
            out.hMaxAll = std::move(hMaxAll);
        }else{
            const int n = static_cast<int>(cells);
            const bool root = ci.rank == 0;
            MPI_Reduce(root ? MPI_IN_PLACE : reach.data(), reach.data(), n, MPI_INT, MPI_SUM, 0, comm);
            MPI_Reduce(root ? MPI_IN_PLACE : hMaxAll.data(), hMaxAll.data(), n, mpiReal(), MPI_MAX, 0, comm);

            const int bytes = static_cast<int>(mine.size() * sizeof(ScenarioResult));
            std::vector<int> counts(static_cast<std::size_t>(ci.size)), displs(static_cast<std::size_t>(ci.size), 0);
            MPI_Gather(&bytes, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, comm);
            std::vector<ScenarioResult> all;
            if(root){
                int total = 0;
                for(int r = 0; r < ci.size; ++r){
                    displs[r] = total;
                    total += counts[r];
                }
                all.resize(static_cast<std::size_t>(total) / sizeof(ScenarioResult));
            }
            MPI_Gatherv(mine.data(), bytes, MPI_BYTE, all.data(), counts.data(), displs.data(), MPI_BYTE, 0, comm);
            if(root){
                out.results = std::move(all);
                out.reachCount = std::move(reach);
                out.hMaxAll = std::move(hMaxAll);
            }
        }
        std::ranges::sort(out.results, {}, &ScenarioResult::id);
        return out;
    }
}
