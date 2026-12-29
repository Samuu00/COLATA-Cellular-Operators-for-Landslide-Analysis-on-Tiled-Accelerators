#include <omp.h>
#include <algorithm>
#include <chrono>
#include <limits>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <vector>

#include "colata/AsciiGrid.hpp"
#include "colata/Config.hpp"
#include "colata/CpuBackend.hpp"
#include "colata/Decomposition.hpp"
#include "colata/Mpi.hpp"
#include "colata/Scenario.hpp"
#include "colata/Metrics.hpp"
#include "colata/Simulation.hpp"

#ifdef COLATA_WITH_CUDA
#include "colata/CudaBackend.cuh"
#include "colata/DeviceSelect.hpp"
#endif

namespace {
    constexpr const char* kUsage =
        "uso: colata run --config <file.cfg> [--chiave valore | --chiave=valore ...]\n"
        "     gli argomenti sovrascrivono le chiavi del file (es. --steps 500 --output_dir out/)\n";

    // h (o hMax) con la geometria del DEM; le celle nodata del DEM restano nodata. Il valore è sempre -9999:
    // quello del DEM potrebbe essere 0, che qui è uno spessore valido.
    colata::AsciiGrid asGrid(const colata::AsciiGrid& dem, std::span<const colata::Real> values) {
        colata::AsciiGrid out = dem;
        out.hasNoData = true;
        out.nodata = -9999;
        for (std::size_t i = 0; i < out.values.size(); ++i)
            out.values[i] = dem.hasNoData && dem.values[i] == static_cast<colata::Real>(dem.nodata) ? colata::Real(-9999) : values[i];
        return out;
    }

    // Righe da scrivere sul rank 0 con la geometria del DEM.
    void writeField(const std::filesystem::path& file, const colata::AsciiGrid& dem, std::span<const colata::Real> values){
        colata::writeAsciiGrid(file, asGrid(dem, values));
    }

    // Modo dominio: una simulazione, una striscia di righe per rank.
    template <class Backend>
    void runDomainMode(const colata::RunConfig& cfg, const colata::CommInfo& ci, MPI_Comm comm){
        using namespace colata;
        const bool root = ci.rank == 0;

        // Solo il rank 0 legge i file; gli altri ricevono la loro striscia.
        AsciiGrid dem;
        InitialState init;
        double head[3] = {0, 0, 0};  // righe, colonne, cella
        if(root){
            dem = readAsciiGrid(cfg.dem);
            const AsciiGrid source = readAsciiGrid(cfg.source);
            init = makeInitialState(dem, source);
            if(std::ranges::all_of(init.h, [](Real h){ return h == 0; }))
                throw std::runtime_error(cfg.source.string() + ": la sorgente è vuota o cade tutta su celle nodata del DEM");
            if(init.droppedThickness > 0)
                std::cerr << "attenzione: " << init.droppedThickness * dem.cellSize * dem.cellSize
                          << " m3 di sorgente cadono su celle nodata del DEM e sono scartati\n";
            if(ci.size > init.grid.globalRows)
                throw std::runtime_error("più rank (" + std::to_string(ci.size) + ") che righe (" + std::to_string(init.grid.globalRows) + ")");
            head[0] = init.grid.globalRows;
            head[1] = init.grid.cols;
            head[2] = init.grid.cellSize;
        }
        MPI_Bcast(head, 3, MPI_DOUBLE, 0, comm);

        Grid global;
        global.globalRows = global.localRows = static_cast<int>(head[0]);
        global.cols = static_cast<int>(head[1]);
        global.cellSize = static_cast<Real>(head[2]);
        global.nodata = std::numeric_limits<Real>::lowest();
        const Grid g = localGrid(global, ci.rank, ci.size);

        const std::vector<Real> z = scatterRows(init.z, global.globalRows, global.cols, comm);
        const std::vector<Real> h = scatterRows(init.h, global.globalRows, global.cols, comm);
        Backend backend(g);
        backend.upload(g, z, h);
        if(root) std::filesystem::create_directories(cfg.outputDir);

        std::vector<Real> hLocal(h.size()), hMaxLocal(h.size());
        std::vector<Real> hFull, hMaxFull;
        if(root) hFull.resize(init.h.size()), hMaxFull.resize(init.h.size());
        auto snapshot = [&](int step){  // collettiva: la chiamano tutti i rank
            backend.download(g, hLocal, hMaxLocal);
            gatherRows(hLocal, hFull, global.globalRows, global.cols, comm);
            if(root){
                char name[32];
                std::snprintf(name, sizeof name, "h_%06d.asc", step);
                writeField(cfg.outputDir / name, dem, hFull);
            }
        };

        if(root)
            std::cout << "griglia " << global.globalRows << " x " << global.cols << ", " << cfg.steps << " passi, p_r = " << cfg.params.p_r
                      << ", p_epsilon = " << cfg.params.p_epsilon << ", rank = " << ci.size << ", thread = " << omp_get_max_threads() << '\n';
        const RunResult result = runDomain(backend, g, cfg, snapshot, comm);

        backend.download(g, hLocal, hMaxLocal);
        gatherRows(hLocal, hFull, global.globalRows, global.cols, comm);
        gatherRows(hMaxLocal, hMaxFull, global.globalRows, global.cols, comm);
        if(!root) return;
        writeField(cfg.outputDir / "h_final.asc", dem, hFull);
        writeField(cfg.outputDir / "h_max.asc", dem, hMaxFull);
        writeStepCsv(cfg.outputDir / "steps.csv", result.history);

        const StepTotals& first = result.history.front().totals;
        const StepTotals& last = result.history.back().totals;
        double compute = 0, halo = 0;
        for(const StepRecord& r : result.history) compute += r.secondsCompute, halo += r.secondsHalo;
        std::cout << "passi eseguiti: " << result.stepsDone << (result.stoppedEarly ? " (arresto per deflusso)" : "")
                  << "\nmassa iniziale " << first.mass << ", finale " << last.mass << ", errore relativo "
                  << (first.mass > 0 ? (last.mass - first.mass) / first.mass : 0.0) << "\ncelle attive " << last.activeCells
                  << ", tempo di calcolo " << compute << " s, di halo " << halo << " s\n";
    }

    // Modo scenari: ogni rank simula scenari diversi sulla zona intera.
    template <class Backend>
    void runScenarioMode(const colata::RunConfig& cfg, const colata::CommInfo& ci, MPI_Comm comm){
        using namespace colata;
        const bool root = ci.rank == 0;

        AsciiGrid dem;
        Terrain terrain;
        if(root){
            dem = readAsciiGrid(cfg.dem);
            if(cfg.trails.empty()) terrain = makeTerrain(dem, nullptr);
            else{
                const AsciiGrid trails = readAsciiGrid(cfg.trails);
                terrain = makeTerrain(dem, &trails);
            }
        }
        broadcastTerrain(terrain, comm);
        // Gli scenari li legge solo il rank 0, come DEM e sentieri: in cloud gli altri nodi possono non vedere il
        // file. Un errore di lettura sul rank 0 ferma tutti con MPI_Abort (main), prima di questa collettiva.
        static_assert(std::is_trivially_copyable_v<Scenario>);
        std::vector<Scenario> scenarios;
        if(root) scenarios = readScenarios(cfg.scenarios, cfg.params);
        int count = static_cast<int>(scenarios.size());
        MPI_Bcast(&count, 1, MPI_INT, 0, comm);
        scenarios.resize(static_cast<std::size_t>(count));
        MPI_Bcast(scenarios.data(), static_cast<int>(scenarios.size() * sizeof(Scenario)), MPI_BYTE, 0, comm);

        Backend backend(terrain.grid);
        if(root){
            std::filesystem::create_directories(cfg.outputDir);
            std::cout << "zona " << terrain.grid.globalRows << " x " << terrain.grid.cols << ", " << scenarios.size() << " scenari, "
                      << cfg.steps << " passi al massimo, rank = " << ci.size << ", thread = " << omp_get_max_threads() << '\n';
        }

        const auto t0 = std::chrono::steady_clock::now();
        const ScenarioOutput out = runScenarios(backend, terrain, cfg, scenarios, comm);
        if(!root) return;

        writeScenarioCsv(cfg.outputDir / "scenarios.csv", out.results);
        std::vector<Real> counts(out.reachCount.begin(), out.reachCount.end());
        writeField(cfg.outputDir / "reach_count.asc", dem, counts);
        writeField(cfg.outputDir / "h_max_all.asc", dem, out.hMaxAll);

        long border = 0;
        for(const ScenarioResult& r : out.results) border += r.touchedBorder;
        std::cout << "scenari simulati: " << out.results.size() << ", che toccano il bordo della zona: " << border
                  << ", tempo " << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << " s\n";
        if(border > 0) std::cout << "attenzione: il margine della zona è troppo stretto per questi scenari, va allargato\n";
    }

    template <class Backend>
    void runMode(const colata::RunConfig& cfg, const colata::CommInfo& ci, MPI_Comm comm){
        if(cfg.mode == colata::RunConfig::Mode::Domain) runDomainMode<Backend>(cfg, ci, comm);
        else runScenarioMode<Backend>(cfg, ci, comm);
    }

    int run(int argc, const char* const* argv){
        using namespace colata;
        KeyValues args = parseArgs(argc, argv);
        const auto configIt = args.find("config");
        if(configIt == args.end()) throw std::runtime_error("manca --config");
        const std::filesystem::path configFile = configIt->second;
        args.erase(configIt);

        const RunConfig cfg = loadConfig(configFile, args);
        if(cfg.threads > 0) omp_set_num_threads(cfg.threads);

        const CommInfo ci = commInfo(MPI_COMM_WORLD);
        if(cfg.backend == RunConfig::Backend::Cpu){
            runMode<CpuBackend>(cfg, ci, MPI_COMM_WORLD);
        }else{
        #ifdef COLATA_WITH_CUDA
            selectDevice(localRank(MPI_COMM_WORLD));  // prima di ogni altra chiamata CUDA
            runMode<CudaBackend>(cfg, ci, MPI_COMM_WORLD);
        #else
            throw std::runtime_error("backend = cuda: questa build è senza CUDA (usare i preset cuda-*)");
        #endif
        }
        return 0;
    }
}

int main(int argc, char** argv){
    if(argc < 2 || std::string_view(argv[1]) != "run"){
        std::cerr << kUsage;
        return 2;
    }
    try{
        colata::MpiEnv mpi(argc, argv);
        try{
            return run(argc - 2, argv + 2);
        }catch(const std::exception& e){
            const colata::CommInfo ci = colata::commInfo(MPI_COMM_WORLD);
            if(ci.size == 1){
                std::cerr << "errore: " << e.what() << '\n';
                return 1;  // MpiEnv chiude MPI normalmente
            }
            // Un rank che si ferma lascerebbe gli altri in attesa in una collettiva: si abortisce tutto.
            std::cerr << "errore (rank " << ci.rank << "): " << e.what() << '\n';
            MPI_Abort(MPI_COMM_WORLD, 1);
            return 1;
        }
    }catch(const std::exception& e){  // MPI_Init_thread senza il supporto ai thread richiesto
        std::cerr << "errore: " << e.what() << '\n';
        return 1;
    }
}
