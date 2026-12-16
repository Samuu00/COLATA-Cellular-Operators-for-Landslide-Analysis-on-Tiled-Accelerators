#include <gtest/gtest.h>
#include <omp.h>

#include <cmath>
#include <cstdlib>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

#include "colata/CpuBackend.hpp"
#include "colata/Simulation.hpp"

using namespace colata;

namespace {
    // 1e-12 è il checkpoint di M1 in double; in float si scala con la precisione.
    constexpr double kMassTolerance = sizeof(Real) == 8 ? 1e-12 : 1e-3;

    AsciiGrid makeGrid(int rows, int cols, Real value = 0) {
        AsciiGrid g;
        g.rows = rows;
        g.cols = cols;
        g.cellSize = 10;
        g.hasNoData = true;
        g.values.assign(static_cast<std::size_t>(rows) * cols, value);
        return g;
    }

    Real& at(AsciiGrid& g, int r, int c) { return g.values[static_cast<std::size_t>(r) * g.cols + c]; }

    struct SimRun {
        RunResult result;
        std::vector<Real> h, hMax;
        int cols;
        Real hAt(int r, int c) const { return h[static_cast<std::size_t>(r) * cols + c]; }
        Real maxAt(int r, int c) const { return hMax[static_cast<std::size_t>(r) * cols + c]; }
    };

    RunConfig makeRun(int steps) {
        RunConfig cfg;
        cfg.steps = steps;
        cfg.params = {Real(0.5), Real(0.001)};
        return cfg;
    }

    // Ogni caso controlla anche la massa a ogni passo, h ≥ 0 e hMax ≥ h.
    SimRun simulate(const AsciiGrid& dem, const AsciiGrid& source, const RunConfig& cfg) {
        const InitialState s = makeInitialState(dem, source);
        CpuBackend b(s.grid);
        b.upload(s.grid, s.z, s.h);
        SimRun run{runDomain(b, s.grid, cfg), std::vector<Real>(s.h.size()), std::vector<Real>(s.h.size()), dem.cols};
        b.download(s.grid, run.h, run.hMax);

        const double m0 = run.result.history.front().totals.mass;
        EXPECT_GT(m0, 0);
        for (const StepRecord& rec : run.result.history)
            EXPECT_NEAR(rec.totals.mass, m0, kMassTolerance * m0) << "passo " << rec.step;
        for (std::size_t i = 0; i < run.h.size(); ++i) {
            // Con p_epsilon = 0 resta un residuo di arrotondamento sulla massa della cella, non sulla quota.
            EXPECT_GE(run.h[i], cfg.params.p_epsilon > 0 ? Real(0) : -std::numeric_limits<Real>::epsilon() * Real(0.1));
            EXPECT_GE(run.hMax[i], run.h[i]);
        }
        return run;
    }
}

// Scende verso sud di 10 m per riga, sorgente di 2 m: a monte non può arrivare niente.
TEST(Synthetic, InclinedPlaneFlowsDownOnly) {
    AsciiGrid dem = makeGrid(30, 11), src = makeGrid(30, 11);
    for (int r = 0; r < 30; ++r)
        for (int c = 0; c < 11; ++c) at(dem, r, c) = Real(1000 - 10 * r);
    at(src, 8, 5) = 2;

    const SimRun run = simulate(dem, src, makeRun(15));
    for (int r = 0; r < 8; ++r)
        for (int c = 0; c < 11; ++c) EXPECT_EQ(run.maxAt(r, c), 0) << r << ',' << c;
    EXPECT_EQ(run.maxAt(8, 5), 2);  // hMax comprende lo stato iniziale
    EXPECT_LT(run.hAt(8, 5), Real(0.01));
    EXPECT_GT(run.maxAt(12, 5), 0);  // il fronte è sceso
    for (int c = 0; c < 11; ++c) EXPECT_EQ(run.maxAt(24, c), 0);  // al massimo una riga per passo: 8 + 15 = 23
}

// Paraboloide: il materiale scivola da metà versante e si ferma nella conca.
TEST(Synthetic, BasinKeepsMaterialInside) {
    AsciiGrid dem = makeGrid(21, 21), src = makeGrid(21, 21);
    for (int r = 0; r < 21; ++r)
        for (int c = 0; c < 21; ++c) at(dem, r, c) = Real((r - 10) * (r - 10) + (c - 10) * (c - 10));
    at(src, 5, 10) = 3;

    RunConfig cfg = makeRun(5000);
    cfg.stopOutflowEpsilon = Real(1e-6);
    const SimRun run = simulate(dem, src, cfg);
    if (sizeof(Real) == 8) {
        EXPECT_TRUE(run.result.stoppedEarly);
    }

    double inside = 0, total = 0;
    for (int r = 0; r < 21; ++r)
        for (int c = 0; c < 21; ++c) {
            total += run.hAt(r, c);
            if (std::abs(r - 10) <= 2 && std::abs(c - 10) <= 2) inside += run.hAt(r, c);
            if (r == 0 || c == 0 || r == 20 || c == 20) {
                EXPECT_EQ(run.maxAt(r, c), 0);
            }
        }
    EXPECT_GT(inside / total, 0.99);
}

TEST(Synthetic, SymmetricInputGivesSymmetricOutput) {
    constexpr int n = 31;
    AsciiGrid dem = makeGrid(n, n), src = makeGrid(n, n);
    for (int r = 0; r < n; ++r)
        for (int c = 0; c < n; ++c) at(dem, r, c) = Real(500 - 2 * std::hypot(r - 15.0, c - 15.0));
    for (int r = 14; r <= 16; ++r)
        for (int c = 14; c <= 16; ++c) at(src, r, c) = 4;

    const SimRun run = simulate(dem, src, makeRun(60));
    const Real tol = sizeof(Real) == 8 ? Real(1e-9) : Real(0.1);
    EXPECT_GT(run.maxAt(15, 20), 0);
    for (int r = 0; r < n; ++r)
        for (int c = 0; c < n; ++c) {
            EXPECT_NEAR(run.hAt(r, c), run.hAt(n - 1 - r, c), tol);
            EXPECT_NEAR(run.hAt(r, c), run.hAt(r, n - 1 - c), tol);
            EXPECT_NEAR(run.hAt(r, c), run.hAt(c, r), tol);
        }
}

// Il dominio non è toroidale: ciò che si accumula nell'angolo sud-est non ricompare a ovest.
TEST(Synthetic, DomainEdgesAreWalls) {
    AsciiGrid dem = makeGrid(5, 8), src = makeGrid(5, 8);
    for (int r = 0; r < 5; ++r)
        for (int c = 0; c < 8; ++c) at(dem, r, c) = Real(100 - 10 * c - 10 * r);
    at(src, 4, 5) = 1;
    const SimRun run = simulate(dem, src, makeRun(200));
    EXPECT_GT(run.hAt(4, 7), Real(0.9));
    for (int r = 0; r < 5; ++r) EXPECT_EQ(run.maxAt(r, 0), 0);
}

// Un buco nodata sul percorso si aggira: pendenza verso sud e, più piccola, verso est.
TEST(Synthetic, NodataCellsNeverReceiveMaterial) {
    AsciiGrid dem = makeGrid(12, 7), src = makeGrid(12, 7);
    for (int r = 0; r < 12; ++r)
        for (int c = 0; c < 7; ++c) at(dem, r, c) = Real(1000 - 10 * r - 3 * c);
    at(dem, 5, 3) = -9999;
    at(src, 3, 3) = 2;
    const SimRun run = simulate(dem, src, makeRun(40));
    EXPECT_EQ(run.maxAt(5, 3), 0);
    EXPECT_GT(run.maxAt(4, 3), 0);
    EXPECT_GT(run.maxAt(5, 4), 0);
}

// Se z − spessore coincide col nodata del DEM (qui 0) la cella deve restare valida, altrimenti la massa sparisce.
TEST(Synthetic, SourceLoweringZToNodataValueStaysValid) {
    const AsciiGrid base = makeGrid(1, 3, 2);
    AsciiGrid dem = base, src = makeGrid(1, 3);
    dem.nodata = 0;
    at(src, 0, 1) = 2;
    const SimRun run = simulate(dem, src, makeRun(1));
    EXPECT_EQ(run.result.history.front().totals.mass, 2);
    EXPECT_EQ(run.maxAt(0, 1), 2);
}

// Angoli dell'intervallo dei parametri su terreni casuali ad alta quota (seme fisso).
TEST(Synthetic, ExtremeParametersKeepMassAndSign) {
    std::mt19937 rng(7);
    auto unit = [&] { return Real(rng() % 1000000) / Real(1000000); };  // niente distribuzioni: dipendono dalla libreria
    for (int k = 0; k < 40; ++k) {
        const int rows = 4 + static_cast<int>(rng() % 12), cols = 4 + static_cast<int>(rng() % 12);
        const Real roughness = Real(std::pow(10.0, k % 5 - 3));
        AsciiGrid dem = makeGrid(rows, cols), src = makeGrid(rows, cols);
        for (Real& z : dem.values) z = Real(2000) + roughness * unit();
        for (int s = 0; s < 3; ++s) src.values[rng() % src.values.size()] = Real(0.01) + 5 * unit();
        RunConfig cfg = makeRun(300);
        cfg.params = {k % 2 ? Real(1) : Real(0.3), k % 3 ? Real(0) : Real(0.001)};
        SCOPED_TRACE(k);
        simulate(dem, src, cfg);
    }
}

// Come DomainEdgesAreWalls, ma verso nord-ovest.
TEST(Synthetic, NorthAndWestEdgesAreWalls) {
    AsciiGrid dem = makeGrid(5, 8), src = makeGrid(5, 8);
    for (int r = 0; r < 5; ++r)
        for (int c = 0; c < 8; ++c) at(dem, r, c) = Real(100 + 10 * c + 10 * r);
    at(src, 2, 1) = 1;
    const SimRun run = simulate(dem, src, makeRun(200));
    EXPECT_GT(run.hAt(0, 0), Real(0.9));
    for (int r = 0; r < 5; ++r) EXPECT_EQ(run.maxAt(r, 7), 0);
    for (int c = 0; c < 8; ++c) EXPECT_EQ(run.maxAt(4, c), 0);
}

TEST(Synthetic, SingleCellDomain) {
    const SimRun run = simulate(makeGrid(1, 1, 5), makeGrid(1, 1, 1), makeRun(3));
    EXPECT_EQ(run.hAt(0, 0), 1);
}

TEST(InitialState, SubtractsSourceAndSkipsNodata) {
    AsciiGrid dem = makeGrid(1, 4, 10), src = makeGrid(1, 4, 0);
    at(dem, 0, 1) = -9999;
    at(src, 0, 0) = 1.5;
    at(src, 0, 1) = 1.5;
    at(src, 0, 2) = -9999;  // nodata della sorgente
    const InitialState s = makeInitialState(dem, src);
    EXPECT_EQ(s.h, (std::vector<Real>{1.5, 0, 0, 0}));
    EXPECT_EQ(s.droppedThickness, 1.5);  // quello caduto su nodata si conta, non sparisce in silenzio
    EXPECT_EQ(s.z[0], Real(8.5));
    EXPECT_EQ(s.z[1], s.grid.nodata);
    EXPECT_EQ(s.z[2], 10);
    EXPECT_EQ(s.grid.localRows, 1);
    EXPECT_EQ(s.grid.cols, 4);
}

// Senza NODATA_value nell'header -9999 è una quota come le altre.
TEST(InitialState, NodataNeedsTheHeaderLine) {
    AsciiGrid dem = makeGrid(1, 2, -9999), src = makeGrid(1, 2, 1);
    dem.hasNoData = false;
    const InitialState s = makeInitialState(dem, src);
    EXPECT_EQ(s.h, (std::vector<Real>{1, 1}));
    EXPECT_EQ(s.droppedThickness, 0);
}

TEST(InitialState, RejectsBadInput) {
    AsciiGrid dem = makeGrid(2, 2, 10), src = makeGrid(2, 2, 0);
    src.xll = 1;
    EXPECT_THROW(makeInitialState(dem, src), std::runtime_error);  // geometria diversa
    src.xll = 0;
    at(src, 0, 0) = -1;
    EXPECT_THROW(makeInitialState(dem, src), std::runtime_error);  // spessore negativo

    // (righe + 2) · colonne deve stare in int, l'indice di Grid::idx: si rifiuta prima di allocare.
    AsciiGrid huge;
    huge.rows = huge.cols = 50000;
    huge.cellSize = 1;
    EXPECT_THROW(makeInitialState(huge, huge), std::runtime_error);
}

TEST(CpuBackend, RejectsWrongSizes) {
    Grid g;
    g.globalRows = g.localRows = g.cols = 2;
    CpuBackend b(g);
    std::vector<Real> good(4), bad(3);
    EXPECT_THROW(b.upload(g, good, bad), std::invalid_argument);
    EXPECT_THROW(b.upload(g, bad, good), std::invalid_argument);
    EXPECT_THROW(b.download(g, bad, good), std::invalid_argument);
    EXPECT_THROW(b.download(g, good, bad), std::invalid_argument);
}

// Un secondo upload riparte da zero: il deflusso del caso precedente non deve restare nella riduzione.
TEST(CpuBackend, UploadResetsOutflowAndMax) {
    AsciiGrid dem = makeGrid(3, 3, 10), src = makeGrid(3, 3);
    at(src, 1, 1) = 4;
    at(dem, 2, 1) = 1;
    const InitialState s = makeInitialState(dem, src);
    const RunConfig cfg = makeRun(1);
    CpuBackend b(s.grid);
    b.upload(s.grid, s.z, s.h);
    EXPECT_GT(runDomain(b, s.grid, cfg).history.back().totals.totalOutflow, 0);

    const std::vector<Real> empty(9, 0);
    b.upload(s.grid, s.z, empty);
    EXPECT_EQ(b.reduce(s.grid, cfg.params).totalOutflow, 0);
    EXPECT_EQ(b.reduce(s.grid, cfg.params).mass, 0);
    std::vector<Real> h(9), hMax(9, 1);
    b.download(s.grid, h, hMax);
    EXPECT_EQ(hMax, empty);
}

// La riduzione contro la definizione: Σ h, Σ deflussi (qui = massa uscita dalle celle), celle con h > p_epsilon.
TEST(CpuBackend, ReduceMatchesDefinition) {
    AsciiGrid dem = makeGrid(1, 3, 20), src = makeGrid(1, 3);
    at(dem, 0, 0) = 30;
    at(dem, 0, 2) = 10;
    at(src, 0, 0) = 2;
    RunConfig cfg = makeRun(1);
    cfg.params = {Real(0.5), Real(0.5)};
    const InitialState s = makeInitialState(dem, src);
    CpuBackend b(s.grid);
    b.upload(s.grid, s.z, s.h);
    const StepTotals t = runDomain(b, s.grid, cfg).history.back().totals;
    EXPECT_EQ(t.mass, 2);
    EXPECT_EQ(t.totalOutflow, 0.75);  // (2 − 0.5) · 0.5 verso est
    EXPECT_EQ(t.activeCells, 2);      // 1.25 e 0.75
}

TEST(RunDomain, StopsEarlyAndRecordsHistory) {
    const AsciiGrid dem = makeGrid(3, 3, 1);
    AsciiGrid src = makeGrid(3, 3);
    at(src, 1, 1) = Real(0.0005);  // sotto p_epsilon: non si muove
    RunConfig cfg = makeRun(100);
    cfg.stopOutflowEpsilon = Real(1e-9);
    const SimRun run = simulate(dem, src, cfg);
    EXPECT_TRUE(run.result.stoppedEarly);
    EXPECT_EQ(run.result.stepsDone, 1);
    EXPECT_EQ(run.result.history.front().totals.activeCells, 0);
}

TEST(RunDomain, ReduceAndSnapshotIntervals) {
    const AsciiGrid dem = makeGrid(3, 3, 1);
    const AsciiGrid src = makeGrid(3, 3, 1);
    const InitialState s = makeInitialState(dem, src);
    CpuBackend b(s.grid);
    b.upload(s.grid, s.z, s.h);
    RunConfig cfg = makeRun(10);
    cfg.reduceEvery = 4;
    cfg.snapshotEvery = 3;
    std::vector<int> snapshots, recorded;
    const RunResult r = runDomain(b, s.grid, cfg, [&](int step) { snapshots.push_back(step); });
    for (const StepRecord& rec : r.history) recorded.push_back(rec.step);
    EXPECT_EQ(snapshots, (std::vector<int>{3, 6, 9}));
    EXPECT_EQ(recorded, (std::vector<int>{0, 4, 8, 10}));  // l'ultimo passo si registra sempre
    EXPECT_EQ(r.stepsDone, 10);
    EXPECT_EQ(r.history.front().totals.activeCells, 9);
}

// M2: ogni riga si calcola allo stesso modo e le somme tra righe sono in ordine fisso, quindi il risultato è
// identico bit per bit con qualsiasi numero di thread, in tutte le build (non solo in quella di verifica).
TEST(OpenMP, SameResultWith1_6_12Threads) {
    std::mt19937 rng(11);
    constexpr int rows = 97, cols = 53;  // righe non divisibili per 6 né per 12
    AsciiGrid dem = makeGrid(rows, cols), src = makeGrid(rows, cols);
    for (int r = 0; r < rows; ++r)
        for (int c = 0; c < cols; ++c) at(dem, r, c) = Real(3000 - 7 * r - 3 * c) + Real(rng() % 1000) / Real(100);
    for (int k = 0; k < 40; ++k) dem.values[rng() % dem.values.size()] = -9999;
    // Spessori non interi e sparsi su molte righe: con valori interi la somma della massa è esatta in qualsiasi
    // ordine e un riordino della riduzione passerebbe inosservato.
    for (int k = 0; k < 300; ++k) src.values[rng() % src.values.size()] = Real(1 + rng() % 5) / Real(3);
    RunConfig cfg = makeRun(150);
    cfg.reduceEvery = 7;

    struct Out {
        std::vector<Real> h, hMax;
        std::vector<StepRecord> history;
    };
    const int previous = omp_get_max_threads();
    const int previousDynamic = omp_get_dynamic();
    omp_set_dynamic(0);  // con OMP_DYNAMIC ogni regione potrebbe avere un team diverso da quello misurato sotto
    std::vector<Out> outs;
    for (const int threads : {1, 6, 12}) {
        omp_set_num_threads(threads);
        int team = 0;  // OMP_THREAD_LIMIT o OMP_DYNAMIC possono darne meno: il confronto non proverebbe niente
#pragma omp parallel
#pragma omp single
        team = omp_get_num_threads();
        EXPECT_EQ(team, threads);
        const InitialState s = makeInitialState(dem, src);
        CpuBackend b(s.grid);
        b.upload(s.grid, s.z, s.h);
        Out o{std::vector<Real>(s.h.size()), std::vector<Real>(s.h.size()), runDomain(b, s.grid, cfg).history};
        b.download(s.grid, o.h, o.hMax);
        outs.push_back(std::move(o));
    }
    omp_set_num_threads(previous);
    omp_set_dynamic(previousDynamic);

    ASSERT_GT(outs[0].history.back().totals.totalOutflow, 0);  // la colata si muove ancora: il caso non è banale
    for (std::size_t k = 1; k < outs.size(); ++k) {
        EXPECT_EQ(outs[k].h, outs[0].h) << k;
        EXPECT_EQ(outs[k].hMax, outs[0].hMax) << k;
        ASSERT_EQ(outs[k].history.size(), outs[0].history.size());
        for (std::size_t i = 0; i < outs[0].history.size(); ++i) {
            const StepTotals &a = outs[0].history[i].totals, &b = outs[k].history[i].totals;
            EXPECT_EQ(a.mass, b.mass) << i;
            EXPECT_EQ(a.totalOutflow, b.totalOutflow) << i;
            EXPECT_EQ(a.activeCells, b.activeCells) << i;
        }
    }
}
