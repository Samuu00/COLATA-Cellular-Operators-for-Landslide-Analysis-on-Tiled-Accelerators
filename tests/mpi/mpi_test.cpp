// M3 con più processi: ctest lo lancia con mpirun -np 1, 2, 3, 4. Ogni rank calcola anche il riferimento seriale
// (MPI_COMM_SELF): uguale al seriale con ogni P vuol dire uguale tra tutti i P. Le collettive vengono prima degli
// ASSERT, e i presupposti sono calcolati uguali su tutti i rank: un rank non esce mai da solo da un test.
// Con COLATA_TEST_CUDA (M4) il backend provato è CudaBackend e il riferimento resta CpuBackend: è il confronto CPU/GPU.
#include <gtest/gtest.h>
#include <mpi.h>

#include <algorithm>
#include <cstring>
#include <iostream>
#include <vector>

#include "colata/CpuBackend.hpp"
#include "colata/Decomposition.hpp"
#include "colata/Halo.hpp"
#include "colata/Mpi.hpp"
#include "colata/Simulation.hpp"

#ifdef COLATA_TEST_CUDA
#include "colata/CudaBackend.cuh"
#include "colata/DeviceSelect.hpp"
using TestBackend = colata::CudaBackend;
#else
using TestBackend = colata::CpuBackend;
#endif

using namespace colata;

namespace {
    const MPI_Comm kWorld = MPI_COMM_WORLD;

    // 37 righe: non divisibile per 2, 3 e 4. Vallone che scende verso sud (come il golden sintetico, docs/data.md),
    // due celle nodata in mezzo; sorgente vicino al bordo nord: la colata attraversa tutte le strisce.
    constexpr int kRows = 37, kCols = 23;

    AsciiGrid dem() {
        AsciiGrid g;
        g.rows = kRows;
        g.cols = kCols;
        g.cellSize = 10;
        g.hasNoData = true;
        for (int r = 0; r < kRows; ++r)
            for (int c = 0; c < kCols; ++c)
                g.values.push_back(Real(1500 - 4 * r + 0.25 * (c - 11) * (c - 11) + 0.125 * ((7 * r + 13 * c) % 11)));
        g.values[static_cast<std::size_t>(16) * kCols + 11] = Real(-9999);
        g.values[static_cast<std::size_t>(16) * kCols + 12] = Real(-9999);
        return g;
    }

    AsciiGrid source() {
        AsciiGrid g = dem();
        std::fill(g.values.begin(), g.values.end(), Real(0));
        for (int r = 1; r <= 3; ++r)
            for (int c = 10; c <= 12; ++c) g.values[static_cast<std::size_t>(r) * kCols + c] = 2;
        return g;
    }

    RunConfig config(int steps) {
        RunConfig cfg;
        cfg.steps = steps;
        cfg.reduceEvery = 1;
        cfg.params = {Real(0.5), Real(0.001)};
        return cfg;
    }

    struct DomainOut {
        RunResult result;
        std::vector<Real> h, hMax;  // pieni solo sul rank 0 nel caso distribuito
    };

    DomainOut serial(const InitialState& s, const RunConfig& cfg) {
        CpuBackend b(s.grid);
        b.upload(s.grid, s.z, s.h);
        DomainOut o{runDomain(b, s.grid, cfg, {}, MPI_COMM_SELF), std::vector<Real>(s.h.size()), std::vector<Real>(s.h.size())};
        b.download(s.grid, o.h, o.hMax);
        return o;
    }

    // Come main.cpp: il campo intero solo sul rank 0, strisce con scatterRows, risultato con gatherRows.
    DomainOut distributed(const InitialState& s, const RunConfig& cfg, int* snapshots = nullptr) {
        const CommInfo ci = commInfo(kWorld);
        const bool root = ci.rank == 0;
        const Grid g = localGrid(s.grid, ci.rank, ci.size);
        const std::span<const Real> none;
        const std::vector<Real> z = scatterRows(root ? std::span<const Real>(s.z) : none, kRows, kCols, kWorld);
        const std::vector<Real> h = scatterRows(root ? std::span<const Real>(s.h) : none, kRows, kCols, kWorld);
        TestBackend b(g);
        b.upload(g, z, h);

        auto onSnapshot = [&](int) { if (snapshots) ++*snapshots; };
        DomainOut o{runDomain(b, g, cfg, onSnapshot, kWorld), {}, {}};
        std::vector<Real> hl(h.size()), hMaxl(h.size());
        b.download(g, hl, hMaxl);
        if (root) o.h.resize(s.h.size()), o.hMax.resize(s.h.size());
        gatherRows(hl, o.h, kRows, kCols, kWorld);
        gatherRows(hMaxl, o.hMax, kRows, kCols, kWorld);
        return o;
    }

    // Confronto bit per bit: anche -0.0 contro 0.0 o NaN diversi sarebbero differenze.
    template <class T>
    bool sameBits(const std::vector<T>& a, const std::vector<T>& b) {
        return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(T)) == 0;
    }

    void expectSameHistory(const RunResult& want, const RunResult& got) {
        EXPECT_EQ(got.stepsDone, want.stepsDone);
        EXPECT_EQ(got.stoppedEarly, want.stoppedEarly);
        ASSERT_EQ(got.history.size(), want.history.size());
        for (std::size_t k = 0; k < want.history.size(); ++k) {
            const StepTotals &a = want.history[k].totals, &b = got.history[k].totals;
            EXPECT_EQ(got.history[k].step, want.history[k].step);
            EXPECT_EQ(std::memcmp(&a.mass, &b.mass, sizeof(double)), 0) << "massa, riga " << k;
            EXPECT_EQ(std::memcmp(&a.totalOutflow, &b.totalOutflow, sizeof(double)), 0) << "deflusso, riga " << k;
            EXPECT_EQ(a.activeCells, b.activeCells) << "riga " << k;
        }
    }
}

// Campo = indice globale della cella: dopo lo scambio ogni halo contiene gli indici della riga vicina; ai bordi del
// dominio (MPI_PROC_NULL) resta com'era.
TEST(Halo, RowsHoldTheNeighbourGlobalIndices) {
    const CommInfo ci = commInfo(kWorld);
    Grid global;
    global.globalRows = global.localRows = kRows;
    global.cols = kCols;
    const Grid g = localGrid(global, ci.rank, ci.size);

    std::vector<Real> f(g.storageSize(), Real(-1));
    for (int r = 0; r < g.localRows; ++r)
        for (int c = 0; c < g.cols; ++c) f[g.idx(r, c)] = Real((g.firstRow + r) * kCols + c);
    const int last = g.localRows - 1;
    exchangeHalo(g, {f.data() + g.idx(0, 0), f.data() + g.idx(last, 0), f.data() + g.idx(-1, 0), f.data() + g.idx(g.localRows, 0)}, kWorld);

    for (int c = 0; c < g.cols; ++c) {
        const Real above = ci.rank > 0 ? Real((g.firstRow - 1) * kCols + c) : Real(-1);
        const Real below = ci.rank < ci.size - 1 ? Real((g.firstRow + g.localRows) * kCols + c) : Real(-1);
        EXPECT_EQ(f[g.idx(-1, c)], above) << "colonna " << c;
        EXPECT_EQ(f[g.idx(g.localRows, c)], below) << "colonna " << c;
    }
}

TEST(Decomposition, ScatterThenGatherGivesTheFieldBack) {
    const CommInfo ci = commInfo(kWorld);
    std::vector<Real> full(static_cast<std::size_t>(kRows) * kCols);
    for (std::size_t i = 0; i < full.size(); ++i) full[i] = Real(i);
    const std::vector<Real> local = scatterRows(ci.rank == 0 ? std::span<const Real>(full) : std::span<const Real>(), kRows, kCols, kWorld);

    const Strip s = stripOf(ci.rank, ci.size, kRows);
    ASSERT_EQ(local.size(), static_cast<std::size_t>(s.rows) * kCols);
    EXPECT_EQ(local.front(), Real(s.firstRow * kCols));

    std::vector<Real> back(ci.rank == 0 ? full.size() : 0);
    gatherRows(local, back, kRows, kCols, kWorld);
    if (ci.rank == 0) EXPECT_TRUE(sameBits(back, full));
}

// Checkpoint M3, modo dominio: h, hMax e la storia dei totali uguali al seriale, bit per bit.
TEST(Domain, SameAsSerialBitForBit) {
    const InitialState s = makeInitialState(dem(), source());
    const RunConfig cfg = config(60);
    const DomainOut want = serial(s, cfg);
    // Il caso non è banale: la colata attraversa i confini delle strisce fino all'ultima (con 4 rank parte dalla riga 28).
    int lastRow = 0;
    for (std::size_t i = 0; i < want.hMax.size(); ++i)
        if (want.hMax[i] > 0) lastRow = static_cast<int>(i / kCols);
    ASSERT_GE(lastRow, 28);

    const DomainOut got = distributed(s, cfg);
    expectSameHistory(want.result, got.result);
    if (commInfo(kWorld).rank == 0) {
        EXPECT_TRUE(sameBits(got.h, want.h)) << "h_final";
        EXPECT_TRUE(sameBits(got.hMax, want.hMax)) << "h_max";
    }
}

// L'arresto lo decide il deflusso ridotto, uguale su tutti i rank; le istantanee (collettive) anche.
TEST(Domain, EarlyStopAndSnapshotsAgreeOnAllRanks) {
    const InitialState s = makeInitialState(dem(), source());
    RunConfig cfg = config(400);
    cfg.reduceEvery = 3;
    cfg.snapshotEvery = 7;
    const DomainOut free = serial(s, cfg);
    double peak = 0;
    for (const StepRecord& r : free.result.history) peak = std::max(peak, r.totals.totalOutflow);
    cfg.stopOutflowEpsilon = Real(0.2 * peak);
    const DomainOut want = serial(s, cfg);
    ASSERT_TRUE(want.result.stoppedEarly);
    ASSERT_GT(want.result.stepsDone, 3);

    int snapshots = 0;
    const DomainOut got = distributed(s, cfg, &snapshots);
    expectSameHistory(want.result, got.result);
    EXPECT_EQ(snapshots, want.result.stepsDone / cfg.snapshotEvery);

    // Se un rank si fermasse a un passo diverso, qui i passi non sarebbero uguali su tutti.
    int steps[2] = {got.result.stepsDone, -got.result.stepsDone};
    MPI_Allreduce(MPI_IN_PLACE, steps, 2, MPI_INT, MPI_MAX, kWorld);
    EXPECT_EQ(steps[0], -steps[1]);
    if (commInfo(kWorld).rank == 0) EXPECT_TRUE(sameBits(got.h, want.h));
}

TEST(Domain, RejectsAGridThatIsNotTheStrip) {
    const CommInfo ci = commInfo(kWorld);
    if (ci.size == 1) GTEST_SKIP() << "con un rank la zona intera è la striscia";
    const InitialState s = makeInitialState(dem(), source());
    TestBackend b(s.grid);
    EXPECT_THROW(runDomain(b, s.grid, config(1), {}, kWorld), std::invalid_argument);  // tutti i rank, prima di MPI
}

// Checkpoint M3, modo scenari: 10 scenari (non divisibili per 3 e 4), id in disordine, parametri diversi.
TEST(Scenarios, SameAsSerialAndSortedById) {
    AsciiGrid trails = dem();
    for (std::size_t i = 0; i < trails.values.size(); ++i) trails.values[i] = i % kCols == 13 ? 1 : 0;
    const Terrain t = makeTerrain(dem(), &trails);
    RunConfig cfg = config(50);
    cfg.reduceEvery = 4;
    cfg.stopOutflowEpsilon = Real(1e-3);
    cfg.reachThreshold = Real(0.01);

    // Centro di (r, c): x = 5 + 10c, y = 365 - 10r.
    std::vector<Scenario> sc;
    const int ids[10] = {9, 2, 7, 0, 5, 3, 8, 1, 6, 4};
    for (int k = 0; k < 10; ++k) {
        Scenario s;
        s.id = ids[k];
        s.x = 5 + 10 * (5 + k % 5 * 3);
        s.y = 365 - 10 * (2 + k / 5 * 10);
        s.radius = Real(10 + 5 * (k % 3));
        s.thickness = Real(1 + 0.5 * (k % 4));
        s.params = {Real(k % 2 ? 0.3 : 0.5), Real(k % 3 ? 0.001 : 0.005)};
        sc.push_back(s);
    }

    CpuBackend b(t.grid);
    const ScenarioOutput want = runScenarios(b, t, cfg, sc, MPI_COMM_SELF);
    TestBackend tested(t.grid);
    const ScenarioOutput got = runScenarios(tested, t, cfg, sc, kWorld);
    if (commInfo(kWorld).rank != 0) {
        EXPECT_TRUE(got.results.empty());
        return;
    }
    ASSERT_EQ(got.results.size(), sc.size());
    for (std::size_t k = 0; k < sc.size(); ++k) {
        const ScenarioResult &a = want.results[k], &r = got.results[k];
        EXPECT_EQ(r.id, static_cast<int>(k));
        EXPECT_EQ(r.id, a.id);
        EXPECT_EQ(r.steps, a.steps);
        EXPECT_EQ(std::memcmp(&r.finalMass, &a.finalMass, sizeof(double)), 0) << "id " << r.id;
        EXPECT_EQ(r.invadedCells, a.invadedCells);
        EXPECT_EQ(r.trailCellsHit, a.trailCellsHit);
        EXPECT_EQ(r.touchedBorder, a.touchedBorder);
    }
    EXPECT_TRUE(sameBits(got.reachCount, want.reachCount));
    EXPECT_TRUE(sameBits(got.hMaxAll, want.hMaxAll));
    EXPECT_GT(*std::max_element(got.reachCount.begin(), got.reachCount.end()), 1);  // scenari che si sovrappongono
}

// σ1 e σ2 a pezzi (bordi e interno, M5) valgono quanto su tutte le righe, e più larghi di un blocco di thread.
TEST(Backend, RowRangesMatchTheWholeGrid) {
    AsciiGrid d = dem(), src = dem();
    d.rows = src.rows = 70;
    d.cols = src.cols = 75;
    d.values.clear();
    src.values.clear();
    for (int i = 0; i < 70 * 75; ++i) {
        d.values.push_back(i % 97 == 5 ? Real(-9999) : Real(1500 - 4 * (i / 75) + (i * 31 % 17) / 3.0));
        src.values.push_back(Real(i % 5 == 0 ? (1 + i % 3) / 3.0 : 0));
    }
    const InitialState s = makeInitialState(d, src);
    const Grid& g = s.grid;
    const ModelParams p = config(1).params;
    CpuBackend whole(g);
    TestBackend parts(g);
    whole.upload(g, s.z, s.h);
    parts.upload(g, s.z, s.h);
    for (int step = 0; step < 20; ++step) {
        whole.computeOutflows(g, p, 0, 70);
        whole.updateThickness(g, 0, 70);
        whole.swapThickness();
        for (const auto& [a, b] : {std::pair{0, 1}, {69, 70}, {1, 41}, {41, 69}, {5, 5}}) parts.computeOutflows(g, p, a, b);
        for (const auto& [a, b] : {std::pair{0, 1}, {69, 70}, {1, 41}, {41, 69}, {5, 5}}) parts.updateThickness(g, a, b);
        parts.swapThickness();
    }
    std::vector<Real> h(s.h.size()), hMax(s.h.size()), h2(s.h.size()), hMax2(s.h.size());
    whole.download(g, h, hMax);
    parts.download(g, h2, hMax2);
    EXPECT_TRUE(sameBits(h2, h));
    EXPECT_TRUE(sameBits(hMax2, hMax));
    const StepTotals a = whole.reduce(g, p), b = parts.reduce(g, p);
    EXPECT_GT(a.totalOutflow, 0);
    EXPECT_EQ(b.mass, a.mass);
    EXPECT_EQ(b.totalOutflow, a.totalOutflow);
    EXPECT_EQ(b.activeCells, a.activeCells);

    std::vector<Real> bad(3);
    std::vector<RowTotals> badRows(3);
    EXPECT_THROW(parts.upload(g, s.z, bad), std::invalid_argument);
    EXPECT_THROW(parts.download(g, bad, hMax), std::invalid_argument);
    EXPECT_THROW(parts.rowTotals(g, p, badRows), std::invalid_argument);
}

int main(int argc, char** argv) {
    MpiEnv mpi(argc, argv);
#ifdef COLATA_TEST_CUDA
    try {
        selectDevice(localRank(kWorld));
    } catch (const std::exception& e) {
        std::cout << "SALTATO, GPU non utilizzabile: " << e.what() << '\n';  // ctest lo riconosce da questa riga
        return 0;
    }
#endif
    ::testing::InitGoogleTest(&argc, argv);
    if (commInfo(kWorld).rank != 0) GTEST_FLAG_SET(brief, true);  // gli altri rank stampano solo i fallimenti
    int failed = RUN_ALL_TESTS();
    MPI_Allreduce(MPI_IN_PLACE, &failed, 1, MPI_INT, MPI_MAX, kWorld);
    return failed;
}
