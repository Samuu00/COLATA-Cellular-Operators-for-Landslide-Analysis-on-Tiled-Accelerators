// Golden (D17): la zona pilota, saltata dove mancano i dati, e un caso sintetico versionato che gira anche in CI.
// Non si rigenerano da qui: comandi e motivo stanno in docs/data.md.
#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <vector>

#include "colata/AsciiGrid.hpp"
#include "colata/Config.hpp"
#include "colata/CpuBackend.hpp"
#include "colata/Simulation.hpp"

using namespace colata;

namespace {
    // Nella build di verifica il confronto è esatto (D8); altrove il compilatore può riordinare o fondere operazioni.
#ifdef COLATA_VERIFY
    constexpr double kTolerance = 0;
#else
    constexpr double kTolerance = 1e-9;  // m
#endif

    void expectSame(const std::vector<Real>& got, const AsciiGrid& golden, const char* what) {
        ASSERT_EQ(got.size(), golden.values.size());
        std::size_t different = 0;
        double worst = 0;
        for (std::size_t i = 0; i < got.size(); ++i) {
            // Le celle nodata del golden nel backend valgono 0: non devono aver ricevuto niente.
            const double want = golden.values[i] == static_cast<Real>(golden.nodata) ? 0.0 : static_cast<double>(golden.values[i]);
            const double d = std::abs(static_cast<double>(got[i]) - want);
            if (!(d <= kTolerance)) ++different;  // vero anche se d è NaN
            worst = std::fmax(worst, d);
        }
        EXPECT_EQ(different, 0u) << what << ": differenza massima " << worst << " m";
    }

    // dem.asc e source.asc di `dir`, con i parametri di config/reference.cfg, contro h_final.asc e h_max.asc.
    void checkGolden(const std::filesystem::path& dir, const char* steps) {
        const RunConfig cfg = loadConfig(COLATA_CONFIG_DIR "/reference.cfg", {{"dem", (dir / "dem.asc").string()},
                                                                              {"source", (dir / "source.asc").string()},
                                                                              {"steps", steps}});
        const InitialState s = makeInitialState(readAsciiGrid(cfg.dem), readAsciiGrid(cfg.source));
        CpuBackend backend(s.grid);
        backend.upload(s.grid, s.z, s.h);
        const RunResult result = runDomain(backend, s.grid, cfg);
        std::vector<Real> h(s.h.size()), hMax(s.h.size());
        backend.download(s.grid, h, hMax);

        // Invarianti, oltre al golden.
        const double m0 = result.history.front().totals.mass;
        ASSERT_GT(m0, 0);
        for (const StepRecord& r : result.history) ASSERT_NEAR(r.totals.mass, m0, 1e-12 * m0) << "passo " << r.step;
        for (const Real v : h) ASSERT_GE(v, 0);
        const int rows = s.grid.globalRows, cols = s.grid.cols;
        for (int r = 0; r < rows; ++r)
            for (int c = 0; c < cols; ++c)
                if (r == 0 || c == 0 || r == rows - 1 || c == cols - 1) {
                    ASSERT_EQ(hMax[static_cast<std::size_t>(r) * cols + c], 0) << "la colata tocca il bordo del ritaglio";
                }

        expectSame(h, readAsciiGrid(dir / "h_final.asc"), "h_final");
        expectSame(hMax, readAsciiGrid(dir / "h_max.asc"), "h_max");
    }
}

TEST(Pilota, MatchesGolden) {
    if (sizeof(Real) != sizeof(double)) GTEST_SKIP() << "il golden è in double";
    const std::filesystem::path dir = std::filesystem::path(COLATA_DATA_DIR) / "reference" / "aspromonte";
    for (const char* file : {"dem.asc", "source.asc", "h_final.asc", "h_max.asc"})
        if (!std::filesystem::exists(dir / file)) GTEST_SKIP() << "manca " << (dir / file);
    checkGolden(dir, "1000");
}

TEST(Synthetic, MatchesGolden) {
    if (sizeof(Real) != sizeof(double)) GTEST_SKIP() << "il golden è in double";
    checkGolden(COLATA_GOLDEN_DIR, "30");  // file versionati: se mancano è un errore, non un test saltato
}
