// L'eseguibile vero, dall'inizio alla fine: file di configurazione → griglie e CSV.
#include <gtest/gtest.h>
#include <sys/wait.h>

#include <cstdlib>
#include <filesystem>
#include <string>

#include "TempDir.hpp"
#include "colata/AsciiGrid.hpp"

using namespace colata;

namespace {
    class Cli : public ::testing::Test {
    protected:
        TempDir dir;
        const std::string header = "ncols 3\nnrows 3\nxllcorner 0\nyllcorner 0\ncellsize 10\n";

        void SetUp() override {
            dir.write("dem.asc", header + "NODATA_value 0\n30 30 30\n20 20 20\n10 10 0\n");
            dir.write("src.asc", header + "0 2 0\n0 0 0\n0 0 0\n");
            dir.write("run.cfg",
                      "dem = dem.asc\nsource = src.asc\noutput_dir = out\nsteps = 20\nsnapshot_every = 10\n"
                      "p_r = 0.5\np_epsilon = 0.001\n");
        }
        // Codice di uscita; stdout e stderr finiscono in "log".
        int colata(const std::string& args) {
            const std::string cmd =
                std::string("\"") + COLATA_BIN + "\" " + args + " > '" + (dir.path / "log").string() + "' 2>&1";
            const int status = std::system(cmd.c_str());
            return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
        }
        std::string cfg() const { return "run --config '" + (dir.path / "run.cfg").string() + "'"; }
    };
}

TEST_F(Cli, RunWritesOutputs) {
    ASSERT_EQ(colata(cfg()), 0) << dir.read("log");
    const AsciiGrid dem = readAsciiGrid(dir.path / "dem.asc");
    const AsciiGrid h = readAsciiGrid(dir.path / "out/h_final.asc");
    const AsciiGrid hMax = readAsciiGrid(dir.path / "out/h_max.asc");
    EXPECT_TRUE(sameGeometry(dem, h));
    EXPECT_TRUE(sameGeometry(dem, hMax));

    // Il DEM ha nodata 0: nell'uscita h = 0 è un valore valido, quindi il nodata deve essere un altro.
    EXPECT_EQ(h.nodata, -9999);
    EXPECT_EQ(h.values[8], -9999);
    EXPECT_EQ(hMax.values[8], -9999);
    EXPECT_EQ(hMax.values[1], 2);
    double mass = 0;
    for (int i = 0; i < 8; ++i) mass += h.values[i];
    EXPECT_NEAR(mass, 2, 1e-4);
    EXPECT_GT(h.values[6] + h.values[7], 1);

    EXPECT_TRUE(std::filesystem::exists(dir.path / "out/h_000010.asc"));
    EXPECT_EQ(dir.read("out/h_000020.asc"), dir.read("out/h_final.asc"));
    EXPECT_TRUE(dir.read("out/steps.csv").starts_with("step,mass,"));
}

TEST_F(Cli, WarnsWhenPartOfTheSourceIsLost) {
    ASSERT_EQ(colata(cfg()), 0);
    EXPECT_EQ(dir.read("log").find("attenzione"), std::string::npos);
    dir.write("src.asc", header + "0 2 0\n0 0 0\n0 0 3\n");
    ASSERT_EQ(colata(cfg()), 0);
    EXPECT_NE(dir.read("log").find("300 m3"), std::string::npos) << dir.read("log");  // 3 m · 10 m · 10 m
}

TEST_F(Cli, RunsAreDeterministic) {
    ASSERT_EQ(colata(cfg()), 0) << dir.read("log");
    ASSERT_EQ(colata(cfg() + " --output_dir '" + (dir.path / "out2").string() + "'"), 0);
    EXPECT_EQ(dir.read("out/h_final.asc"), dir.read("out2/h_final.asc"));
    EXPECT_EQ(dir.read("out/h_max.asc"), dir.read("out2/h_max.asc"));
}

TEST_F(Cli, ErrorsHaveExitCodeAndMessage) {
    EXPECT_EQ(colata(""), 2);
    EXPECT_EQ(colata("altro"), 2);
    EXPECT_EQ(colata("run"), 1);
    EXPECT_EQ(dir.read("log"), "errore: manca --config\n");  // con un processo solo niente MPI_Abort
    EXPECT_EQ(colata(cfg() + " --boh 1"), 1);
    EXPECT_EQ(colata(cfg() + " --mode scenarios --scenarios x.csv"), 1);
    EXPECT_EQ(colata(cfg() + " --dem assente.asc"), 1);
    EXPECT_NE(dir.read("log").find("assente.asc"), std::string::npos);

    dir.write("src.asc", header + "0 0 0\n0 0 0\n0 0 2\n");  // tutta la sorgente cade su nodata
    EXPECT_EQ(colata(cfg()), 1);
    EXPECT_NE(dir.read("log").find("sorgente"), std::string::npos);
}
