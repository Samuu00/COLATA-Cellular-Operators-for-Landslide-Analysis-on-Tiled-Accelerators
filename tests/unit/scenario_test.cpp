// Modo scenari senza MPI: lettura del CSV, celle della sorgente, strisce, runScenarios con un rank.
#include <gtest/gtest.h>

#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "TempDir.hpp"
#include "colata/CpuBackend.hpp"
#include "colata/Decomposition.hpp"
#include "colata/Scenario.hpp"
#include "colata/Simulation.hpp"

using namespace colata;

namespace {
    const ModelParams kDefaults{Real(0.5), Real(0.001)};
    const std::string kHeader = "id,x,y,radius,thickness,p_r,p_epsilon\n";

    std::vector<Scenario> read(const std::string& text) {
        TempDir dir;
        return readScenarios(dir.write("s.csv", text), kDefaults);
    }

    // 5 × 5, cella 10 m, origine (0, 0): il centro di (r, c) è (5 + 10c, 45 - 10r).
    Georef geo5() { return {5, 5, 0, 0, 10}; }

    Scenario at(double x, double y, Real radius) {
        Scenario s;
        s.x = x;
        s.y = y;
        s.radius = radius;
        s.thickness = 1;
        s.params = kDefaults;  // readScenarios li mette dal default; qui a mano
        return s;
    }
}

TEST(ReadScenarios, ValuesDefaultsCommentsAndSpaces) {
    const auto s = read("# scenari di prova\n id , x , y , radius , thickness , p_r , p_epsilon \n"
                        "7,580120.5,4227350,20,1.5,,\n\n3,1,2,3,4,0.25,0.01  # commento\r\n");
    ASSERT_EQ(s.size(), 2u);
    EXPECT_EQ(s[0].id, 7);
    EXPECT_EQ(s[0].x, 580120.5);
    EXPECT_EQ(s[0].y, 4227350);
    EXPECT_EQ(s[0].radius, 20);
    EXPECT_EQ(s[0].thickness, Real(1.5));
    EXPECT_EQ(s[0].params.p_r, kDefaults.p_r);
    EXPECT_EQ(s[0].params.p_epsilon, kDefaults.p_epsilon);
    EXPECT_EQ(s[1].id, 3);
    EXPECT_EQ(s[1].params.p_r, Real(0.25));
    EXPECT_EQ(s[1].params.p_epsilon, Real(0.01));
}

TEST(ReadScenarios, RejectsBadInputAndNamesTheLine) {
    auto fails = [](const std::string& text, const std::string& what) {
        try {
            read(text);
            ADD_FAILURE() << "accettato: " << text;
        } catch (const std::runtime_error& e) {
            EXPECT_NE(std::string(e.what()).find(what), std::string::npos) << e.what();
        }
    };
    fails("", "vuoto");
    fails(kHeader, "nessuno scenario");
    fails("id,x,y,radius,thickness\n0,1,2,3,4\n", "intestazione");
    fails(kHeader + "0,1,2,3,4,,\n0,1,2,3,4,,\n", "riga 3: id ripetuto");
    fails(kHeader + "0,1,2,3,4,\n", "riga 2: attesi 7 campi");
    fails(kHeader + "-1,1,2,3,4,,\n", "id negativo");
    fails(kHeader + "1.5,1,2,3,4,,\n", "id");
    fails(kHeader + "0,abc,2,3,4,,\n", "x = 'abc'");
    fails(kHeader + "0,1,2,0,4,,\n", "radius");
    fails(kHeader + "0,1,2,3,-4,,\n", "thickness");
    fails(kHeader + "0,1,2,3,4,1.5,\n", "p_r");
    fails(kHeader + "0,1,2,3,4,,-1\n", "p_epsilon");
    fails(kHeader + "0,1,2,3,4,,inf\n", "non è finito");
    EXPECT_THROW(readScenarios("/non/esiste.csv", kDefaults), std::runtime_error);
}

TEST(SourceCells, RadiusIncludesTheCircleAndSkipsNodata) {
    std::vector<Real> z(25, 100);
    // Centro di (2, 2); i 4 vicini stanno esattamente a 10 m.
    EXPECT_EQ(sourceCells(at(25, 25, 10), geo5(), z, -1), (std::vector<std::size_t>{7, 11, 12, 13, 17}));
    EXPECT_EQ(sourceCells(at(25, 25, Real(9.99)), geo5(), z, -1), (std::vector<std::size_t>{12}));
    z[7] = -1;  // nodata
    EXPECT_EQ(sourceCells(at(25, 25, 10), geo5(), z, -1), (std::vector<std::size_t>{11, 12, 13, 17}));
}

TEST(SourceCells, ClipsToTheGridAndIsEmptyOutside) {
    const std::vector<Real> z(25, 100);
    EXPECT_EQ(sourceCells(at(0, 50, 10), geo5(), z, -1), (std::vector<std::size_t>{0}));  // angolo nord-ovest
    EXPECT_EQ(sourceCells(at(50, 0, 10), geo5(), z, -1), (std::vector<std::size_t>{24}));  // angolo sud-est
    EXPECT_TRUE(sourceCells(at(-1000, 25, 10), geo5(), z, -1).empty());
    EXPECT_TRUE(sourceCells(at(25, 1e300, 10), geo5(), z, -1).empty());
    EXPECT_EQ(sourceCells(at(25, 25, 1e6), geo5(), z, -1).size(), 25u);
    EXPECT_THROW(sourceCells(at(25, 25, 10), geo5(), std::vector<Real>(24), -1), std::invalid_argument);
}

TEST(Decomposition, StripsCoverTheRowsWithTheExtraOnTop) {
    for (const int rows : {1, 7, 37, 40})
        for (int size = 1; size <= std::min(rows, 5); ++size) {
            int next = 0;
            for (int r = 0; r < size; ++r) {
                const Strip s = stripOf(r, size, rows);
                EXPECT_EQ(s.firstRow, next);
                EXPECT_EQ(s.rows, rows / size + (r < rows % size ? 1 : 0));
                next += s.rows;
            }
            EXPECT_EQ(next, rows);
        }
    EXPECT_THROW(stripOf(0, 4, 3), std::invalid_argument);
    EXPECT_THROW(stripOf(2, 2, 3), std::invalid_argument);
}

namespace {
    // 12 × 13: piano che scende verso sud con un vallone sulla colonna 6; sentiero sulla colonna 7.
    Terrain smallTerrain() {
        AsciiGrid dem;
        dem.rows = 12;
        dem.cols = 13;
        dem.cellSize = 10;
        dem.hasNoData = true;
        AsciiGrid trails = dem;
        for (int r = 0; r < dem.rows; ++r)
            for (int c = 0; c < dem.cols; ++c) {
                dem.values.push_back(Real(200 - 5 * r + (c - 6) * (c - 6)));
                trails.values.push_back(c == 7 ? 1 : 0);
            }
        return makeTerrain(dem, &trails);
    }
}

TEST(RunScenarios, OneRankCountsSortsAndRestoresTheTerrain) {
    const Terrain t = smallTerrain();
    RunConfig cfg;
    cfg.steps = 4;  // un passo sposta al più di una cella: la colata non arriva al bordo
    cfg.params = kDefaults;
    // Centro della cella (2, 6): x = 65, y = 95. Gli scenari 5 e 1 sono uguali: se z o h non tornassero come
    // prima, il secondo darebbe un risultato diverso.
    std::vector<Scenario> sc(3, at(65, 95, 10));
    sc[0].id = 5;
    sc[1].id = 2;
    sc[1].y = 115;  // riga 0: tocca il bordo
    sc[1].radius = 5;
    sc[2].id = 1;

    CpuBackend b(t.grid);
    const ScenarioOutput out = runScenarios(b, t, cfg, sc, MPI_COMM_SELF);
    ASSERT_EQ(out.results.size(), 3u);
    EXPECT_EQ(out.results[0].id, 1);
    EXPECT_EQ(out.results[1].id, 2);
    EXPECT_EQ(out.results[2].id, 5);

    const ScenarioResult &a = out.results[0], &bb = out.results[1], &c = out.results[2];
    EXPECT_EQ(a.steps, c.steps);
    EXPECT_EQ(a.finalMass, c.finalMass);
    EXPECT_EQ(a.invadedCells, c.invadedCells);
    EXPECT_EQ(a.trailCellsHit, c.trailCellsHit);
    EXPECT_NEAR(a.finalMass, 5, 1e-12);  // 5 celle da 1 m
    EXPECT_GT(a.trailCellsHit, 0);
    EXPECT_EQ(a.touchedBorder, 0);
    EXPECT_EQ(bb.touchedBorder, 1);
    EXPECT_NEAR(bb.finalMass, 1, 1e-12);

    long reached = 0;
    for (const int n : out.reachCount) reached += n;
    EXPECT_EQ(reached, a.invadedCells + bb.invadedCells + c.invadedCells);
    EXPECT_EQ(*std::max_element(out.reachCount.begin(), out.reachCount.end()), 3);  // la colata di 2 scende fino alla sorgente di 1 e 5
    EXPECT_GE(out.hMaxAll[2 * 13 + 6], 1);  // la sorgente parte da 1 m

    sc[2].x = -1000;
    EXPECT_THROW(runScenarios(b, t, cfg, sc, MPI_COMM_SELF), std::runtime_error);
}

// Sentieri da un raster a 8 bit: il nodata 255 non è un sentiero.
TEST(MakeTerrain, TrailNodataIsNotATrail) {
    AsciiGrid dem;
    dem.rows = 1;
    dem.cols = 3;
    dem.cellSize = 10;
    dem.values = {1, 2, 3};
    AsciiGrid trails = dem;
    trails.hasNoData = true;
    trails.nodata = 255;
    trails.values = {255, 1, 0};
    EXPECT_EQ(makeTerrain(dem, &trails).trails, (std::vector<unsigned char>{0, 1, 0}));
}

// Una colata che arriva contro il margine nodata di un ritaglio tocca il bordo della zona, anche lontano dal rettangolo.
TEST(RunScenarios, NodataMarginCountsAsBorder) {
    AsciiGrid dem;
    dem.rows = 9;
    dem.cols = 9;
    dem.cellSize = 10;
    dem.hasNoData = true;
    for (int r = 0; r < 9; ++r)
        for (int c = 0; c < 9; ++c) dem.values.push_back(r == 6 ? Real(-9999) : Real(100 - 5 * r));  // muro a sud
    const Terrain t = makeTerrain(dem, nullptr);
    RunConfig cfg;
    cfg.steps = 20;
    cfg.params = kDefaults;
    Scenario s = at(45, 65, 1);  // cella (2, 4); con 20 passi scende fino alla riga 5, accanto al nodata
    s.id = 0;
    Scenario far = s;  // stessa sorgente, un passo solo: resta lontana dal muro
    far.id = 1;
    CpuBackend b(t.grid);
    const ScenarioOutput near = runScenarios(b, t, cfg, std::vector<Scenario>{s}, MPI_COMM_SELF);
    cfg.steps = 1;
    const ScenarioOutput one = runScenarios(b, t, cfg, std::vector<Scenario>{far}, MPI_COMM_SELF);
    EXPECT_EQ(near.results[0].touchedBorder, 1);
    EXPECT_EQ(one.results[0].touchedBorder, 0);
}
