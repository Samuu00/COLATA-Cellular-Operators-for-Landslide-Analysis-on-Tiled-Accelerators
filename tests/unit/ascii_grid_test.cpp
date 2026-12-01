#include <gtest/gtest.h>

#include <filesystem>
#include <stdexcept>
#include <string>
#include <vector>

#include "TempDir.hpp"
#include "colata/AsciiGrid.hpp"
#include "colata/Metrics.hpp"

using namespace colata;

namespace {
    class AsciiGridTest : public ::testing::Test {
    protected:
        TempDir dir;
        std::filesystem::path write(const std::string& text) { return dir.write("g.asc", text); }
        // Messaggio dell'errore di lettura, vuoto se la lettura riesce.
        std::string error(const std::string& text) {
            try {
                readAsciiGrid(write(text));
            } catch (const std::runtime_error& e) {
                return e.what();
            }
            return {};
        }
    };

    const std::string kHeader = "ncols 3\nnrows 2\nxllcorner 100.5\nyllcorner -7\ncellsize 10\n";
}

TEST_F(AsciiGridTest, ReadsHeaderAndRowsFromNorth) {
    const AsciiGrid g = readAsciiGrid(write(kHeader + "NODATA_value -1\n1 2 3\n4 -1 6.25\n"));
    EXPECT_EQ(g.rows, 2);
    EXPECT_EQ(g.cols, 3);
    EXPECT_EQ(g.xll, 100.5);
    EXPECT_EQ(g.yll, -7);
    EXPECT_EQ(g.cellSize, 10);
    EXPECT_TRUE(g.hasNoData);
    EXPECT_EQ(g.nodata, -1);
    EXPECT_EQ(g.values, (std::vector<Real>{1, 2, 3, 4, -1, 6.25}));
}

TEST_F(AsciiGridTest, NodataIsOptionalAndKeysIgnoreCase) {
    const AsciiGrid g = readAsciiGrid(write("NCOLS 2\r\nNROWS 1\r\nXLLCORNER 0\r\nYLLCORNER 0\r\nCELLSIZE 1\r\n 0\t1\r\n"));
    EXPECT_FALSE(g.hasNoData);
    EXPECT_EQ(g.nodata, -9999);
    EXPECT_EQ(g.values, (std::vector<Real>{0, 1}));
}

TEST_F(AsciiGridTest, WriteReadWriteIsIdentical) {
    AsciiGrid g;
    g.rows = 2;
    g.cols = 3;
    g.xll = 0.1;
    g.yll = 1.0 / 3;
    g.cellSize = 10;
    g.values = {Real(0.1), Real(1) / 3, Real(-9999), Real(1e-30), Real(1234567.891), 0};
    writeAsciiGrid(dir.path / "a.asc", g);
    const AsciiGrid back = readAsciiGrid(dir.path / "a.asc");
    EXPECT_EQ(back.values, g.values);
    EXPECT_TRUE(sameGeometry(back, g));
    writeAsciiGrid(dir.path / "b.asc", back);
    EXPECT_EQ(dir.read("a.asc"), dir.read("b.asc"));
}

TEST_F(AsciiGridTest, EachMissingHeaderKeyIsNamed) {
    const std::string keys[] = {"ncols", "nrows", "xllcorner", "yllcorner", "cellsize"};
    for (const std::string& skip : keys) {
        std::string text;
        for (const std::string& key : keys)
            if (key != skip) text += key + " 1\n";
        const std::string message = error(text + "5\n");
        EXPECT_NE(message.find("manca: " + skip), std::string::npos) << message;
    }
}

TEST_F(AsciiGridTest, RejectsMalformedFiles) {
    const std::string bad[] = {
        "",
        kHeader,                                     // nessun valore
        kHeader + "1 2 3 4 5\n",                     // uno in meno
        kHeader + "1 2 3 4 5 6 7\n",                 // uno in più
        kHeader + "1 2 3 4 5 x\n",                   // non numerico
        kHeader + "1 2 3 4 5 6abc\n",                // numero con coda
        kHeader + "1 2 3 4 5 nan\n",                 // non finiti: romperebbero ogni confronto
        kHeader + "1 2 3 4 5 -inf\n",
        kHeader + "1 2 3 4 5 1e999\n",               // fuori intervallo
        kHeader + "NODATA_value nan\n1 2 3 4 5 6\n",
        kHeader + "ncols 3\n1 2 3 4 5 6\n",          // chiave ripetuta
        kHeader + "dx 10\n1 2 3 4 5 6\n",            // chiave sconosciuta
        "ncols 3\nnrows",                            // valore mancante
        "ncols 0\nnrows 1\nxllcorner 0\nyllcorner 0\ncellsize 1\n",
        "ncols -1\nnrows -1\nxllcorner 0\nyllcorner 0\ncellsize 1\n5\n",
        "ncols 1.5\nnrows 1\nxllcorner 0\nyllcorner 0\ncellsize 1\n5\n",
        "ncols 99999999999\nnrows 1\nxllcorner 0\nyllcorner 0\ncellsize 1\n5\n",
        "ncols 1\nnrows 1\nxllcorner 0\nyllcorner 0\ncellsize 0\n5\n",
        "ncols 1\nnrows 1\nxllcorner 0\nyllcorner 0\ncellsize nan\n5\n",
        "ncols 1\nnrows 1\nxllcorner inf\nyllcorner 0\ncellsize 1\n5\n",
    };
    for (const std::string& text : bad) EXPECT_NE(error(text), "") << text;
}

// Le griglie oltre il buffer di scrittura escono intere (circa 2.6 MB).
TEST_F(AsciiGridTest, LargeGridRoundTrip) {
    AsciiGrid g;
    g.rows = 300;
    g.cols = 500;
    g.cellSize = 10;
    for (int i = 0; i < g.rows * g.cols; ++i) g.values.push_back(Real(1) / Real(i + 3));
    writeAsciiGrid(dir.path / "big.asc", g);
    EXPECT_EQ(readAsciiGrid(dir.path / "big.asc").values, g.values);
}

TEST_F(AsciiGridTest, OutOfRangeIsNotCalledInvalid) {
    const std::string message = error(kHeader + "1 2 3 4 5 1e999\n");
    EXPECT_NE(message.find("fuori intervallo"), std::string::npos) << message;
}

// Un header che dichiara 4·10^18 celle in un file di pochi byte non deve provare ad allocarle.
TEST_F(AsciiGridTest, HugeHeaderIsRejectedBeforeAllocating) {
    const std::string message =
        error("ncols 2000000000\nnrows 2000000000\nxllcorner 0\nyllcorner 0\ncellsize 1\n1 2 3\n");
    EXPECT_NE(message.find("valori mancanti"), std::string::npos) << message;
}

TEST_F(AsciiGridTest, MissingFileAndDirectoryThrow) {
    EXPECT_THROW(readAsciiGrid(dir.path / "assente.asc"), std::runtime_error);
    EXPECT_THROW(readAsciiGrid(dir.path), std::runtime_error);
}

TEST_F(AsciiGridTest, WriteErrorsThrow) {
    AsciiGrid g;
    g.rows = g.cols = 2;
    EXPECT_THROW(writeAsciiGrid(dir.path / "x.asc", g), std::invalid_argument);  // values vuoto
    g.values.assign(4, 1);
    EXPECT_THROW(writeAsciiGrid(dir.path / "non" / "esiste.asc", g), std::runtime_error);
    // /dev/full accetta l'apertura e fallisce solo quando il buffer arriva al disco.
    EXPECT_THROW(writeAsciiGrid("/dev/full", g), std::runtime_error);
    EXPECT_THROW(writeStepCsv("/dev/full", std::vector<StepRecord>(1)), std::runtime_error);
}

TEST_F(AsciiGridTest, SameGeometryComparesEveryField) {
    const AsciiGrid a = [] {
        AsciiGrid g;
        g.rows = 2;
        g.cols = 3;
        g.cellSize = 10;
        return g;
    }();
    for (int field = 0; field < 5; ++field) {
        AsciiGrid b = a;
        if (field == 0) b.rows++;
        if (field == 1) b.cols++;
        if (field == 2) b.xll += 10;
        if (field == 3) b.yll += 10;
        if (field == 4) b.cellSize *= 2;
        EXPECT_FALSE(sameGeometry(a, b)) << field;
    }
    EXPECT_TRUE(sameGeometry(a, a));
}

TEST_F(AsciiGridTest, StepCsvHasDocumentedColumns) {
    StepRecord r;
    r.step = 3;
    r.totals.mass = 1.5;
    r.totals.totalOutflow = 0.25;
    r.totals.activeCells = 7;
    writeStepCsv(dir.path / "s.csv", std::vector<StepRecord>{r});
    EXPECT_EQ(dir.read("s.csv"), "step,mass,total_outflow,active_cells,seconds_compute,seconds_halo\n3,1.5,0.25,7,0,0\n");
}
