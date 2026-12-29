#include <gtest/gtest.h>

#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "TempDir.hpp"
#include "colata/Config.hpp"

using namespace colata;

namespace {
    KeyValues minimal() {
        return {{"dem", "/d/dem.asc"}, {"source", "/d/src.asc"}, {"output_dir", "/out"},
                {"steps", "10"},       {"p_r", "0.5"},           {"p_epsilon", "0.001"}};
    }
    // Messaggio dell'errore, vuoto se la configurazione è accettata.
    std::string error(const KeyValues& kv) {
        try {
            makeConfig(kv);
        } catch (const std::runtime_error& e) {
            return e.what();
        }
        return {};
    }
    KeyValues parse(const std::vector<const char*>& argv) { return parseArgs(static_cast<int>(argv.size()), argv.data()); }
}

TEST(ReadKeyValues, CommentsBlanksAndSpaces) {
    std::istringstream in("# commento\n\n  steps =  10 # dopo\r\np_r=0.5\ntrails =\n");
    EXPECT_EQ(readKeyValues(in), (KeyValues{{"steps", "10"}, {"p_r", "0.5"}, {"trails", ""}}));
}

TEST(ReadKeyValues, ErrorsNameTheLine) {
    for (const char* text : {"\nsenza uguale\n", "a = 1\n= 2\n", "p_r = 1\np_r = 2\n"}) {
        std::istringstream in(text);
        try {
            readKeyValues(in);
            ADD_FAILURE() << text;
        } catch (const std::runtime_error& e) {
            EXPECT_NE(std::string(e.what()).find("riga 2"), std::string::npos) << e.what();
        }
    }
}

TEST(ParseArgs, BothForms) {
    EXPECT_EQ(parse({"--steps=5", "--dem", "a=b.asc", "--x="}), (KeyValues{{"steps", "5"}, {"dem", "a=b.asc"}, {"x", ""}}));
    EXPECT_TRUE(parse({}).empty());
    EXPECT_THROW(parse({"steps"}), std::runtime_error);
    EXPECT_THROW(parse({"--"}), std::runtime_error);
    EXPECT_THROW(parse({"--steps"}), std::runtime_error);
    EXPECT_THROW(parse({"--steps=1", "--steps", "2"}), std::runtime_error);   // ripetuta
    EXPECT_THROW(parse({"--dem", "--steps", "2"}), std::runtime_error);       // manca il valore di --dem
    EXPECT_EQ(parse({"--x", "-1"}), (KeyValues{{"x", "-1"}}));
}

TEST(MakeConfig, DefaultsAndValues) {
    const RunConfig c = makeConfig(minimal());
    EXPECT_EQ(c.steps, 10);
    EXPECT_EQ(c.params.p_r, Real(0.5));
    EXPECT_EQ(c.params.p_epsilon, Real(0.001));
    EXPECT_EQ(c.reduceEvery, 1);
    EXPECT_EQ(c.snapshotEvery, 0);
    EXPECT_EQ(c.stopOutflowEpsilon, 0);
    EXPECT_EQ(c.reachThreshold, 0);
    EXPECT_EQ(c.threads, 0);
    EXPECT_EQ(c.mode, RunConfig::Mode::Domain);
    EXPECT_EQ(c.backend, RunConfig::Backend::Cpu);
    EXPECT_EQ(c.outputDir, "/out");

    KeyValues kv = minimal();
    kv.erase("source");
    kv.merge(KeyValues{{"mode", "scenarios"}, {"scenarios", "s.csv"}, {"trails", "t.asc"}, {"snapshot_every", "3"},
                       {"reduce_every", "2"}, {"stop_outflow_epsilon", "1e-3"}, {"reach_threshold", "0.25"},
                       {"threads", "6"}, {"backend", "cuda"}});
    const RunConfig s = makeConfig(kv);
    EXPECT_EQ(s.mode, RunConfig::Mode::Scenarios);
    EXPECT_EQ(s.scenarios, "s.csv");
    EXPECT_EQ(s.trails, "t.asc");
    EXPECT_EQ(s.snapshotEvery, 3);
    EXPECT_EQ(s.reduceEvery, 2);
    EXPECT_EQ(s.stopOutflowEpsilon, Real(1e-3));
    EXPECT_EQ(s.reachThreshold, Real(0.25));
    EXPECT_EQ(s.threads, 6);
    EXPECT_EQ(s.backend, RunConfig::Backend::Cuda);
}

TEST(MakeConfig, MissingOrEmptyRequiredKeyIsNamed) {
    for (const char* key : {"dem", "output_dir", "steps", "p_r", "p_epsilon", "source"}) {
        KeyValues kv = minimal();
        kv[key] = "";
        EXPECT_NE(error(kv).find(key), std::string::npos) << key;
        kv.erase(key);
        EXPECT_NE(error(kv).find(key), std::string::npos) << key;
    }
}

TEST(MakeConfig, RejectsInvalidValuesAndNamesTheKey) {
    const std::pair<std::string, const char*> bad[] = {
        {"steps", "0"},           {"steps", "-1"},          {"steps", "1.5"},         {"steps", "10x"},
        {"steps", "99999999999"}, {"p_r", "0"},             {"p_r", "1.01"},          {"p_r", "nan"},
        {"p_r", "abc"},           {"p_epsilon", "-1"},      {"p_epsilon", "inf"},     {"p_epsilon", "nan"},
        {"reduce_every", "0"},    {"snapshot_every", "-1"}, {"stop_outflow_epsilon", "-1"},
        {"stop_outflow_epsilon", "nan"}, {"reach_threshold", "-0.1"}, {"reach_threshold", "inf"},
        {"mode", "altro"},        {"mode", "scenarios"},    {"sconosciuta", "1"},
        {"threads", "-1"},        {"threads", "1.5"},       {"threads", "1025"},
        {"backend", "gpu"}};
    for (const auto& [key, value] : bad) {
        KeyValues kv = minimal();
        kv[key] = value;
        EXPECT_NE(error(kv).find(key == "mode" ? "scenarios" : key), std::string::npos) << key << '=' << value;
    }
}

TEST(LoadConfig, RelativePathsAndOverrides) {
    TempDir dir;
    const auto file = dir.write("a.cfg",
                                "dem = ../dem.asc\nsource = /abs/src.asc\noutput_dir = out\ntrails =\n"
                                "steps = 10\np_r = 0.5\np_epsilon = 0.001\n");
    const RunConfig c = loadConfig(file, {{"steps", "20"}, {"output_dir", "qui"}});
    EXPECT_EQ(c.dem, dir.path / "../dem.asc");  // dal file: relativo alla sua cartella
    EXPECT_EQ(c.source, "/abs/src.asc");        // assoluto: invariato
    EXPECT_EQ(c.outputDir, "qui");              // da riga di comando: relativo alla cartella corrente
    EXPECT_EQ(c.steps, 20);                     // l'override vince
    EXPECT_TRUE(c.trails.empty());              // vuoto resta vuoto, non diventa la cartella del config

    EXPECT_THROW(loadConfig(dir.path / "assente.cfg", {}), std::runtime_error);
    EXPECT_THROW(loadConfig(file, {{"source", ""}}), std::runtime_error);
    EXPECT_THROW(loadConfig(file, {{"boh", "1"}}), std::runtime_error);
}

TEST(LoadConfig, EmptyRequiredPathInFileIsMissing) {
    TempDir dir;
    const auto file = dir.write("a.cfg", "dem =\nsource = s.asc\noutput_dir = out\nsteps = 1\np_r = 1\np_epsilon = 0\n");
    EXPECT_THROW(loadConfig(file, {}), std::runtime_error);
}
