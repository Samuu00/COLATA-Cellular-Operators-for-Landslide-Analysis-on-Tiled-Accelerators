#pragma once

#include <filesystem>
#include <istream>
#include <map>
#include <string>

#include "Real.hpp"
#include "Params.hpp"

namespace colata{
    struct RunConfig{
        enum class Mode{ Domain, Scenarios };
        enum class Backend{ Cpu, Cuda };

        std::filesystem::path dem, trails, outputDir;
        int steps = 0;
        int snapshotEvery = 0;
        Real stopOutflowEpsilon = 0;
        Real reachThreshold = 0; // una cella è raggiunta se hMax > reachThreshold (modo scenari)
        int reduceEvery = 1;
        int threads = 0; // thread OpenMP; 0 = default (OMP_NUM_THREADS)
        ModelParams params{};
        Mode mode = Mode::Domain;
        Backend backend = Backend::Cpu;
        std::filesystem::path source, scenarios;
    };

    using KeyValues = std::map<std::string, std::string>;

    // Righe "chiave = valore"; '#' inizia un commento; righe vuote ignorate.
    KeyValues readKeyValues(std::istream& in);
    // Argomenti "--chiave=valore" o "--chiave valore".
    KeyValues parseArgs(int argc, const char* const* argv);
    // Chiavi sconosciute, numeri non validi o chiavi obbligatorie mancanti → std::runtime_error.
    RunConfig makeConfig(const KeyValues& kv);
    // I percorsi relativi del file si risolvono rispetto alla cartella del file; quelli in `overrides`
    // (riga di comando) rispetto alla cartella corrente. Gli override vincono sul file.
    RunConfig loadConfig(const std::filesystem::path& file, const KeyValues& overrides);
}
