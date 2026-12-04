#include <omp.h>
#include <algorithm>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "colata/AsciiGrid.hpp"
#include "colata/Config.hpp"
#include "colata/CpuBackend.hpp"
#include "colata/Metrics.hpp"
#include "colata/Simulation.hpp"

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

    int run(int argc, const char* const* argv) {
        using namespace colata;
        KeyValues args = parseArgs(argc, argv);
        const auto configIt = args.find("config");
        if (configIt == args.end()) throw std::runtime_error("manca --config");
        const std::filesystem::path configFile = configIt->second;
        args.erase(configIt);

        const RunConfig cfg = loadConfig(configFile, args);
        if (cfg.mode != RunConfig::Mode::Domain) throw std::runtime_error("M1: solo mode = domain");
        if (cfg.threads > 0) omp_set_num_threads(cfg.threads);

        const AsciiGrid dem = readAsciiGrid(cfg.dem);
        const AsciiGrid source = readAsciiGrid(cfg.source);
        const InitialState init = makeInitialState(dem, source);
        if (std::ranges::all_of(init.h, [](Real h) { return h == 0; }))
            throw std::runtime_error(cfg.source.string() + ": la sorgente è vuota o cade tutta su celle nodata del DEM");
        if (init.droppedThickness > 0)
            std::cerr << "attenzione: " << init.droppedThickness * dem.cellSize * dem.cellSize
                      << " m3 di sorgente cadono su celle nodata del DEM e sono scartati\n";
        const Grid& g = init.grid;

        CpuBackend backend(g);
        backend.upload(g, init.z, init.h);
        std::filesystem::create_directories(cfg.outputDir);

        std::vector<Real> h(init.h.size()), hMax(init.h.size());
        auto snapshot = [&](int step) {
            backend.download(g, h, hMax);
            char name[32];
            std::snprintf(name, sizeof name, "h_%06d.asc", step);
            writeAsciiGrid(cfg.outputDir / name, asGrid(dem, h));
        };

        std::cout << "griglia " << g.globalRows << " x " << g.cols << ", " << cfg.steps << " passi, p_r = " << cfg.params.p_r
        << ", p_epsilon = " << cfg.params.p_epsilon
        << ", thread = " << omp_get_max_threads() << '\n';
        const RunResult result = runDomain(backend, g, cfg, snapshot);

        backend.download(g, h, hMax);
        writeAsciiGrid(cfg.outputDir / "h_final.asc", asGrid(dem, h));
        writeAsciiGrid(cfg.outputDir / "h_max.asc", asGrid(dem, hMax));
        writeStepCsv(cfg.outputDir / "steps.csv", result.history);

        const StepTotals& first = result.history.front().totals;
        const StepTotals& last = result.history.back().totals;
        double seconds = 0;
        for (const StepRecord& r : result.history) seconds += r.secondsCompute;
        std::cout << "passi eseguiti: " << result.stepsDone << (result.stoppedEarly ? " (arresto per deflusso)" : "")
                << "\nmassa iniziale " << first.mass << ", finale " << last.mass << ", errore relativo "
                << (first.mass > 0 ? (last.mass - first.mass) / first.mass : 0.0) << "\ncelle attive " << last.activeCells
                << ", tempo di calcolo " << seconds << " s\n";
        return 0;
    }
}

int main(int argc, char** argv) {
    if (argc < 2 || std::string_view(argv[1]) != "run") {
        std::cerr << kUsage;
        return 2;
    }
    try {
        return run(argc - 2, argv + 2);
    } catch (const std::exception& e) {
        std::cerr << "errore: " << e.what() << '\n';
        return 1;
    }
}
