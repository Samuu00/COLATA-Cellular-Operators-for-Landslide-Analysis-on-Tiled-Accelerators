#pragma once

#include <chrono>
#include <functional>
#include <vector>

#include "AsciiGrid.hpp"
#include "Backend.hpp"
#include "Config.hpp"
#include "Grid.hpp"
#include "Metrics.hpp"

namespace colata{
    struct InitialState{
        Grid grid;
        std::vector<Real> z, h;
        double droppedThickness = 0;  // spessore di sorgente caduto su celle nodata, quindi scartato [m · celle]
    };

    InitialState makeInitialState(const AsciiGrid& dem, const AsciiGrid& source);

    struct RunResult{
        int stepsDone = 0;
        bool stoppedEarly = false;
        std::vector<StepRecord> history;
    };

    template <ModelBackend B>
    RunResult runDomain(B& backend, const Grid& g, const RunConfig& cfg, const std::function<void(int step)>& onSnapshot = {}){
        using Clock = std::chrono::steady_clock;
        RunResult result;
        result.history.push_back({0, backend.reduce(g, cfg.params), 0.0, 0.0});

        double secondsSinceRecord = 0;
        for(int step = 1; step <= cfg.steps; ++step){
            const auto t0 = Clock::now();
            backend.computeOutflows(g, cfg.params, 0, g.localRows);
            backend.updateThickness(g, 0, g.localRows);
            backend.swapThickness();
            result.stepsDone = step;

            const bool record = step % cfg.reduceEvery == 0 || step == cfg.steps;
            StepTotals t;
            if (record) t = backend.reduce(g, cfg.params);
            secondsSinceRecord += std::chrono::duration<double>(Clock::now() - t0).count();  // riduzione compresa

            if (cfg.snapshotEvery > 0 && step % cfg.snapshotEvery == 0 && onSnapshot) onSnapshot(step);

            if (record) {
                result.history.push_back({step, t, secondsSinceRecord, 0.0});
                secondsSinceRecord = 0;
                if (t.totalOutflow < cfg.stopOutflowEpsilon) {
                    result.stoppedEarly = true;
                    break;
                }
            }
        }

        return result;
    }
}
