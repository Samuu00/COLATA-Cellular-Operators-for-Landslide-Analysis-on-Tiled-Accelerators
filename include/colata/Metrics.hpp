#pragma once

#include <filesystem>
#include <span>

namespace colata {
    struct StepTotals{
        double mass = 0; // Σ h sulle celle valide [m · celle]; il volume è mass · cellSize²
        double totalOutflow = 0; // Σ dei deflussi del passo
        long activeCells = 0; // celle con h > p_epsilon
    };

    struct StepRecord{
        int step = 0; // Stato iniziale
        StepTotals totals;
        double secondsCompute = 0; // σ1, σ2 e riduzione, dall'ultima riga registrata
        double secondsHalo = 0;
    };

    void writeStepCsv(const std::filesystem::path& file, std::span<const StepRecord> records);
}
