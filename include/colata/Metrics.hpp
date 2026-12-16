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

    // Somme di una riga locale
    struct RowTotals{
        double mass = 0;
        double outflow = 0;
        long active = 0;
    };

    inline StepTotals sumRows(std::span<const RowTotals> rows){
        StepTotals t;
        for(const RowTotals& r : rows){
            t.mass += r.mass;
            t.totalOutflow += r.outflow;
            t.activeCells += r.active;
        }
        return t;
    }

    struct ScenarioResult{
        int id = 0;
        int steps = 0;
        double finalMass = 0;
        long invadedCells = 0;
        long trailCellsHit = 0;
        long touchedBorder = 0;
        double seconds = 0;
    };

    void writeStepCsv(const std::filesystem::path& file, std::span<const StepRecord> records);
    void writeScenarioCsv(const std::filesystem::path& file, std::span<const ScenarioResult> rows);
}
