#include "colata/Metrics.hpp"

#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>

namespace colata {
    void writeStepCsv(const std::filesystem::path& file, std::span<const StepRecord> records) {
        std::ofstream out(file);
        if (!out) throw std::runtime_error(file.string() + ": impossibile scrivere il file");
        out << "step,mass,total_outflow,active_cells,seconds_compute,seconds_halo\n";
        out << std::setprecision(std::numeric_limits<double>::max_digits10);
        for (const StepRecord& r : records)
            out << r.step << ',' << r.totals.mass << ',' << r.totals.totalOutflow << ',' << r.totals.activeCells << ','
                << r.secondsCompute << ',' << r.secondsHalo << '\n';
        out.close();  // svuota il buffer: un disco pieno si vede solo qui
        if (!out) throw std::runtime_error(file.string() + ": errore di scrittura");
    }

    void writeScenarioCsv(const std::filesystem::path& file, std::span<const ScenarioResult> rows){
        std::ofstream out(file);
        if(!out) throw std::runtime_error(file.string() + ": impossibile scrivere il file");
        out << "id,steps,final_mass,invaded_cells,trail_cells_hit,touched_border,seconds\n";
        out << std::setprecision(std::numeric_limits<double>::max_digits10);
        for(const ScenarioResult& r : rows)
            out << r.id << ',' << r.steps << ',' << r.finalMass << ',' << r.invadedCells << ',' << r.trailCellsHit << ','
                << r.touchedBorder << ',' << r.seconds << '\n';
        out.close();
        if(!out) throw std::runtime_error(file.string() + ": errore di scrittura");
    }
}
