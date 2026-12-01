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
}
