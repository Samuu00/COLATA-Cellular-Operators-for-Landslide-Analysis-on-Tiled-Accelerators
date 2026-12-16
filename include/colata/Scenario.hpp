#pragma once

#include <cstddef>
#include <filesystem>
#include <span>
#include <vector>

#include "Params.hpp"
#include "Real.hpp"

namespace colata{
    // Geometria del DEM nel suo sistema di riferimento; la riga 0 è quella a nord.
    struct Georef{
        int rows = 0, cols = 0;
        double xll = 0, yll = 0, cellSize = 0;
    };

    struct Scenario{
        int id = 0;
        double x = 0, y = 0;  // centro della sorgente, nel sistema del DEM
        Real radius = 0;      // [m]
        Real thickness = 0;   // [m]
        ModelParams params{};
    };

    // CSV "id,x,y,radius,thickness,p_r,p_epsilon"; p_r e p_epsilon vuoti → quelli di `defaults`.
    std::vector<Scenario> readScenarios(const std::filesystem::path& file, const ModelParams& defaults);

    // Indici (riga · cols + colonna) delle celle valide (z != nodata) il cui centro dista al più `radius` dal
    // centro della sorgente. Vuoto se nessuna cella valida cade nel raggio.
    std::vector<std::size_t> sourceCells(const Scenario& s, const Georef& geo, std::span<const Real> z, Real nodata);
}
