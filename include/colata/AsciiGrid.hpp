#pragma once

#include <filesystem>
#include <vector>

#include "Real.hpp"

namespace colata{
    // ESRI ASCII grid: ncols, nrows, xllcorner, yllcorner, cellsize, [NODATA_value], poi nrows·ncols valori,
    // riga 0 = nord. NODATA_value è facoltativo: se manca hasNoData = false e nessuna cella è nodata.
    struct AsciiGrid{
        int rows = 0, cols = 0;
        double xll = 0, yll = 0, cellSize = 0, nodata = -9999;
        bool hasNoData = false;
        std::vector<Real> values;
    };

    // Errore (std::runtime_error con file e motivo) su header incompleto, valori mancanti o in più.
    AsciiGrid readAsciiGrid(const std::filesystem::path& file);
    // Scrive sempre NODATA_value; i valori con la forma più corta che si rilegge identica.
    void writeAsciiGrid(const std::filesystem::path& file, const AsciiGrid& grid);
    // Stessa geometria (dimensioni, origine, cella): per controllare che DEM e sorgente siano allineati.
    bool sameGeometry(const AsciiGrid& a, const AsciiGrid& b);
}
