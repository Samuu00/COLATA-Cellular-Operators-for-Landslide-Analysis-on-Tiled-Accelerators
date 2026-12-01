#pragma once
#include <cstddef>

#include "Real.hpp"

namespace colata{
    // Striscia locale di righe con 1 riga di halo sopra e sotto (D4), row-major.
    // In M1 c'è un solo rank: firstRow = 0, localRows = globalRows.
    // Le righe di halo ai bordi del dominio hanno z = nodata: i vicini lì sono non validi.
    struct Grid{
        int globalRows = 0, cols = 0;
        int firstRow = 0, localRows = 0;
        Real cellSize = 0, nodata = -9999;

        // localRow in [-1, localRows]
        COLATA_HD int idx(int localRow, int col) const { return (localRow + 1) * cols + col; }
        COLATA_HD bool isInside(int globalRow, int col) const {
            return globalRow >= 0 && globalRow < globalRows && col >= 0 && col < cols;
        }
        COLATA_HD size_t storageSize() const {
            return static_cast<size_t>(localRows + 2) * static_cast<size_t>(cols);
        }
    };
}
