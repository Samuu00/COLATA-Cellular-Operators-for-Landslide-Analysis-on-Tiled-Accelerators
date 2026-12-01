#pragma once

#include "Real.hpp"

namespace colata{
    // von Neumann, ordine fisso usato ovunque:
    //   0 = (-1,0) nord, 1 = (0,-1) ovest, 2 = (0,1) est, 3 = (1,0) sud
    // Funzioni e non array globali: un array constexpr a livello di namespace non è leggibile da un kernel CUDA.
    inline constexpr int kNeighbors = 4;

    COLATA_HD constexpr int dRow(int n){ return n == 0 ? -1 : (n == 3 ? 1 : 0); }
    COLATA_HD constexpr int dCol(int n){ return n == 1 ? -1 : (n == 2 ? 1 : 0); }

    // Il deflusso del vicino n verso di me sta in o[opposite(n)] del vicino.
    COLATA_HD constexpr int opposite(int n) { return 3 - n; }
}
