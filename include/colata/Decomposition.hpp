#pragma once

#include <mpi.h>
#include <span>
#include <vector>

#include "Grid.hpp"
#include "Real.hpp"

namespace colata{
    struct Strip{
        int firstRow, rows;
    };

    // Le prime (globalRows % size) strisce hanno una riga in più. Richiede 0 <= rank < size <= globalRows:
    // una striscia vuota spezzerebbe la catena dei vicini dell'halo.
    Strip stripOf(int rank, int size, int globalRows);

    // La Grid locale di un rank: stessa geometria, solo le righe della sua striscia.
    Grid localGrid(const Grid& global, int rank, int size);

    // Il rank 0 passa il campo intero (globalRows · cols), gli altri uno span vuoto. Ognuno riceve la sua striscia
    // senza halo. Con un rank solo è una copia.
    std::vector<Real> scatterRows(std::span<const Real> full, int globalRows, int cols, MPI_Comm comm);

    // L'inverso: `full` (globalRows · cols) serve solo sul rank 0, gli altri passano uno span vuoto.
    void gatherRows(std::span<const Real> local, std::span<Real> full, int globalRows, int cols, MPI_Comm comm);
}
