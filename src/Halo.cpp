#include "colata/Halo.hpp"
#include "colata/Mpi.hpp"

namespace colata{
    void exchangeHalo(const Grid& g, const HaloRows& rows, MPI_Comm comm){
        const CommInfo ci = commInfo(comm);
        if(ci.size == 1) return;

        const int up = ci.rank > 0 ? ci.rank - 1 : MPI_PROC_NULL;
        const int down = ci.rank < ci.size - 1 ? ci.rank + 1 : MPI_PROC_NULL;

        // Verso il basso: la mia ultima riga al rank sotto, la sua ultima riga dal rank sopra.
        MPI_Sendrecv(rows.sendDown, g.cols, mpiReal(), down, 0, rows.recvAbove, g.cols, mpiReal(), up, 0, comm, MPI_STATUS_IGNORE);
        // Verso l'alto: la mia prima riga al rank sopra, la sua prima riga dal rank sotto.
        MPI_Sendrecv(rows.sendUp, g.cols, mpiReal(), up, 1, rows.recvBelow, g.cols, mpiReal(), down, 1, comm, MPI_STATUS_IGNORE);
    }
}

