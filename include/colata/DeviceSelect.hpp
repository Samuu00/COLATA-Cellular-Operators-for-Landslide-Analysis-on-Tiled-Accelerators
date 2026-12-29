#pragma once

#include <mpi.h>

namespace colata {
    int localRank(MPI_Comm world);
    void selectDevice(int localRank);
}