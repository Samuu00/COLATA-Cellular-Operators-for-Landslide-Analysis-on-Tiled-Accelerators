#include <stdexcept>

#include "colata/DeviceSelect.hpp"
#include "colata/CudaCheck.hpp"

namespace colata{
    int localRank(MPI_Comm world){
        MPI_Comm node = MPI_COMM_NULL;
        MPI_Comm_split_type(world, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node);
        int rank = 0;
        MPI_Comm_rank(node, &rank);
        MPI_Comm_free(&node);
        return rank;
    }

    void selectDevice(int localRank){
        int devices = 0;
        COLATA_CUDA_CHECK(cudaGetDeviceCount(&devices));
        if(devices == 0) throw std::runtime_error("backend cuda: nessuna GPU visibile");
        COLATA_CUDA_CHECK(cudaSetDevice(localRank % devices));
    }
}
