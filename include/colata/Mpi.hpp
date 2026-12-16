#pragma once

#include <mpi.h>
#include <stdexcept>
#include <type_traits>

#include "Real.hpp"

namespace colata{
    inline MPI_Datatype mpiReal(){
        if constexpr(std::is_same_v<Real, double>) return MPI_DOUBLE;
        else return MPI_FLOAT;
    }

    struct CommInfo{ int rank = 0, size = 1; };

    inline CommInfo commInfo(MPI_Comm comm){
        int initialized = 0;
        MPI_Initialized(&initialized);
        CommInfo c;
        if(initialized){
            MPI_Comm_rank(comm, &c.rank);
            MPI_Comm_size(comm, &c.size);
        }

        return c;
    }

    // Solo il thread principale chiama MPI
    class MpiEnv{
        public:
            MpiEnv(int& argc, char**& argv){
                int provided = 0;
                MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
                if(provided < MPI_THREAD_FUNNELED) throw std::runtime_error("MPI senza MPI_THREAD_FUNNELED");
            }

            MpiEnv(const MpiEnv&) = delete;
            MpiEnv& operator=(const MpiEnv&) = delete;
            ~MpiEnv(){ MPI_Finalize(); }
    };
}
