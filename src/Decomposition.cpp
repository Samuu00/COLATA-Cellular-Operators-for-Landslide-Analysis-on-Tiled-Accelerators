#include "colata/Decomposition.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>

#include "colata/Mpi.hpp"

namespace colata{
    namespace{
        struct Layout{
            std::vector<int> counts, displs;
        };

        Layout layout(int size, int globalRows, int cols){
            Layout l;
            for(int r = 0; r < size; ++r){
                const Strip s = stripOf(r, size, globalRows);
                const long long count = static_cast<long long>(s.rows) * cols;
                const long long displ = static_cast<long long>(s.firstRow) * cols;

                if(count > std::numeric_limits<int>::max() || displ > std::numeric_limits<int>::max())
                    throw std::runtime_error("striscia troppo grande per MPI (più di 2^31 elementi): servono più rank");

                l.counts.push_back(static_cast<int>(count));
                l.displs.push_back(static_cast<int>(displ));
            }
            return l;
        }
    }

    Strip stripOf(int rank, int size, int globalRows){
        if(size <= 0 || rank < 0 || rank >= size) throw std::invalid_argument("stripOf: size o rank non validi");
        if(size > globalRows) throw std::invalid_argument("ogni rank deve avere una riga, troppi rank");

        const int base = globalRows / size, extra = globalRows % size;
        return { rank * base + std::min(rank, extra), base + (rank < extra ? 1 : 0) };
    }

    Grid localGrid(const Grid& global, int rank, int size){
        const Strip s = stripOf(rank, size, global.globalRows);
        Grid g = global;
        g.firstRow = s.firstRow;
        g.localRows = s.rows;
        return g;
    }

    std::vector<Real> scatterRows(std::span<const Real> full, int globalRows, int cols, MPI_Comm comm){
        const CommInfo ci = commInfo(comm);
        if(ci.size == 1) return std::vector<Real>(full.begin(), full.end());

        const Layout l = layout(ci.size, globalRows, cols);
        std::vector<Real> local(static_cast<size_t>(l.counts[ci.rank]));
        MPI_Scatterv(full.data(), l.counts.data(), l.displs.data(), mpiReal(), local.data(), l.counts[ci.rank], mpiReal(), 0, comm);
        return local;
    }

    void gatherRows(std::span<const Real> local, std::span<Real> full, int globalRows, int cols, MPI_Comm comm){
        const CommInfo ci = commInfo(comm);
        if(ci.size == 1){
            std::copy(local.begin(), local.end(), full.begin());
            return;
        }

        const Layout l = layout(ci.size, globalRows, cols);
        MPI_Gatherv(local.data(), l.counts[ci.rank], mpiReal(), full.data(), l.counts.data(), l.displs.data(), mpiReal(), 0, comm);
    }
}
