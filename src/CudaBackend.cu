#include "colata/CudaBackend.cuh"

#include <stdexcept>
#include <utility>

#include "colata/CudaCheck.hpp"
#include "colata/Fields.hpp"

namespace colata{
    namespace{
        constexpr int kBlockX = 32, kBlockY = 32;
        constexpr int kRowBlock = 64;

        __global__ void outflowKernel(Fields f, Grid g, ModelParams p, int rowBegin, int rowEnd){
            const int c = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
            const int r = rowBegin + static_cast<int>(blockIdx.y * blockDim.y + threadIdx.y);

            if(c < g.cols && r < rowEnd) outflowCell(f, g, p, r, c);
        }

        __global__ void thicknessKernel(Fields f, Grid g, int rowBegin, int rowEnd){
            const int c = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
            const int r = rowBegin + static_cast<int>(blockIdx.y * blockDim.y + threadIdx.y);

            if(c < g.cols && r < rowEnd) thicknessCell(f, g, r, c);
        }

        // Un thread per riga: somma nello stesso ordine della CPU, quindi stessi bit.
        // ponytail: con righe lunghe e reduce_every = 1 può costare più di σ1 e σ2; riduzione a blocchi in M6, se il profilo lo dice.
        __global__ void rowTotalsKernel(Fields f, Grid g, ModelParams p, RowTotals* out){
            const int r = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
            if(r < g.localRows) out[r] = rowSum(f, g, p, r);
        }

        dim3 cellGrid(int cols, int rows){ return dim3((cols + kBlockX - 1) / kBlockX, (rows + kBlockY - 1) / kBlockY); }

        void copy(void* dst, const void* src, size_t bytes, cudaMemcpyKind kind){ COLATA_CUDA_CHECK(cudaMemcpy(dst, src, bytes, kind)); }

        bool hasAbove(const Grid& g){ return g.firstRow > 0; }
        bool hasBelow(const Grid& g){ return g.firstRow + g.localRows < g.globalRows; }

        // I comandi vanno in ordine su un solo stream, e ogni cudaMemcpy verso l'host aspetta i kernel lanciati prima.
        // Si aspetta qui solo se c'è un halo, altrimenti il tempo dei kernel finirebbe in secondsHalo.
        void finishKernel(const Grid& g){
            COLATA_CUDA_CHECK(cudaGetLastError());
            if(hasAbove(g) || hasBelow(g)) COLATA_CUDA_CHECK(cudaDeviceSynchronize());
        }
    }

    CudaBackend::CudaBackend(const Grid& g)
    :   storage_(g.storageSize()),
        inner_(static_cast<size_t>(g.localRows) * g.cols),
        cols_(g.cols),
        localRows_(g.localRows),
        rows_(static_cast<size_t>(g.localRows))

    {
        try{
            const size_t bytes = storage_ * sizeof(Real);
            auto allocate = [&](Real*& field){
                COLATA_CUDA_CHECK(cudaMalloc(&field, bytes));
                COLATA_CUDA_CHECK(cudaMemset(field, 0, bytes));
            };

            allocate(z_);
            allocate(h_);
            allocate(hNext_);
            allocate(hMax_);
            for(Real*& o : o_) allocate(o);
            COLATA_CUDA_CHECK(cudaMalloc(&deviceRows_, rows_.size() * sizeof(RowTotals)));
            COLATA_CUDA_CHECK(cudaMallocHost(&staging_, 4 * static_cast<std::size_t>(cols_) * sizeof(Real)));

            // Fuori dal dominio (sopra e sotto) z = nodata: con 0 la colata uscirebbe dal bordo.
            const std::vector<Real> nodata(static_cast<size_t>(cols_), g.nodata);
            for(const int row : {-1, g.localRows}) copy(z_ + g.idx(row, 0), nodata.data(), cols_ * sizeof(Real), cudaMemcpyHostToDevice);

        } catch(...){
            release();
            throw;
        }
    }

    CudaBackend::~CudaBackend() { release(); }

    void CudaBackend::release() noexcept {
        cudaFree(z_);
        cudaFree(h_);
        cudaFree(hNext_);
        cudaFree(hMax_);
        for (Real* o : o_) cudaFree(o);
        cudaFree(deviceRows_);
        if (staging_) cudaFreeHost(staging_);
    }

    Fields CudaBackend::fields() const { return {z_, h_, hNext_, {o_[0], o_[1], o_[2], o_[3]}, hMax_}; }

    void CudaBackend::upload(const Grid& g, std::span<const Real> z, std::span<const Real> h){
        if (z.size() != inner_ || h.size() != inner_)
            throw std::invalid_argument("CudaBackend: i campi non hanno localRows · cols elementi");

        const std::size_t bytes = inner_ * sizeof(Real);
        const int first = g.idx(0, 0);
        copy(z_ + first, z.data(), bytes, cudaMemcpyHostToDevice);
        copy(h_ + first, h.data(), bytes, cudaMemcpyHostToDevice);
        copy(hMax_ + first, h.data(), bytes, cudaMemcpyHostToDevice);
        for (Real* o : o_) COLATA_CUDA_CHECK(cudaMemset(o, 0, storage_ * sizeof(Real)));
    }

    void CudaBackend::computeOutflows(const Grid& g, const ModelParams& p, int rowBegin, int rowEnd){
        if(rowEnd <= rowBegin) return;
        outflowKernel<<<cellGrid(g.cols, rowEnd - rowBegin), dim3(kBlockX, kBlockY)>>>(fields(), g, p, rowBegin, rowEnd);
        finishKernel(g);
    }

    void CudaBackend::updateThickness(const Grid& g, int rowBegin, int rowEnd){
        if(rowEnd <= rowBegin) return;
        thicknessKernel<<<cellGrid(g.cols, rowEnd - rowBegin), dim3(kBlockX, kBlockY)>>>(fields(), g, rowBegin, rowEnd);
        finishKernel(g);
    }

    void CudaBackend::swapThickness(){ std::swap(h_, hNext_); }

    void CudaBackend::rowTotals(const Grid& g, const ModelParams& p, std::span<RowTotals> out) const {
        if (out.size() != static_cast<std::size_t>(localRows_))
            throw std::invalid_argument("CudaBackend::rowTotals: out non ha localRows elementi");

        rowTotalsKernel<<<(localRows_ + kRowBlock - 1) / kRowBlock, kRowBlock>>>(fields(), g, p, deviceRows_);
        COLATA_CUDA_CHECK(cudaGetLastError());
        copy(out.data(), deviceRows_, out.size_bytes(), cudaMemcpyDeviceToHost);
    }

    StepTotals CudaBackend::reduce(const Grid& g, const ModelParams& p) const {
        rowTotals(g, p, rows_);
        return sumRows(rows_);
    }

    HaloRows CudaBackend::deviceHalo(const Grid& g, HaloField f) const {
        const int last = g.localRows - 1;
        auto rows = [&](Real* up, Real* down) -> HaloRows {
            return {up + g.idx(0, 0), down + g.idx(last, 0), down + g.idx(-1, 0), up + g.idx(g.localRows, 0)};
        };

        switch(f){
            case HaloField::Elevation: return rows(z_, z_);
            case HaloField::Thickness: return rows(h_, h_);
            case HaloField::OutflowsSouthNorth: return rows(o_[0], o_[opposite(0)]);
        }

        throw std::invalid_argument("CudaBackend: campo di halo sconosciuto");
    }

    HaloRows CudaBackend::hostHalo() const {
        return {staging_, staging_ + cols_, staging_ + 2 * cols_, staging_ + 3 * cols_};
    }

    HaloRows CudaBackend::haloRows(const Grid& g, HaloField f) {
        const HaloRows device = deviceHalo(g, f), host = hostHalo();
        const std::size_t bytes = static_cast<std::size_t>(cols_) * sizeof(Real);

        if (hasAbove(g)) copy(host.sendUp, device.sendUp, bytes, cudaMemcpyDeviceToHost);
        if (hasBelow(g)) copy(host.sendDown, device.sendDown, bytes, cudaMemcpyDeviceToHost);
        return host;
    }

    void CudaBackend::commitHalo(const Grid& g, HaloField f) {
        const HaloRows device = deviceHalo(g, f), host = hostHalo();
        const std::size_t bytes = static_cast<std::size_t>(cols_) * sizeof(Real);

        // Ai bordi del dominio non arriva niente (MPI_PROC_NULL): l'halo sul device resta com'è.
        if (hasAbove(g)) copy(device.recvAbove, host.recvAbove, bytes, cudaMemcpyHostToDevice);
        if (hasBelow(g)) copy(device.recvBelow, host.recvBelow, bytes, cudaMemcpyHostToDevice);
    }

    void CudaBackend::download(const Grid& g, std::span<Real> h, std::span<Real> hMax) const {
        if (h.size() != inner_ || hMax.size() != inner_)
            throw std::invalid_argument("CudaBackend: i campi non hanno localRows · cols elementi");

        const std::size_t bytes = inner_ * sizeof(Real);
        copy(h.data(), h_ + g.idx(0, 0), bytes, cudaMemcpyDeviceToHost);
        copy(hMax.data(), hMax_ + g.idx(0, 0), bytes, cudaMemcpyDeviceToHost);
    }
}