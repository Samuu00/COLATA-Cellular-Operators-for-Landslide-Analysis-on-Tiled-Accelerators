#pragma once

#include <cstddef>
#include <span>
#include <vector>

#include "Backend.hpp"
#include "Grid.hpp"
#include "Halo.hpp"
#include "Metrics.hpp"
#include "Neighborhood.hpp"
#include "Params.hpp"

namespace colata {
    struct Fields;

    // Stessa interfaccia di CpuBackend, con i campi sulla GPU corrente
    // Gli errori CUDA diventano std::runtime_error
    class CudaBackend {
        public:
            explicit CudaBackend(const Grid& g);
            ~CudaBackend();
            CudaBackend(const CudaBackend&) = delete;
            CudaBackend& operator=(const CudaBackend&) = delete;

            void upload(const Grid& g, std::span<const Real> z, std::span<const Real> h);
            void computeOutflows(const Grid& g, const ModelParams& p, int rowBegin, int rowEnd);
            void updateThickness(const Grid& g, int rowBegin, int rowEnd);
            void swapThickness();
            void rowTotals(const Grid& g, const ModelParams& p, std::span<RowTotals> out) const;
            StepTotals reduce(const Grid& g, const ModelParams& p) const;
            HaloRows haloRows(const Grid& g, HaloField f);
            void commitHalo(const Grid& g, HaloField f);
            void download(const Grid& g, std::span<Real> h, std::span<Real> hMax) const;

        private:
            Fields fields() const;
            HaloRows deviceHalo(const Grid& g, HaloField f) const;
            HaloRows hostHalo() const;
            void release() noexcept;

            std::size_t storage_, inner_;  // elementi con e senza halo
            int cols_, localRows_;
            Real *z_ = nullptr, *h_ = nullptr, *hNext_ = nullptr, *hMax_ = nullptr;
            Real* o_[kNeighbors] = {};
            RowTotals* deviceRows_ = nullptr;
            Real* staging_ = nullptr;  // memoria host pinned, 4 righe
            mutable std::vector<RowTotals> rows_;
    };

    static_assert(ModelBackend<CudaBackend>);
}