#pragma once

#include <concepts>

#include "Grid.hpp"
#include "Metrics.hpp"
#include "Params.hpp"

namespace colata{
    template <class B>
    concept ModelBackend = requires(B b, const B cb, const Grid& g, const ModelParams& p, int r0, int r1){
        { b.computeOutflows(g, p, r0, r1) };  // σ1 sulle righe locali [r0, r1)
        { b.updateThickness(g, r0, r1) };     // σ2 sulle righe [r0, r1), aggiorna hMax
        { b.swapThickness() };                // dopo σ2 su TUTTE le righe
        { cb.reduce(g, p) } -> std::same_as<StepTotals>;
    };
}
