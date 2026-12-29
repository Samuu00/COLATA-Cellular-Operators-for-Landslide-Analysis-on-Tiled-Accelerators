#pragma once

#include <concepts>
#include <span>

#include "Grid.hpp"
#include "Metrics.hpp"
#include "Params.hpp"
#include "Halo.hpp"

namespace colata{
    template <class B>
    concept ModelBackend = requires(B b, const B cb, const Grid& g, HaloField f, std::span<RowTotals> rows, const ModelParams& p, int r0, int r1,
                                    std::span<const Real> in, std::span<Real> out){
        { b.upload(g, in, in) };              // z, h (localRows · cols, senza halo); hMax = h
        { cb.download(g, out, out) };         // h, hMax
        { b.computeOutflows(g, p, r0, r1) };  // σ1 sulle righe locali [r0, r1)
        { b.updateThickness(g, r0, r1) };     // σ2 sulle righe [r0, r1), aggiorna hMax
        { b.swapThickness() };                // dopo σ2 su TUTTE le righe
        { cb.reduce(g, p) } -> std::same_as<StepTotals>;
        { cb.rowTotals(g, p, rows) };         // somme per riga locale, per la riduzione tra i rank
        { b.haloRows(g, f) } -> std::same_as<HaloRows>;  // righe da mandare e ricevere
        { b.commitHalo(g, f) };               // dopo lo scambio: le righe ricevute entrano nel backend
    };
}
