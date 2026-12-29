#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "Grid.hpp"
#include "Halo.hpp"
#include "Metrics.hpp"
#include "Model.hpp"
#include "Neighborhood.hpp"
#include "Params.hpp"

namespace colata {
    class CpuBackend {
        private:
            Real nodata_;
            std::vector<Real> z_, h_, hNext_, hMax_;
            std::array<std::vector<Real>, kNeighbors> o_;
            std::vector<double> rowOut_;  // Σ dei deflussi per riga, scritta da σ1: la riduzione non rilegge i deflussi
            std::vector<unsigned char> rowFlows_;  // 0 = i deflussi della riga in o_ sono tutti zero
            // Appoggio di reduce(): due reduce() concorrenti sullo stesso backend non sono ammesse.
            mutable std::vector<RowTotals> rows_;

            // Controllo attivo anche in Release: una misura sbagliata qui è una scrittura fuori dai limiti.
            static void checkSizes(const Grid& g, std::size_t a, std::size_t b) {
                if (a != static_cast<std::size_t>(g.localRows) * g.cols || b != a)
                    throw std::invalid_argument("CpuBackend: i campi non hanno localRows · cols elementi");
            }

        public:
            explicit CpuBackend(const Grid& g)
            :   nodata_(g.nodata),
                z_(g.storageSize(), g.nodata),
                h_(g.storageSize(), Real(0)),
                hNext_(g.storageSize(), Real(0)),
                hMax_(g.storageSize(), Real(0)),
                rowOut_(static_cast<std::size_t>(g.localRows), 0.0),
                rowFlows_(static_cast<std::size_t>(g.localRows), 0),
                rows_(static_cast<std::size_t>(g.localRows))
            {
                for (auto& dir : o_) {
                    dir.resize(g.storageSize(), Real(0));
                }
            }

            void upload(const Grid& g, std::span<const Real> z, std::span<const Real> h) {
                checkSizes(g, z.size(), h.size());
                std::fill(rowOut_.begin(), rowOut_.end(), 0.0);
                for (int r = 0; r < g.localRows; ++r) {
                    const auto src = static_cast<std::size_t>(r) * g.cols;
                    std::copy_n(z.begin() + src, g.cols, z_.begin() + g.idx(r, 0));
                    std::copy_n(h.begin() + src, g.cols, h_.begin() + g.idx(r, 0));
                    std::copy_n(h.begin() + src, g.cols, hMax_.begin() + g.idx(r, 0));
                }
            }

            void computeOutflows(const Grid& g, const ModelParams& p, int rowBegin, int rowEnd) {
                #pragma omp parallel for schedule(static)
                for (int r = rowBegin; r < rowEnd; ++r) {
                    double rowOut = 0;
                    // Una riga già a zero non si riscrive: quasi tutte sono vuote, e il costo era la memoria.
                    if (rowFlows_[r])
                        for (auto& dir : o_) std::fill_n(dir.begin() + g.idx(r, 0), g.cols, Real(0));
                    rowFlows_[r] = 0;
                    for (int c = 0; c < g.cols; ++c) {
                        const int i = g.idx(r, c);
                        // Quasi tutte le celle sono vuote: si evita di leggere i vicini (σ1 darebbe zero).
                        if (!(h_[i] > p.p_epsilon) || z_[i] == nodata_) continue;

                        rowFlows_[r] = 1;
                        CellView v{};
                        v.z0 = z_[i];
                        v.h0 = h_[i];
                        for (int n = 0; n < kNeighbors; ++n) {
                            const int cc = c + dCol(n);

                            // Le righe fuori dal dominio sono halo con z = nodata: basta controllare le colonne.
                            bool ok = cc >= 0 && cc < g.cols;
                            const int j = ok ? g.idx(r + dRow(n), cc) : i;
                            ok = ok && z_[j] != nodata_;
                            v.zN[n] = ok ? z_[j] : Real(0);
                            v.hN[n] = ok ? h_[j] : Real(0);
                            v.validN[n] = ok;
                        }

                        const Outflows out = colata::computeOutflows(v, p);
                        for (int n = 0; n < kNeighbors; ++n) {
                            rowOut += out.o[n];
                            o_[n][i] = out.o[n];
                        }
                    }
                    rowOut_[r] = rowOut;
                }
            }

            void updateThickness(const Grid& g, int rowBegin, int rowEnd) {
                #pragma omp parallel for schedule(static)
                for (int r = rowBegin; r < rowEnd; ++r) {
                    const int first = g.idx(r, 0), last = g.cols - 1;
                    const Real* h = h_.data() + first;
                    Real* hNext = hNext_.data() + first;
                    Real* hMax = hMax_.data() + first;

                    // Nessun deflusso qui né nelle righe vicine: h non cambia, e hMax >= h vale già. Delle righe di
                    // halo non si sa, quindi la prima e l'ultima si calcolano sempre. "+ 0" come nel calcolo intero
                    // (-0 diventa 0): i bit non devono dipendere da dove cade il confine tra i rank.
                    if (r > 0 && r < g.localRows - 1 && !rowFlows_[r - 1] && !rowFlows_[r] && !rowFlows_[r + 1]) {
                        for (int c = 0; c <= last; ++c) hNext[c] = h[c] + Real(0);
                        continue;
                    }

                    const Real *own[kNeighbors], *from[kNeighbors];  // from[n][c + dCol(n)]: dal vicino n verso di me
                    for (int n = 0; n < kNeighbors; ++n) {
                        own[n] = o_[n].data() + first;
                        from[n] = o_[opposite(n)].data() + g.idx(r + dRow(n), 0);
                    }
                    auto cell = [&](int c, bool west, bool east) {
                        const Real outgoing[kNeighbors] = {own[0][c], own[1][c], own[2][c], own[3][c]};
                        const Real incoming[kNeighbors] = {from[0][c], west ? from[1][c - 1] : Real(0),
                                                           east ? from[2][c + 1] : Real(0), from[3][c]};
                        const Real v = colata::updateThickness(h[c], outgoing, incoming);
                        hNext[c] = v;
                        hMax[c] = std::max(hMax[c], v);
                    };
                    // Le colonne di bordo a parte: quelle interne non hanno salti e si vettorizzano.
                    cell(0, false, last > 0);
                    #pragma omp simd
                    for (int c = 1; c < last; ++c) cell(c, true, true);
                    if (last > 0) cell(last, true, false);
                }
            }

            void swapThickness() { std::swap(h_, hNext_); }

            // Somme per riga in parallelo (ogni riga la somma un solo thread, sempre nello stesso ordine).
            void rowTotals(const Grid& g, const ModelParams& p, std::span<RowTotals> out) const {
                if (out.size() != static_cast<std::size_t>(g.localRows))
                    throw std::invalid_argument("CpuBackend::rowTotals: out non ha localRows elementi");
                #pragma omp parallel for schedule(static)
                for (int r = 0; r < g.localRows; ++r) {
                    double rowMass = 0;
                    long rowActive = 0;
                    for (int c = 0; c < g.cols; ++c) {
                        const int i = g.idx(r, c);
                        if (h_[i] == 0 || z_[i] == nodata_) continue;
                        rowMass += h_[i];
                        if (h_[i] > p.p_epsilon) ++rowActive;
                    }
                    out[r] = {rowMass, rowOut_[r], rowActive};
                }
            }

            StepTotals reduce(const Grid& g, const ModelParams& p) const {
                rowTotals(g, p, rows_);
                return sumRows(rows_);
            }

            HaloRows haloRows(const Grid& g, HaloField f) {
                auto row = [&](std::vector<Real>& v, int localRow) { return v.data() + g.idx(localRow, 0); };
                const int last = g.localRows - 1;
                switch (f) {
                    case HaloField::Elevation:
                        return {row(z_, 0), row(z_, last), row(z_, -1), row(z_, g.localRows)};
                    case HaloField::Thickness:
                        return {row(h_, 0), row(h_, last), row(h_, -1), row(h_, g.localRows)};
                    case HaloField::OutflowsSouthNorth:
                        // σ2 della mia riga 0 legge o[sud] della riga -1; quella dell'ultima legge o[nord] della riga localRows.
                        return {row(o_[0], 0), row(o_[opposite(0)], last), row(o_[opposite(0)], -1), row(o_[0], g.localRows)};
                }
                throw std::invalid_argument("CpuBackend::haloRows: campo sconosciuto");
            }

            void commitHalo(const Grid&, HaloField) {}  // haloRows punta già dentro i campi

            void download(const Grid& g, std::span<Real> h, std::span<Real> hMax) const {
                checkSizes(g, h.size(), hMax.size());
                for (int r = 0; r < g.localRows; ++r) {
                    const auto dst = static_cast<std::size_t>(r) * g.cols;
                    std::copy_n(h_.begin() + g.idx(r, 0), g.cols, h.begin() + dst);
                    std::copy_n(hMax_.begin() + g.idx(r, 0), g.cols, hMax.begin() + dst);
                }
            }
    };
}
