#pragma once

#include "Grid.hpp"
#include "Metrics.hpp"
#include "Model.hpp"
#include "Neighborhood.hpp"
#include "Params.hpp"

namespace colata{
    struct Fields{
        const Real* z;
        const Real* h;
        Real* hNext;
        Real* o[kNeighbors];
        Real* hMax;
    };

    COLATA_HD void outflowCell(const Fields& f, const Grid& g, const ModelParams& p, int r, int c){
        const int i = g.idx(r, c);
        Outflows out{{Real(0), Real(0), Real(0), Real(0)}};
        if(f.h[i] > p.p_epsilon && f.z[i] != g.nodata){
            CellView v{};
            v.z0 = f.z[i];
            v.h0 = f.h[i];
            for(int n = 0; n < kNeighbors; ++n){
                const int cc = c + dCol(n);

                bool ok = cc >= 0 && cc < g.cols;
                const int j = ok ? g.idx(r + dRow(n), cc) : i;
                ok = ok && f.z[j] != g.nodata;
                v.zN[n] = ok ? f.z[j] : Real(0);
                v.hN[n] = ok ? f.h[j] : Real(0);
                v.validN[n] = ok;
            }

            out = computeOutflows(v, p);
        }
        for(int n = 0; n < kNeighbors; ++n) f.o[n][i] = out.o[n];
    }

    COLATA_HD void thicknessCell(const Fields& f, const Grid& g, int r, int c){
        const int i = g.idx(r, c);
        Real outgoing[kNeighbors], incoming[kNeighbors];
        for(int n = 0; n < kNeighbors; ++n){
            outgoing[n] = f.o[n][i];
            const int cc = c + dCol(n);
            incoming[n] = (cc >= 0 && cc < g.cols) ? f.o[opposite(n)][g.idx(r + dRow(n), cc)] : Real(0);
        }

        const Real v = updateThickness(f.h[i], outgoing, incoming);
        f.hNext[i] = v;
        if(f.hMax[i] < v) f.hMax[i] = v;
    }

    COLATA_HD RowTotals rowSum(const Fields& f, const Grid& g, const ModelParams& p, int r){
        double mass = 0, outflow = 0;
        long active = 0;
        for (int c = 0; c < g.cols; ++c) {
            const int i = g.idx(r, c);
            for (int n = 0; n < kNeighbors; ++n) outflow += f.o[n][i];
            if (f.h[i] == 0 || f.z[i] == g.nodata) continue;
            mass += f.h[i];
            if (f.h[i] > p.p_epsilon) ++active;
        }
        return {mass, outflow, active};
    }
}