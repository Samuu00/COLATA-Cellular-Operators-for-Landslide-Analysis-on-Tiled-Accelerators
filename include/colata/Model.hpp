#pragma once

#include "Real.hpp"
#include "Params.hpp"
#include "Neighborhood.hpp"

namespace colata{
    // Vista di una cella e dei suoi 4 vicini. Vicini fuori dominio o nodata: validN = false.
    struct CellView {
        Real z0, h0;
        Real zN[kNeighbors], hN[kNeighbors];
        bool validN[kNeighbors];
    };

    struct Outflows {
        Real o[kNeighbors];
    };

    COLATA_HD Outflows computeOutflows(const CellView& c, const ModelParams& p){
        Outflows out{{Real(0), Real(0), Real(0), Real(0)}};
        if(c.h0 <= p.p_epsilon) return out;

        Real u[kNeighbors + 1];
        bool candidate[kNeighbors + 1];
        u[0] = c.z0 + p.p_epsilon;
        candidate[0] = true;

        for(int n = 0; n < kNeighbors; ++n){
            u[n + 1] = c.zN[n] + c.hN[n];
            candidate[n + 1] = c.validN[n];
        }
        const Real m = c.h0 - p.p_epsilon;

        Real average = 0;
        bool eliminated = true;
        while(eliminated){
            Real sum = m;
            int count = 0;
            for(int i = 0; i <= kNeighbors; ++i){
                if(candidate[i]){
                    sum += u[i];
                    ++count;
                }
            }

            if(count == 0) break;  // m sotto la precisione di u: la media si è arrotondata a u, nessuna candidata resta
            average = sum / static_cast<Real>(count);
            eliminated = false;
            for(int i = 0; i <= kNeighbors; ++i){
                if(candidate[i] && u[i] >= average){
                    candidate[i] = false;
                    eliminated = true;
                }
            }
        }

        for(int n = 0; n < kNeighbors; ++n){
            if(candidate[n + 1]) out.o[n] = (average - u[n + 1]) * p.p_r;
        }

        // In aritmetica esatta Σo ≤ m. L'errore di arrotondamento della media però è proporzionale alla quota, non a m:
        // senza questo limite, con p_epsilon = 0, h può andare sotto zero.
        Real total = 0;
        for(int n = 0; n < kNeighbors; ++n) total += out.o[n];
        if(total > m)
            for(int n = 0; n < kNeighbors; ++n) out.o[n] *= m / total;

        return out;
    }

    COLATA_HD Real updateThickness(Real h0, const Real outgoing[kNeighbors], const Real incoming[kNeighbors]){
        Real out = 0, in = 0;
        for (int n = 0; n < kNeighbors; ++n) out += outgoing[n];
        for (int n = 0; n < kNeighbors; ++n) in += incoming[n];
        return h0 - out + in;
    }
}
