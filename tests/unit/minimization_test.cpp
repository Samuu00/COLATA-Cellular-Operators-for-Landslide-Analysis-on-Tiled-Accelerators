#include <gtest/gtest.h>

#include <limits>

#include "colata/Model.hpp"

using namespace colata;

namespace {
    // Valori scelti in modo che ogni conto sia esatto in binario: si può usare EXPECT_EQ.
    constexpr ModelParams kP{Real(0.5), Real(0.5)};  // p_r, p_epsilon

    CellView cell(Real z0, Real h0) {
        CellView v{};
        v.z0 = z0;
        v.h0 = h0;
        return v;
    }

    void neighbor(CellView& v, int n, Real z, Real h = 0) {
        v.zN[n] = z;
        v.hN[n] = h;
        v.validN[n] = true;
    }

    void expectOutflows(const Outflows& out, Real north, Real west, Real east, Real south) {
        EXPECT_EQ(out.o[0], north);
        EXPECT_EQ(out.o[1], west);
        EXPECT_EQ(out.o[2], east);
        EXPECT_EQ(out.o[3], south);
    }
}

// Superficie libera piatta: tutti a quota 12, u0 = 10.5, m = 1.5.
// Giro 1: media = (1.5 + 10.5 + 4·12) / 5 = 12: escono i vicini. Giro 2: media = 12, resta il centro.
TEST(Minimization, FlatSurfaceGivesNoOutflow) {
    CellView v = cell(10, 2);
    for (int n = 0; n < kNeighbors; ++n) neighbor(v, n, 10, 2);
    expectOutflows(computeOutflows(v, kP), 0, 0, 0, 0);
}

// Solo l'est è più basso, e molto: u0 = 10.5, u_E = 5, m = 1.5.
// Giro 1: media = (1.5 + 10.5 + 5 + 3·20) / 5 = 15.4: escono i tre alti.
// Giro 2: media = 17 / 2 = 8.5: esce il centro. Giro 3: media = 6.5: f_E = 1.5 (tutto tranne l'aderenza) · p_r.
TEST(Minimization, SingleLowerNeighborGetsEverythingButAdherence) {
    CellView v = cell(10, 2);
    for (int n = 0; n < kNeighbors; ++n) neighbor(v, n, 20);
    neighbor(v, 2, 5);
    expectOutflows(computeOutflows(v, kP), 0, 0, 0.75, 0);
    expectOutflows(computeOutflows(v, {Real(1), Real(0.5)}), 0, 0, 1.5, 0);
}

// Ovest ed est a 5: giro finale media = (1.5 + 10) / 2 = 5.75, f = 0.75 ciascuno, · p_r = 0.375.
TEST(Minimization, TwoEqualNeighborsGetTheSame) {
    CellView v = cell(10, 2);
    for (int n = 0; n < kNeighbors; ++n) neighbor(v, n, 20);
    neighbor(v, 1, 5);
    neighbor(v, 2, 5);
    expectOutflows(computeOutflows(v, kP), 0, 0.375, 0.375, 0);
}

// Il vicino non valido sarebbe il più basso di tutti, ma non riceve niente e non entra nella media.
TEST(Minimization, InvalidNeighborIsIgnored) {
    CellView v = cell(10, 2);
    neighbor(v, 2, 5);
    v.zN[3] = -9999;
    v.hN[3] = 0;
    expectOutflows(computeOutflows(v, kP), 0, 0, 0.75, 0);

    expectOutflows(computeOutflows(cell(10, 2), kP), 0, 0, 0, 0);  // nessun vicino valido
}

TEST(Minimization, AdherenceKeepsThinLayers) {
    CellView v = cell(10, 0.5);  // h = p_epsilon: il confronto è ≤
    for (int n = 0; n < kNeighbors; ++n) neighbor(v, n, 0);
    expectOutflows(computeOutflows(v, kP), 0, 0, 0, 0);
    v.h0 = 0;
    expectOutflows(computeOutflows(v, kP), 0, 0, 0, 0);
}

// Conca: tutti i vicini sono sopra la superficie libera del centro.
TEST(Minimization, PitGivesNoOutflow) {
    CellView v = cell(10, 2);
    for (int n = 0; n < kNeighbors; ++n) neighbor(v, n, Real(13 + n));
    expectOutflows(computeOutflows(v, kP), 0, 0, 0, 0);
}

// L'esempio svolto nel README.
TEST(Minimization, ReadmeExample) {
    CellView v = cell(10, 2);
    neighbor(v, 0, 11);
    neighbor(v, 1, 9);
    neighbor(v, 2, 8, 0.5);
    expectOutflows(computeOutflows(v, kP), 0, 0.25, 0.5, 0);
}

// Quote grandi, m piccolo: l'arrotondamento della media non deve far uscire più di m (altrimenti h va sotto zero).
TEST(Minimization, TotalOutflowNeverExceedsAvailable) {
    for (int k = 1; k <= 2000; ++k) {
        const Real m = Real(1e-9) * k * k;
        CellView v = cell(Real(1999.7) + Real(0.001) * k, m);
        for (int n = 0; n < kNeighbors; ++n) neighbor(v, n, v.z0 - Real(0.1) * (n + 1) * (k % 7));
        const Outflows out = computeOutflows(v, {Real(1), Real(0)});
        const Real total = out.o[0] + out.o[1] + out.o[2] + out.o[3];
        ASSERT_LE(total, m * (1 + 4 * std::numeric_limits<Real>::epsilon())) << k;
    }
}

// m molto sotto la precisione di u: la media si arrotonda a u e tutte le candidate escono. Niente inf o NaN.
TEST(Minimization, AmountBelowRoundingGivesZeroNotNan) {
    CellView v = cell(2000, std::numeric_limits<Real>::min() * 4);
    for (int n = 0; n < kNeighbors; ++n) neighbor(v, n, 2000);
    expectOutflows(computeOutflows(v, {Real(1), Real(0)}), 0, 0, 0, 0);
}
