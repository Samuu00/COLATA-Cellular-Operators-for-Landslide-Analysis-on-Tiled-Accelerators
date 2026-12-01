#include <gtest/gtest.h>

#include <cstdlib>
#include <limits>

#include "colata/Grid.hpp"
#include "colata/Model.hpp"
#include "colata/Neighborhood.hpp"

using namespace colata;

TEST(Neighborhood, OppositePointsBack) {
    for (int n = 0; n < kNeighbors; ++n) {
        EXPECT_EQ(dRow(opposite(n)), -dRow(n));
        EXPECT_EQ(dCol(opposite(n)), -dCol(n));
        EXPECT_EQ(std::abs(dRow(n)) + std::abs(dCol(n)), 1);
    }
}

TEST(Grid, IndexCoversStorageWithHalo) {
    Grid g;
    g.globalRows = g.localRows = 3;
    g.cols = 4;
    EXPECT_EQ(g.idx(-1, 0), 0);
    EXPECT_EQ(g.idx(0, 0), 4);
    EXPECT_EQ(static_cast<std::size_t>(g.idx(3, 3)) + 1, g.storageSize());
    EXPECT_TRUE(g.isInside(2, 3));
    EXPECT_FALSE(g.isInside(-1, 0));
    EXPECT_FALSE(g.isInside(3, 0));
    EXPECT_FALSE(g.isInside(0, 4));
}

TEST(UpdateThickness, SubtractsOutgoingAddsIncoming) {
    const Real out[kNeighbors] = {0.25, 0.5, 0, 0.25};
    const Real in[kNeighbors] = {1, 0, 0.5, 0};
    EXPECT_EQ(updateThickness(Real(2), out, in), Real(2.5));
}

// σ1 + σ2 su un 3×3 scritto a mano, senza backend: la massa non cambia.
TEST(UpdateThickness, ConservesMassOn3x3) {
    const Real z[9] = {5, 4, 3, 6, 5, 2, 7, 6, 1};
    const Real h[9] = {0, 0.5, 0, 1, 4, 0.25, 0, 2, 0};
    const ModelParams p{Real(0.5), Real(0.125)};
    auto inside = [](int r, int c) { return r >= 0 && r < 3 && c >= 0 && c < 3; };

    Outflows o[9];
    for (int i = 0; i < 9; ++i) {
        CellView v{};
        v.z0 = z[i];
        v.h0 = h[i];
        for (int n = 0; n < kNeighbors; ++n) {
            const int r = i / 3 + dRow(n), c = i % 3 + dCol(n);
            if (!inside(r, c)) continue;
            v.zN[n] = z[r * 3 + c];
            v.hN[n] = h[r * 3 + c];
            v.validN[n] = true;
        }
        o[i] = computeOutflows(v, p);
    }

    Real before = 0, after = 0, moved = 0;
    for (int i = 0; i < 9; ++i) {
        Real in[kNeighbors] = {};
        for (int n = 0; n < kNeighbors; ++n) {
            const int r = i / 3 + dRow(n), c = i % 3 + dCol(n);
            if (inside(r, c)) in[n] = o[r * 3 + c].o[opposite(n)];
            moved += o[i].o[n];
        }
        const Real hNew = updateThickness(h[i], o[i].o, in);
        EXPECT_GE(hNew, Real(0));
        before += h[i];
        after += hNew;
    }
    EXPECT_GT(moved, Real(0));
    EXPECT_NEAR(after, before, 16 * std::numeric_limits<Real>::epsilon() * before);
}
