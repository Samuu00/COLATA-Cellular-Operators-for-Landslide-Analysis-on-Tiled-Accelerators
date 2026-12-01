#pragma once
#include "colata/Real.hpp"

namespace colata {

// Valori dalla calibrazione
struct ModelParams {
    Real p_r;        // rilassamento, in ]0, 1]
    Real p_epsilon;  // spessore che resta per aderenza [m]
};

}  // namespace colata
