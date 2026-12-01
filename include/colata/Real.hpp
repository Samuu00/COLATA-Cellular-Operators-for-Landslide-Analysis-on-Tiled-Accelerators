#pragma once

// COLATA_HD: funzioni di cella usate sia dalla CPU sia dalla GPU (D3).
#if defined(__CUDACC__)
#define COLATA_HD __host__ __device__ inline
#else
#define COLATA_HD inline
#endif

#ifndef COLATA_REAL_TYPE
#error "COLATA_REAL_TYPE must be defined by CMake; set COLATA_REAL to double or float"
#endif

namespace colata {
using Real = COLATA_REAL_TYPE;  // D6: double di default
}
