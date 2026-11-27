#pragma once

#if defined(__CUDACC__)
#define COLATA_HD __host__ __device__ inline
#else
#define COLATA_HD inline 
#endif