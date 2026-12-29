// Finto runtime CUDA per provare src/CudaBackend.cu dove non c'è una GPU (PC di sviluppo, CI): i kernel girano in
// un ciclo sull'host. Non sostituisce la prova su GPU vera: niente concorrenza, FMA, limiti di memoria o driver.
//   - un kernel lanciato parte solo alla prima sincronizzazione: chi legge i risultati senza aspettare prende i vecchi;
//   - la memoria "device" nasce sporca, e con ASan un accesso fuori da un buffer è un errore.
// kernel.sed traduce la sintassi "kernel<<<griglia, blocco>>>(argomenti)" in hostcuda::launch.
#pragma once

#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <utility>
#include <vector>

#define __global__ static

struct dim3 {
    unsigned x, y, z;
    dim3(unsigned x = 1, unsigned y = 1, unsigned z = 1) : x(x), y(y), z(z) {}
};
inline dim3 blockIdx, blockDim, threadIdx;

enum cudaError_t { cudaSuccess, cudaErrorMemoryAllocation };
enum cudaMemcpyKind { cudaMemcpyHostToDevice, cudaMemcpyDeviceToHost };

namespace hostcuda {
    inline std::vector<std::function<void()>> pending;

    inline void drain() {
        for (auto& kernel : std::exchange(pending, {})) kernel();
    }

    template <class... Params, class... Args>
    void launch(dim3 grid, dim3 block, void (*kernel)(Params...), Args... args) {
        pending.push_back([=] {
            blockDim = block;
            for (blockIdx.y = 0; blockIdx.y < grid.y; ++blockIdx.y)
                for (blockIdx.x = 0; blockIdx.x < grid.x; ++blockIdx.x)
                    for (threadIdx.y = 0; threadIdx.y < block.y; ++threadIdx.y)
                        for (threadIdx.x = 0; threadIdx.x < block.x; ++threadIdx.x) kernel(args...);
        });
    }
}

template <class T>
cudaError_t cudaMalloc(T** p, std::size_t bytes) {
    *p = static_cast<T*>(std::malloc(bytes));
    if (!*p) return cudaErrorMemoryAllocation;
    std::memset(static_cast<void*>(*p), 0xCD, bytes);
    return cudaSuccess;
}
template <class T>
cudaError_t cudaMallocHost(T** p, std::size_t bytes) { return cudaMalloc(p, bytes); }
inline cudaError_t cudaFree(void* p) { hostcuda::drain(); std::free(p); return cudaSuccess; }
inline cudaError_t cudaFreeHost(void* p) { return cudaFree(p); }
inline cudaError_t cudaMemset(void* p, int value, std::size_t bytes) { hostcuda::drain(); std::memset(p, value, bytes); return cudaSuccess; }
inline cudaError_t cudaMemcpy(void* dst, const void* src, std::size_t bytes, cudaMemcpyKind) { hostcuda::drain(); std::memcpy(dst, src, bytes); return cudaSuccess; }
inline cudaError_t cudaDeviceSynchronize() { hostcuda::drain(); return cudaSuccess; }
inline cudaError_t cudaGetLastError() { return cudaSuccess; }
inline cudaError_t cudaGetDeviceCount(int* n) { *n = 1; return cudaSuccess; }
inline cudaError_t cudaSetDevice(int) { return cudaSuccess; }
inline const char* cudaGetErrorString(cudaError_t e) { return e == cudaSuccess ? "no error" : "out of memory"; }
