#pragma once 

#include <cuda_runtime.h>


#include <stdexcept>
#include <string>

namespace colata{
    inline void cudaCheck(cudaError_t error, const char* file, int line, const char* what){
        if(error != cudaSuccess) throw std::runtime_error(std::string(file) + ":" + std::to_string(line) + ": " + what + ": " + cudaGetErrorString(error));
    }
}


// Ogni chiamata
#define COLATA_CUDA_CHECK(call) ::colata::cudaCheck((call), __FILE__, __LINE__, #call)