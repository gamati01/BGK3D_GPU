// ====================================================================
//  gpu_mem_cuda.cu - CUDA back-end of the explicit device-memory
//  wrapper (gpu_malloc / gpu_free / gpu_memcpy_h2d / gpu_memcpy_d2h),
//  see gpu_mem.hpp.  Compiled with nvcc for the `cuda` make target.
// ====================================================================
#define USE_CUDA
#include "gpu_mem.hpp"
