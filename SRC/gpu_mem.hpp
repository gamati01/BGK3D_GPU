// ====================================================================
//  gpu_mem.hpp
//
//  Explicit device-memory management for the native GPU builds
//  (-DGPU_EXPLICIT): the Fortran side (gpu_mem_mod.F90) owns one device
//  buffer per population array, allocated with hipMalloc/cudaMalloc,
//  filled before the time loop and read back at the diagnostics
//  checkpoints with plain memcpys.  No OpenMP or OpenACC runtime is
//  involved, so the HIP/CUDA binaries depend only on the HIP/CUDA
//  runtime.
//
//  Shared by both back-ends:
//    - SRC/gpu_mem_hip.cpp   (hipcc, -DUSE_HIP)
//    - SRC/gpu_mem_cuda.cu   (nvcc,  -DUSE_CUDA)
//
//  All copies are synchronous on the null stream, which also orders
//  them after the kernels launched on the null stream by
//  col_MC_gpu.hpp / bcond_gpu.hpp, so no extra device barrier is needed
//  before a device->host copy.  Any error aborts: a failed allocation or
//  copy would otherwise produce garbage that could pass for a fast run.
// ====================================================================
#ifndef GPU_MEM_HPP
#define GPU_MEM_HPP

#include <cstdio>
#include <cstdlib>
#include <cstddef>

#if defined(USE_HIP)
#  include <hip/hip_runtime.h>
   typedef hipError_t gpuError_t;
#  define gpuSuccess                hipSuccess
#  define gpuMalloc                 hipMalloc
#  define gpuFree                   hipFree
#  define gpuMemcpy                 hipMemcpy
#  define gpuMemcpyHostToDevice     hipMemcpyHostToDevice
#  define gpuMemcpyDeviceToHost     hipMemcpyDeviceToHost
#  define gpuGetErrorString         hipGetErrorString
#  define GPU_API_NAME              "HIP"
#elif defined(USE_CUDA)
#  include <cuda_runtime.h>
   typedef cudaError_t gpuError_t;
#  define gpuSuccess                cudaSuccess
#  define gpuMalloc                 cudaMalloc
#  define gpuFree                   cudaFree
#  define gpuMemcpy                 cudaMemcpy
#  define gpuMemcpyHostToDevice     cudaMemcpyHostToDevice
#  define gpuMemcpyDeviceToHost     cudaMemcpyDeviceToHost
#  define gpuGetErrorString         cudaGetErrorString
#  define GPU_API_NAME              "CUDA"
#else
#  error "Define USE_HIP or USE_CUDA when compiling gpu_mem.hpp"
#endif

static inline void gpu_mem_check(gpuError_t e, const char* what, size_t bytes)
{
    if (e != gpuSuccess) {
        fprintf(stderr, "ERROR: %s %s (%zu bytes) failed: %s\n",
                GPU_API_NAME, what, bytes, gpuGetErrorString(e));
        fflush(stderr);
        abort();
    }
}

// device buffer of `bytes` bytes (returned to Fortran as a type(c_ptr))
extern "C" void* gpu_malloc(size_t bytes)
{
    void* p = nullptr;
    gpu_mem_check(gpuMalloc(&p, bytes), "malloc", bytes);
    return p;
}

extern "C" void gpu_free(void* p)
{
    if (p) gpu_mem_check(gpuFree(p), "free", 0);
}

extern "C" void gpu_memcpy_h2d(void* dst, const void* src, size_t bytes)
{
    gpu_mem_check(gpuMemcpy(dst, src, bytes, gpuMemcpyHostToDevice), "memcpy host->device", bytes);
}

extern "C" void gpu_memcpy_d2h(void* dst, const void* src, size_t bytes)
{
    gpu_mem_check(gpuMemcpy(dst, src, bytes, gpuMemcpyDeviceToHost), "memcpy device->host", bytes);
}

#endif // GPU_MEM_HPP
