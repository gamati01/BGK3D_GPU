// ====================================================================
//  gpu_mem_hip.cpp - HIP back-end of the explicit device-memory
//  wrapper (gpu_malloc / gpu_free / gpu_memcpy_h2d / gpu_memcpy_d2h),
//  see gpu_mem.hpp.  Compiled with hipcc for the `hip` make target.
// ====================================================================
#define USE_HIP
#include "gpu_mem.hpp"
