/*
  https://github.com/ROCm/HIPIFY/blob/f4bfb3385dfd55692f0aaec865a0227410d6bb38/docs/reference/tables/CUDA_Runtime_API_functions_supported_by_HIP.md?plain=1#L1583
 https://github.com/ROCm-Developer-Tools/HIPIFY/blob/amd-staging/docs/tables/CUFFT_API_supported_by_HIP.md
*/

#ifndef QLAT_GPU_TRANSLATOR_H
#define QLAT_GPU_TRANSLATOR_H
#pragma once

// Raw CUDA/HIP runtime API wrappers.  qlat does not call qacc_MallocManaged;
// managed pointers are not a qlat MemType (check_mem_type rejects them).  The
// macro remains a pass-through for callers managing their own allocations.

#ifdef QLAT_USE_ACC

#ifdef __NVCC__

#include <cuda_profiler_api.h>

#define qacc_DeviceProp cudaDeviceProp
#define qacc_DeviceReset cudaDeviceReset
#define qacc_DeviceSetCacheConfig cudaDeviceSetCacheConfig
#define qacc_ErrorUnloading cudaErrorCudartUnloading
#define qacc_ErrorUnknown cudaErrorUnknown
#define qacc_Error cudaError
#define qacc_Event_t cudaEvent_t
#define qacc_EventCreate cudaEventCreate
#define qacc_EventDestroy cudaEventDestroy
#define qacc_EventRecord cudaEventRecord
#define qacc_EventSynchronize cudaEventSynchronize
#define qacc_EventElapsedTime cudaEventElapsedTime
#define qacc_Free cudaFree
#define qacc_FuncCachePreferL1 cudaFuncCachePreferL1
#define qacc_FuncCachePreferNone cudaFuncCachePreferNone
#define qacc_GetDevice cudaGetDevice
#define qacc_GetDeviceCount cudaGetDeviceCount
#define qacc_GetDeviceFlags cudaGetDeviceFlags
#define qacc_GetDeviceProperties cudaGetDeviceProperties
#define qacc_GetErrorString cudaGetErrorString
#define qacc_GetLastError cudaGetLastError
#define qacc_Graph_t cudaGraph_t
#define qacc_GraphExec_t cudaGraphExec_t
#define qacc_GraphInstantiate cudaGraphInstantiate
#define qacc_GraphLaunch cudaGraphLaunch
#define qacc_GraphDestroy cudaGraphDestroy
#define qacc_GraphExecDestroy cudaGraphExecDestroy
#define qacc_Malloc cudaMalloc
#define qacc_Malloc3D cudaMalloc3D
#define qacc_MallocManaged cudaMallocManaged
#define qacc_MemAdvise cudaMemAdvise
#define qacc_MemAdviseSetReadMostly cudaMemAdviseSetReadMostly
#define qacc_MemAdviseUnsetReadMostly cudaMemAdviseUnsetReadMostly
#define qacc_MemGetInfo cudaMemGetInfo
#define qacc_MemPrefetchAsync cudaMemPrefetchAsync
#define qacc_Memcpy cudaMemcpy
#define qacc_Memcpy2D cudaMemcpy2D
#define qacc_Memcpy2DAsync cudaMemcpy2DAsync
#define qacc_MemcpyAsync cudaMemcpyAsync
#define qacc_MemcpyDeviceToDevice cudaMemcpyDeviceToDevice
#define qacc_MemcpyDeviceToHost cudaMemcpyDeviceToHost
#define qacc_MemcpyHostToDevice cudaMemcpyHostToDevice
#define qacc_MemcpyHostToHost cudaMemcpyHostToHost
#define qacc_MemcpyDefault cudaMemcpyDefault
#define qacc_MemcpyKind cudaMemcpyKind
#define qacc_MemcpyToSymbol cudaMemcpyToSymbol
#define qacc_Memset cudaMemset
#define qacc_MemsetAsync cudaMemsetAsync
#define qacc_SetDevice cudaSetDevice
#define qacc_StreamCreate cudaStreamCreate
#define qacc_StreamBeginCapture cudaStreamBeginCapture
#define qacc_StreamCaptureModeGlobal cudaStreamCaptureModeGlobal
#define qacc_Stream_t cudaStream_t
#define qacc_Success cudaSuccess
#define qacc_StreamDestroy cudaStreamDestroy
#define qacc_StreamEndCapture cudaStreamEndCapture
#define qacc_StreamSynchronize cudaStreamSynchronize
#define qacc_PointerAttributes cudaPointerAttributes
#define qacc_PointerGetAttributes cudaPointerGetAttributes
#define qacc_ProfilerStart cudaProfilerStart
#define qacc_ProfilerStop cudaProfilerStop
#define qacc_MemoryTypeHost cudaMemoryTypeHost
#define qacc_MemoryTypeDevice cudaMemoryTypeDevice
#define qacc_MemoryTypeManaged cudaMemoryTypeManaged
#define qacc_MemoryTypeArray cudaMemoryTypeUnregistered
#define qacc_MemoryTypeUnified cudaMemoryTypeUnregistered
#define qacc_MemoryTypeUnregistered cudaMemoryTypeUnregistered
#define qacc_DeviceSynchronize cudaDeviceSynchronize

#else

#include <hip/hip_runtime.h>
#include <hip/hip_runtime_api.h>

#define qacc_DeviceProp hipDeviceProp_t
#define qacc_DeviceReset hipDeviceReset
#define qacc_DeviceSetCacheConfig hipDeviceSetCacheConfig
#define qacc_ErrorUnloading hipErrorDeinitialized
#define qacc_ErrorUnknown hipErrorUnknown
#define qacc_Error hipError_t
#define qacc_Event_t hipEvent_t
#define qacc_EventCreate hipEventCreate
#define qacc_EventDestroy hipEventDestroy
#define qacc_EventRecord hipEventRecord
#define qacc_EventSynchronize hipEventSynchronize
#define qacc_EventElapsedTime hipEventElapsedTime
#define qacc_Free hipFree
#define qacc_FuncCachePreferL1 hipFuncCachePreferL1
#define qacc_FuncCachePreferNone hipFuncCachePreferNone
#define qacc_GetDevice hipGetDevice
#define qacc_GetDeviceCount hipGetDeviceCount
#define qacc_GetDeviceFlags hipGetDeviceFlags
#define qacc_GetDeviceProperties hipGetDeviceProperties
#define qacc_GetErrorString hipGetErrorString
#define qacc_GetLastError hipGetLastError
#define qacc_Graph_t hipGraph_t
#define qacc_GraphExec_t hipGraphExec_t
#define qacc_GraphInstantiate hipGraphInstantiate
#define qacc_GraphLaunch hipGraphLaunch
#define qacc_GraphDestroy hipGraphDestroy
#define qacc_GraphExecDestroy hipGraphExecDestroy
#define qacc_Malloc hipMalloc
#define qacc_Malloc3D hipMalloc3D
#define qacc_MallocManaged hipMallocManaged
#define qacc_MemAdvise hipMemAdvise
#define qacc_MemAdviseSetReadMostly hipMemAdviseSetReadMostly
#define qacc_MemAdviseUnsetReadMostly hipMemAdviseUnsetReadMostly
#define qacc_MemGetInfo hipMemGetInfo
#define qacc_MemPrefetchAsync hipMemPrefetchAsync
#define qacc_Memcpy hipMemcpy
#define qacc_Memcpy2D hipMemcpy2D
#define qacc_Memcpy2DAsync hipMemcpy2DAsync
#define qacc_MemcpyAsync hipMemcpyAsync
#define qacc_MemcpyDeviceToDevice hipMemcpyDeviceToDevice
#define qacc_MemcpyDeviceToHost hipMemcpyDeviceToHost
#define qacc_MemcpyHostToDevice hipMemcpyHostToDevice
#define qacc_MemcpyHostToHost hipMemcpyHostToHost
#define qacc_MemcpyDefault hipMemcpyDefault
#define qacc_MemcpyKind hipMemcpyKind
#define qacc_MemcpyToSymbol hipMemcpyToSymbol
#define qacc_Memset hipMemset
#define qacc_MemsetAsync hipMemsetAsync
#define qacc_SetDevice hipSetDevice
#define qacc_StreamCreate hipStreamCreate
#define qacc_StreamBeginCapture hipStreamBeginCapture
#define qacc_StreamCaptureModeGlobal hipStreamCaptureModeGlobal
#define qacc_Stream_t hipStream_t
#define qacc_Success hipSuccess
#define qacc_StreamDestroy hipStreamDestroy
#define qacc_StreamEndCapture hipStreamEndCapture
#define qacc_StreamSynchronize hipStreamSynchronize
#define qacc_PointerAttributes hipPointerAttribute_t
#define qacc_PointerGetAttributes hipPointerGetAttributes
#define qacc_ProfilerStart hipProfilerStart
#define qacc_ProfilerStop hipProfilerStop
#define qacc_MemoryTypeHost hipMemoryTypeHost
#define qacc_MemoryTypeDevice hipMemoryTypeDevice
#define qacc_MemoryTypeManaged hipMemoryTypeManaged
#define qacc_MemoryTypeArray hipMemoryTypeArray
#define qacc_MemoryTypeUnified hipMemoryTypeUnified
#define qacc_MemoryTypeUnregistered hipMemoryTypeUnregistered
#define qacc_DeviceSynchronize hipDeviceSynchronize

#endif

#else

inline void qacc_ProfilerStart() {}
inline void qacc_ProfilerStop() {}

#endif

#endif
