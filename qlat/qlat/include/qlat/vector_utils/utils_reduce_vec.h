// utils_reduce_vec.h
// Gen Wang
// Apr. 2021

#ifndef UTILS_REDUCE_VEC_H
#define UTILS_REDUCE_VEC_H
#pragma once

/////Reference
/// https://developer.download.nvidia.com/assets/cuda/files/reduction.pdf

#include <qlat-utils/cache.h>
#include <qlat/qcd.h>

#include "utils_macro_defines.h"
#include "utils_vector_ptr.h"

////add support for addition
#ifdef QLAT_USE_ACC
template <unsigned int blockSize, typename Ty, bool clear>
__global__ void reduce6(const Ty* g_idata, Ty* g_odata, unsigned long n,
                        unsigned int divide)
{
  ////extern __shared__ Ty sdata[];
  __shared__ Ty sdata[blockSize];
  unsigned int tid = threadIdx.x;
  unsigned int iv = blockIdx.y;
  sdata[tid] = 0;
  // unsigned long i  = iv*n + (blockIdx.x*(blockSize) + tid)*divide;
  // unsigned long i_end = i + divide;if(i_end > (iv+1)*n){i_end = (iv+1)*n;}
  // while (i < i_end) { sdata[tid] += g_idata[i]; i += 1; }
  unsigned long i = iv * n + blockIdx.x * blockSize + tid;
  unsigned long i_end = (iv + 1) * n;
  unsigned long off_divide = gridDim.x * blockSize;
  while (i < i_end) {
    sdata[tid] += g_idata[i];
    i += off_divide;
  }
  __syncthreads();
  //
  if (blockSize >= 1024) {
    if (tid < 512) {
      sdata[tid] += sdata[tid + 512];
    }
    __syncthreads();
  }
  if (blockSize >= 512) {
    if (tid < 256) {
      sdata[tid] += sdata[tid + 256];
    }
    __syncthreads();
  }
  if (blockSize >= 256) {
    if (tid < 128) {
      sdata[tid] += sdata[tid + 128];
    }
    __syncthreads();
  }
  if (blockSize >= 128) {
    if (tid < 64) {
      sdata[tid] += sdata[tid + 64];
    }
    __syncthreads();
  }
  //
  unsigned int start = 32;
  if (blockSize <= 32) {
    start = blockSize / 2;
  }
  for (unsigned int s = start; s > 0; s >>= 1) {
    if (tid < s) {
      sdata[tid] += sdata[tid + s];
    }
    __syncthreads();
  }
  if (clear == true)
    if (tid == 0) g_odata[iv * gridDim.x + blockIdx.x] = sdata[0];
  if (clear != true)
    if (tid == 0) g_odata[iv * gridDim.x + blockIdx.x] += sdata[0];
}

#endif

namespace qlat
{

/////if not power of 2, return the first larger number with power of 2
inline unsigned long nextPowerOf2(unsigned long n)
{
  unsigned long count = 0;
  // First n in the below condition
  // is for the case where n is 0
  if (n && !(n & (n - 1))) return n;
  while (n != 0) {
    n >>= 1;
    count += 1;
  }
  return 1 << count;
}

#ifdef QLAT_USE_ACC
template <typename Ty, bool clear, bool wait = true>
inline void reduce_T_global6(const Ty* src, Ty* res, const Long n, const Int nv,
                             Long nt, Long blockS)
{
  /// const Long blockS = (n + nt - 1)/(nt);
  dim3 dimGrid(blockS, nv, 1);
  dim3 dimBlock(nt, 1, 1);
  //
  Long threads = nt;
  ////Long smemSize = nt*sizeof(Ty);
  unsigned int divide = (n + nt * blockS - 1) / (nt * blockS);
  /////reduce6 <<<cu_blocks,cu_threads, nt*sizeof(Ty) >>>(src,res,n);
  //
  switch (threads) {
    case 1024:
      reduce6<1024, Ty, clear><<<dimGrid, dimBlock>>>(src, res, n, divide);
      break;
    case 512:
      reduce6<512, Ty, clear><<<dimGrid, dimBlock>>>(src, res, n, divide);
      break;
    case 256:
      reduce6<256, Ty, clear><<<dimGrid, dimBlock>>>(src, res, n, divide);
      break;
    case 128:
      reduce6<128, Ty, clear><<<dimGrid, dimBlock>>>(src, res, n, divide);
      break;
    case 64:
      reduce6<64, Ty, clear><<<dimGrid, dimBlock>>>(src, res, n, divide);
      break;
    case 32:
      reduce6<32, Ty, clear><<<dimGrid, dimBlock>>>(src, res, n, divide);
      break;
    case 16:
      reduce6<16, Ty, clear><<<dimGrid, dimBlock>>>(src, res, n, divide);
      break;
    case 8:
      reduce6<8, Ty, clear><<<dimGrid, dimBlock>>>(src, res, n, divide);
      break;
    case 4:
      reduce6<4, Ty, clear><<<dimGrid, dimBlock>>>(src, res, n, divide);
      break;
    case 2:
      reduce6<2, Ty, clear><<<dimGrid, dimBlock>>>(src, res, n, divide);
      break;
    case 1:
      reduce6<1, Ty, clear><<<dimGrid, dimBlock>>>(src, res, n, divide);
      break;
  }
  if constexpr (wait) {
    qacc_barrier(dummy);
  }
}
#endif

template <typename Ty>
void reduce_cpu(const Ty* src, Ty& res, const Long n)
{
  // #pragma omp parallel for reduction(+: res)
  // for(unsigned long index=0;index<n;index++){
  //   res += src[index];
  // }
  // int Nv = omp_get_num_threads();
  Int Nv = omp_get_max_threads();
  // if(n < 3*Nv)Nv=1;
  if (n < 10 * Nv) Nv = 1;
  // int Nv = 1;
  if (Nv == 1) {
    for (Long index = 0; index < n; index++) {
      res += src[index];
    }
  } else {
    ////qmessage("====Reduce omp \n");
    omp_set_num_threads(omp_get_max_threads());
    qlat::vector<Ty> buf(MemType::Cpu);
    buf.resize(Nv);
    for (Int iv = 0; iv < Nv; iv++) {
      buf[iv] = 0.0;
    }
    size_t bsize = (n + Nv - 1) / Nv;
#pragma omp parallel for
    for (Int ompi = 0; ompi < Nv; ompi++) {
      const Int temi = ompi;
      if (temi * bsize >= size_t(n)) continue;
      Ty& pres = buf[temi];
      const Ty* psrc = &src[temi * bsize];
      size_t bsize_end = bsize;
      if (temi * bsize + bsize > (LInt)n) {
        bsize_end = n - temi * bsize;
      }
      for (size_t isp = 0; isp < bsize_end; isp++) {
        pres += psrc[isp];
      }
    }
    //
    // #pragma omp parallel for
    // for(unsigned long index=0;index<n;index++){
    //   buf[omp_get_thread_num()] += src[index];
    // }
    for (Int iv = 0; iv < Nv; iv++) {
      res += buf[iv];
    }
  }
}

template <typename Ty, bool clear>
inline void reduce_gpu2d_6(const Ty* src, Ty* res, Long n, Int nv = 1,
                           Int thread_pow2 = 8, Int divide = 128, Int fac = 16)
{
  (void)thread_pow2;
  (void)divide;
  (void)fac;
  if (n <= 0) {
    return;
  }
#ifdef QLAT_USE_ACC
  // Long nthreads = qlat::qacc_num_threads();
  Long nthreads = 32;
  nthreads = nextPowerOf2(nthreads);
  //
  ////Long nfac = 1<<thread_pow2;
  Long nfac = thread_pow2;
  Long cutN = nthreads * fac;
  Long nt = nthreads * nfac;
  if (nt > 1024) {
    nt = 1024;
    nfac = nt / nthreads;
  }
  //
  Long ntL = nt * divide;
  Long Ny0 = (n + ntL - 1) / (ntL);
  Long Ny1 = (Ny0 + ntL - 1) / (ntL);
  Ty* psrc;
  Ty* pres;
  Ty* tem;
  qlat::vector<Ty> buf0(MemType::Acc), buf1(MemType::Acc);
  buf0.resize(nv * Ny0);
  buf1.resize(nv * Ny1);
  pres = get_vector_data_ptr(buf0);
  //
  if (n <= cutN) {
    // for(Int i=0;i<nv;i++)reduce_cpu(&src[i*n],res[i],n);return;
    // reduce_T_global6(&src[0],&pres[0], n, nv, nt, 1);
    // #pragma omp parallel for
    // for(Int i=0;i<nv;i++)res[i] += pres[i];
    reduce_T_global6<Ty, clear>(&src[0], &res[0], n, nv, nt, 1);
    return;
  }
  //
  /////for(Int iv=0;iv<nv;iv++)reduce_cpu(&src[iv*n],res[iv],n);return;
  //
  reduce_T_global6<Ty, true>(src, pres, n, nv, nt, Ny0);
  ////Nres0 = Ny;
  psrc = get_vector_data_ptr(buf0);
  pres = get_vector_data_ptr(buf1);
  //
  // for(Int i=0;i<nv;i++)reduce_cpu(&psrc[i*Ny0],res[i],Ny0);return;
  //
  for (Int si = 0; si < 1000; si++) {
    if (Ny0 <= cutN) {
      // #pragma omp parallel for
      // for(Int i=0;i<nv;i++)reduce_cpu(&psrc[i*Ny0],res[i],Ny0);
      reduce_T_global6<Ty, clear>(psrc, &res[0], Ny0, nv, nt, 1);
      return;
      // #pragma omp parallel for
      // for(Int i=0;i<nv;i++)res[i] += pres[i];return;
    }
    Ny1 = (Ny0 + ntL - 1) / (ntL);
    reduce_T_global6<Ty, true>(psrc, pres, Ny0, nv, nt, Ny1);
    /////Switch psrc, pres
    tem = pres;
    pres = psrc;
    psrc = tem;
    Ny0 = Ny1;
  }
  reduce_T_global6<Ty, clear>(psrc, &res[0], Ny0, nv, nt, 1);
  // #pragma omp parallel for
  // for(Int i=0;i<nv;i++)res[i] += pres[i];
  return;
/////for(Int i=0;i<nv;i++)reduce_cpu(&psrc[i*Ny0],res[i],Ny0);return;
#endif
//
#ifndef QLAT_USE_ACC
  for (Int i = 0; i < nv; i++) reduce_cpu(&src[i * n], res[i], n);
  return;
#endif
}

template <typename Ty>
inline unsigned long reduce_T(const Ty* src, Ty* res, const unsigned long n,
                              const Int nv, const unsigned long Lx)
{
  unsigned long Ny = n / Lx;
  unsigned long Nx = ((n + Ny - 1) / Ny);
  qacc_for(index, (Long)Ny, {
    for (Int iv = 0; iv < nv; iv++) {
      res[iv * Ny + index] = 0;
      unsigned long tid = iv * n + index * Nx;
      unsigned long end = tid + Nx;
      if (end > (iv + 1) * n) {
        end = (iv + 1) * n;
      }
      for (unsigned long i = tid; i < end; i++) {
        res[iv * Ny + index] += src[i];
      }
    }
  });
  //
  return Ny;
}

template <typename Ty, bool overwrite = false>
void reduce_cpu(const Ty* src, Ty* res, Long n, Int nv)
{
  if (!overwrite && n == 0) return;
  for (Long i = 0; i < nv; i++) {
    if constexpr (overwrite) {
      Ty sum{};
      if (n > 0) reduce_cpu(&src[i * n], sum, n);
      res[i] = sum;
    } else {
      reduce_cpu(&src[i * n], res[i], n);
    }
  }
}

template <typename Ty>
inline void reduce_gpu(const Ty* src, Ty* res, const Long n, const Int nv = 1,
                       const Int Ld = 128, const Int Ld0 = 8,
                       const Int fac = 16)
{
  (void)Ld;
  (void)Ld0;
  (void)fac;
#ifdef QLAT_USE_ACC
  // const Int cutN = qlat::qacc_num_threads()*fac;
  const Int cutN = 32 * fac;
  unsigned long Ny = n / Ld;
  if (n <= cutN) {
    for (Int i = 0; i < nv; i++) {
      reduce_cpu(&src[i * n], res[i], n);
    }
    return;
  }
  //
  Ty* psrc;
  Ty* pres;
  Ty* tem;
  Long Nres;
  //
  qlat::vector<Ty> buf0, buf1;
  buf0.resize(nv * Ny);
  pres = get_vector_data_ptr(buf0);
  Nres = reduce_T(src, pres, n, nv, Ld);
  psrc = get_vector_data_ptr(buf0);
  buf1.resize(nv * Nres);
  pres = get_vector_data_ptr(buf1);
  //
  for (Int si = 0; si < 1000; si++) {
    if (Nres <= cutN) {
      for (Int i = 0; i < nv; i++) {
        reduce_cpu(&psrc[i * Nres], res[i], Nres);
      }
      return;
    }
    Nres = reduce_T(psrc, pres, Nres, nv, Ld0);
    /////Switch psrc, pres
    tem = pres;
    pres = psrc;
    psrc = tem;
  }
  for (Int i = 0; i < nv; i++) reduce_cpu(&psrc[i * Nres], res[i], Nres);
  return;
#endif
//
#ifndef QLAT_USE_ACC
  for (Int i = 0; i < nv; i++) reduce_cpu(&src[i * n], res[i], n);
  return;
#endif
}

#ifdef QLAT_USE_ACC
inline auto& get_reduce_vec_cache()
{
  // qlat-utils' memory bank is a function-local static. Pin it before the
  // cached vectors are constructed so it is destroyed after them and they can
  // return their buffers to a live bank when this cache is destroyed. The
  // public allocation API is used because the bank internals are not installed.
  static const bool memory_bank_is_live = []() {
    void* p = alloc_mem(1, MemType::Cpu);
    free_mem(p, 1, MemType::Cpu);
    return true;
  }();
  (void)memory_bank_is_live;
  static Cache<int, std::pair<int, vector<unsigned char>>> cache(
      "vector_reduce", 0);
  return cache;
}

template <typename Ty>
Ty* reduce_vec_scratch(Long elements, MemType memory, vector<Ty>& temporary)
{
  const Long bytes = elements * sizeof(Ty);
  // Upstream rounded `bytes` up to the qlat-utils memory chunk size before
  // comparing with the 512 KiB cache cutoff. At the default chunk sizes
  // (Acc: 1 byte, Cpu/Uvm: 512 bytes) this is equivalent to using `bytes`.
  if (bytes <= 512 * 1024) {
    int device;
    qacc_ErrCheck(qacc_GetDevice(&device));
    auto& slot = get_reduce_vec_cache()[memory == MemType::Acc ? 0 : 1];
    auto& buffer = slot.second;
    if (buffer.size() == 0 || slot.first == device) {
      if (buffer.size() < bytes) {
        buffer.clear();
        buffer.resize(bytes, memory);
        slot.first = device;
      }
      return reinterpret_cast<Ty*>(get_vector_data_ptr(buffer));
    }
  }
  temporary.resize(elements, memory);
  return get_vector_data_ptr(temporary);
}

inline const auto& reduce_vec_launch_settings()
{
  static const auto settings = std::make_pair(
      std::clamp<Long>(get_env_long_default("q_acc_num_threads", 32), 32, 1024),
      std::clamp<Long>(
          get_env_long_default("q_reduce_vec_first_pass_threads", 8192), 32,
          0xffff'ffffL));
  return settings;
}
#endif

template <typename Ty, bool overwrite = false>
void reduce_vecs(const Ty* src, Ty* res, const Long n, const Int nv,
                 Int GPU = 1)
{
  TIMERA("reduce_vec");
  if (n <= 0) {
    return;
  }
  if (GPU == 0) {
    reduce_cpu<Ty, overwrite>(src, res, n, nv);
  }
  if (GPU != 0) {
#ifndef QLAT_USE_ACC
    reduce_cpu<Ty, overwrite>(src, res, n, nv);
    return;
#else
    if (nv == 0 || (!overwrite && n == 0)) return;
    const bool finish_on_cpu = check_mem_type(res) == MemType::Cpu;
    if (finish_on_cpu && n == 0) {
      reduce_cpu<Ty, overwrite>(src, res, n, nv);
      return;
    }
    if (!finish_on_cpu && n <= 8192) {
      reduce_T_global6<Ty, overwrite, false>(src, res, n, nv, 256, 1);
      qacc_ErrCheck(qacc_StreamSynchronize(nullptr));
      return;
    }
    //
    const auto [preferred, budget] = reduce_vec_launch_settings();
    Long threads = 32;
    while (2 * threads <= std::min(preferred, budget)) threads *= 2;
    const auto ceil_div = [](Long length, Long divisor) {
      return 1 + (length - 1) / divisor;
    };
    Long blocks = std::min(budget / threads, ceil_div(n, threads));
    Long middle = 0;
    if (ceil_div(n, 256) > budget) {
      const Long wide = std::min<Long>(4096, ceil_div(n, 128 * threads));
      if (wide > blocks) {
        middle = std::min(blocks, ceil_div(wide, threads));
        blocks = wide;
      }
    }
    if (!finish_on_cpu && blocks == 1) {
      reduce_T_global6<Ty, overwrite, false>(src, res, n, nv, 256, 1);
      qacc_ErrCheck(qacc_StreamSynchronize(nullptr));
      return;
    }
    //
    vector<Ty> temporary_device(MemType::Acc), temporary_uvm(MemType::Uvm);
    Ty* scratch =
        finish_on_cpu && middle == 0
            ? reduce_vec_scratch(blocks * nv, MemType::Uvm, temporary_uvm)
            : reduce_vec_scratch((blocks + (finish_on_cpu ? 0 : middle)) * nv,
                                 MemType::Acc, temporary_device);
    //
    reduce_T_global6<Ty, true, false>(src, scratch, n, nv, threads, blocks);
    if (middle > 0) {
      Ty* next = finish_on_cpu ? reduce_vec_scratch(middle * nv, MemType::Uvm,
                                                    temporary_uvm)
                               : scratch + blocks * nv;
      reduce_T_global6<Ty, true, false>(scratch, next, blocks, nv, threads,
                                        middle);
      scratch = next;
      blocks = middle;
    }
    if (!finish_on_cpu)
      reduce_T_global6<Ty, overwrite, false>(scratch, res, blocks, nv, 256, 1);
    qacc_ErrCheck(qacc_StreamSynchronize(nullptr));
    if (finish_on_cpu) {
      for (Int row = 0; row < nv; ++row) {
        Ty sum{};
        for (Long i = 0; i < blocks; ++i) sum += scratch[row * blocks + i];
        if constexpr (overwrite)
          res[row] = sum;
        else
          res[row] += sum;
      }
    }
#endif
  }
}

template <typename Ty>
Ty reduce_vecs(const vector<Ty>& src)
{
  if (src.size() == 0) {
    return Ty();
  }
  Int GPU = 1;
  if (src.get_mem_type() == MemType::Cpu) {
    GPU = 0;
  }
  vector<Ty> res;
  res.resize(1);  // unified memeory
  // res.set_mem_type(src.mem_type);
  reduce_vecs(get_vector_data_ptr(src), get_vector_data_ptr(res), src.size(), 1,
              GPU);
  return res[0];
}

}  // namespace qlat

#endif
