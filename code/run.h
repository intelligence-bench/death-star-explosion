// run.h - kernels and memory for programs that can run on a graphics card or, slowly, on this computer's processor (a small stand-in): RUN(so many threads, kernel,
// what it needs ...); a kernel finds the number of its thread as blockIdx.x * blockDim.x + threadIdx.x, and has to see for itself that it is not too large.
#pragma once
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cuda_runtime.h>

#ifdef __CUDACC__
#define RUN(threads, kernel, ...) kernel<<<unsigned((size_t(threads) + 127) / 128), 128>>>(__VA_ARGS__)
inline void ok(cudaError_t e) {
  if (e == cudaSuccess) return;
  fprintf(stderr, "the card says: %s\n", cudaGetErrorString(e));
  exit(3);
}
template <class T> T* reserve(size_t n) {  // filled with zeros
  T* p;
  ok(cudaMalloc((void**)&p, n * sizeof(T)));
  ok(cudaMemset(p, 0, n * sizeof(T)));
  return p;
}
template <class T> void send(T* card, const T* here, size_t n) { ok(cudaMemcpy(card, here, n * sizeof(T), cudaMemcpyHostToDevice)); }
template <class T> void fetch(T* here, const T* card, size_t n) { ok(cudaMemcpy(here, card, n * sizeof(T), cudaMemcpyDeviceToHost)); }
template <class T> void copy(T* to, const T* from, size_t n) { ok(cudaMemcpy(to, from, n * sizeof(T), cudaMemcpyDeviceToDevice)); }
template <class T> void clear(T* card, size_t n) { ok(cudaMemset(card, 0, n * sizeof(T))); }
template <class T> void release(T* card) { ok(cudaFree(card)); }
inline void finish() { ok(cudaDeviceSynchronize()); }  // waits until all that has been started is done
inline double inUse(double& all) {                     // GB of the card's memory
  size_t left, has;
  return ok(cudaMemGetInfo(&left, &has)), all = has * 1e-9, (has - left) * 1e-9;
}
#else
#define RUN(threads, kernel, ...)                                                                                                          \
  parallel((size_t(threads) + 255) / 256, 1, [&](size_t block_, size_t end_) {                                                             \
    for (; block_ < end_; block_++)                                                                                                        \
      for (unsigned thread_ = 0; thread_ < 256; thread_++) {                                                                               \
        blockIdx.x = unsigned(block_), threadIdx.x = thread_;                                                                              \
        kernel(__VA_ARGS__);                                                                                                               \
      }                                                                                                                                    \
  })
template <class T> T* reserve(size_t n) { return (T*)calloc(n, sizeof(T)); }
template <class T> void send(T* card, const T* here, size_t n) { memcpy(card, here, n * sizeof(T)); }
template <class T> void fetch(T* here, const T* card, size_t n) { memcpy(here, card, n * sizeof(T)); }
template <class T> void copy(T* to, const T* from, size_t n) { memcpy(to, from, n * sizeof(T)); }
template <class T> void clear(T* card, size_t n) { memset(card, 0, n * sizeof(T)); }
template <class T> void release(T* card) { free(card); }
inline void ok(int) {}
inline void finish() {}
inline double inUse(double& all) { return all = 0; }
#endif
