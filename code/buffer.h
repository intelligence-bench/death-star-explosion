// buffer.h - a piece of the card's memory that grows as needed (for print.cu).
#pragma once
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>

#define CK(x) \
  do { \
    cudaError_t e_ = (x); \
    if (e_ != cudaSuccess) { \
      fprintf(stderr, "CUDA error %s at %s:%d: %s\n", #x, __FILE__, __LINE__, cudaGetErrorString(e_)); \
      exit(3); \
    } \
  } while (0)
template <class T> struct Buf {
  T* p = nullptr;
  size_t n = 0;
  void alloc(size_t m) {
    if (m == n) return;
    free();
    n = m;
    if (m) CK(cudaMalloc((void**)&p, m * sizeof(T)));
  }
  void need(size_t m) {
    if (m > n) alloc(m);
  }
  void free() {
    if (p) cudaFree(p);
    p = nullptr;
    n = 0;
  }
  void up(const T* h, size_t m) {
    need(m);
    if (m) CK(cudaMemcpy(p, h, m * sizeof(T), cudaMemcpyHostToDevice));
  }
  void up(const std::vector<T>& v) { up(v.data(), v.size()); }
  void down(T* h, size_t m) const { CK(cudaMemcpy(h, p, m * sizeof(T), cudaMemcpyDeviceToHost)); }
};
