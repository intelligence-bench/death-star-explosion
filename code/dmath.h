// dmath.h - small vectors, random numbers and directions, for the card and the processor.
#pragma once
#include "common.h"
#include <cuda_runtime.h>
#ifndef M_PIf
#define M_PIf 3.14159265358979f
#endif
#define HD static __forceinline__ __host__ __device__
#define DV static __forceinline__ __device__
HD float3 f3(float x, float y, float z) { return make_float3(x, y, z); }
HD float3 f3(float x) { return make_float3(x, x, x); }
HD float3 operator+(float3 a, float3 b) { return f3(a.x + b.x, a.y + b.y, a.z + b.z); }
HD float3 operator-(float3 a, float3 b) { return f3(a.x - b.x, a.y - b.y, a.z - b.z); }
HD float3 operator-(float3 a) { return f3(-a.x, -a.y, -a.z); }
HD float3 operator*(float3 a, float3 b) { return f3(a.x * b.x, a.y * b.y, a.z * b.z); }
HD float3 operator*(float3 a, float s) { return f3(a.x * s, a.y * s, a.z * s); }
HD float3 operator/(float3 a, float s) { return a * (1.f / s); }
HD void operator+=(float3& a, float3 b) { a = a + b; }
HD float2 operator+(float2 a, float2 b) { return make_float2(a.x + b.x, a.y + b.y); }
HD float2 operator-(float2 a, float2 b) { return make_float2(a.x - b.x, a.y - b.y); }
HD float2 operator*(float2 a, float s) { return make_float2(a.x * s, a.y * s); }
HD float2 operator/(float2 a, float s) { return make_float2(a.x / s, a.y / s); }
HD float4 operator+(float4 a, float4 b) { return make_float4(a.x + b.x, a.y + b.y, a.z + b.z, a.w + b.w); }
HD void operator+=(float4& a, float4 b) { a = a + b; }
HD float4 operator*(float4 a, float s) { return make_float4(a.x * s, a.y * s, a.z * s, a.w * s); }
HD float dot(float3 a, float3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
HD float3 cross(float3 a, float3 b) { return f3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x); }
HD float length(float3 a) { return sqrtf(dot(a, a)); }
HD float3 normalize(float3 a) { return a / fmaxf(1e-20f, length(a)); }
HD float clampf(float x, float a, float b) { return x < a ? a : (x > b ? b : x); }
HD float3 lerp3(float3 a, float3 b, float t) { return a + (b - a) * t; }
HD float smooth(float a, float b, float x) {
  float t = clampf((x - a) / (b - a), 0, 1);
  return t * t * (3 - 2 * t);
}
HD float lum(float3 c) { return .2126f * c.x + .7152f * c.y + .0722f * c.z; }
HD float3 xfP(const float* m, float3 p) {
  return f3(m[0] * p.x + m[1] * p.y + m[2] * p.z + m[3], m[4] * p.x + m[5] * p.y + m[6] * p.z + m[7],
      m[8] * p.x + m[9] * p.y + m[10] * p.z + m[11]);
}
HD float3 xfV(const float* m, float3 p) {
  return f3(m[0] * p.x + m[1] * p.y + m[2] * p.z, m[4] * p.x + m[5] * p.y + m[6] * p.z, m[8] * p.x + m[9] * p.y + m[10] * p.z);
}
HD float3 octDecode(uint32_t e) {
  float x = float(e & 65535) / 65535.f * 2 - 1, y = float(e >> 16) / 65535.f * 2 - 1, z = 1 - fabsf(x) - fabsf(y);
  if (z < 0) {
    float ox = (1 - fabsf(y)) * (x >= 0 ? 1.f : -1.f), oy = (1 - fabsf(x)) * (y >= 0 ? 1.f : -1.f);
    x = ox;
    y = oy;
  }
  return normalize(f3(x, y, z));
}
HD uint32_t floatBits(float f) {
  union {
    float a;
    uint32_t b;
  } u;
  u.a = f;
  return u.b;
}
HD float bitsFloat(uint32_t b) {
  union {
    float a;
    uint32_t b;
  } u;
  u.b = b;
  return u.a;
}
HD uint32_t hash1(uint32_t x) {
  x ^= x >> 16;
  x *= 0x7feb352du;
  x ^= x >> 15;
  x *= 0x846ca68bu;
  x ^= x >> 16;
  return x;
}
HD uint32_t hash3(uint32_t a, uint32_t b, uint32_t c) { return hash1(a + 0x9e3779b9u + hash1(b + 0x85ebca6bu + hash1(c + 0xc2b2ae35u))); }
HD float u01(uint32_t h) { return float(hash1(h) >> 8) * (1.f / 16777216.f); }
HD float vnoise(float3 p) {  // value noise 0..1
  float3 i = f3(floorf(p.x), floorf(p.y), floorf(p.z)), f = p - i;
  f = f * f * (f3(3) - f * 2.f);
  int x = int(i.x), y = int(i.y), z = int(i.z);
  auto H = [&](int a, int b, int c) { return float(hash3(x + a, y + b, z + c) >> 8) * (1.f / 16777216.f); };
  float a = H(0, 0, 0) * (1 - f.x) + H(1, 0, 0) * f.x, b = H(0, 1, 0) * (1 - f.x) + H(1, 1, 0) * f.x,
        c = H(0, 0, 1) * (1 - f.x) + H(1, 0, 1) * f.x, d = H(0, 1, 1) * (1 - f.x) + H(1, 1, 1) * f.x;
  float e = a * (1 - f.y) + b * f.y, g = c * (1 - f.y) + d * f.y;
  return e * (1 - f.z) + g * f.z;
}
// Owen-scrambled Sobol pairs (hash based scrambling)
HD uint32_t rev32(uint32_t x) {
  x = ((x >> 1) & 0x55555555u) | ((x & 0x55555555u) << 1);
  x = ((x >> 2) & 0x33333333u) | ((x & 0x33333333u) << 2);
  x = ((x >> 4) & 0x0f0f0f0fu) | ((x & 0x0f0f0f0fu) << 4);
  x = ((x >> 8) & 0x00ff00ffu) | ((x & 0x00ff00ffu) << 8);
  return (x >> 16) | (x << 16);
}
HD uint32_t owenRev(uint32_t x, uint32_t s) {
  x += s;
  x ^= x * 0x6c50b47cu;
  x ^= x * 0xb82f1e52u;
  x ^= x * 0xc7afe638u;
  x ^= x * 0x8d22f6e6u;
  return x;
}
struct Samp {
  uint32_t i, seed;
  uint32_t dim = 0;
  __forceinline__ __device__ float2 next() {
    uint32_t s = hash1(seed + 0x9e3779b9u * ++dim);
    uint32_t k = rev32(owenRev(rev32(i), s));
    uint32_t a = rev32(owenRev(k, hash1(s ^ 0xa511e9b3u)));
    uint32_t r = 0, v = 1u << 31;
    for (uint32_t j = k; j; j >>= 1, v ^= v >> 1)
      if (j & 1) r ^= v;
    uint32_t b = rev32(owenRev(rev32(r), hash1(s ^ 0x63d83595u)));
    return make_float2(float(a >> 8) * (1.f / 16777216.f), float(b >> 8) * (1.f / 16777216.f));
  }
};
DV float2 gauss2(float2 u) {
  float r = sqrtf(-2.f * logf(fmaxf(1e-6f, 1 - u.x * .9995f))), a = 2 * M_PIf * u.y;
  r = fminf(r, 3.2f);
  return make_float2(r * cosf(a), r * sinf(a));
}
DV void onb(float3 n, float3& t, float3& b) {
  float s = n.z >= 0 ? 1.f : -1.f, a = -1.f / (s + n.z), c = n.x * n.y * a;
  t = f3(1 + s * n.x * n.x * a, s * c, -s * n.x);
  b = f3(c, s + n.y * n.y * a, -n.y);
}
DV float3 coneDir(float3 d, float c, float2 u) {
  float z = 1 - u.x * (1 - c), r = sqrtf(fmaxf(0.f, 1 - z * z)), a = 2 * M_PIf * u.y;
  float3 t, b;
  onb(d, t, b);
  return normalize(t * (r * cosf(a)) + b * (r * sinf(a)) + d * z);
}
DV float3 cosDir(float3 n, float2 u) {
  float r = sqrtf(u.x), a = 2 * M_PIf * u.y;
  float3 t, b;
  onb(n, t, b);
  return normalize(t * (r * cosf(a)) + b * (r * sinf(a)) + n * sqrtf(fmaxf(0.f, 1 - u.x)));
}
DV float3 ggxH(float3 n, float a, float2 u) {
  float c = sqrtf((1 - u.x) / (1 + (a * a - 1) * u.x)), s = sqrtf(fmaxf(0.f, 1 - c * c)), p = 2 * M_PIf * u.y;
  float3 t, b;
  onb(n, t, b);
  return normalize(t * (s * cosf(p)) + b * (s * sinf(p)) + n * c);
}
DV float3 reflect3(float3 d, float3 n) { return d - n * (2 * dot(d, n)); }
DV float3 sph(float a, float b) {
  float z = 1 - 2 * a, r = sqrtf(fmaxf(0.f, 1 - z * z));
  return f3(r * cosf(6.2831853f * b), r * sinf(6.2831853f * b), z);
}

