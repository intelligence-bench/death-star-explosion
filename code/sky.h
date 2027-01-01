// sky.h - the stars behind it all: points, added to a fine buffer with exact integer sums and then filtered down, so that they never shimmer.
#pragma once
#include "dmath.h"
#include "buffer.h"

struct Splat {
  Buf<unsigned long long> b;
  int W = 0, H = 0, SS = 0;
  void clear(int w, int h, int ss) {
    W = w * ss;
    H = h * ss;
    SS = ss;
    b.need(size_t(W) * H * 2);
    CK(cudaMemset(b.p, 0, size_t(W) * H * 16));
  }
};
struct CamPath {
  CamPose c[CAM_TS];
};
__global__ void kStars(const CamPath P, unsigned long long* b, int W, int H, int n,
    float gain) {  // a fixed random sky with real star statistics (3x fewer stars per magnitude brighter), drawn out if the camera turns
                   // while the shutter is open
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  float3 d = sph(u01(hash3(i, 1, 21)), u01(hash3(i, 2, 21)));
  auto at = [&](const CamPose& C, float2& q) {
    float z = dot(d, C.f);
    if (z < .1f) return false;
    q = make_float2((dot(d, C.r) / (z * C.tanv) * H / W * .5f + .5f) * W, (.5f - dot(d, C.u) / (z * C.tanv) * .5f) * H);
    return true;
  };
  float2 q0, q1;
  if (!at(P.c[0], q0) || !at(P.c[CAM_TS - 1], q1)) return;
  float mag = 7.2f + log10f(fmaxf(1e-7f, u01(hash3(i, 3, 21)))) / .47f;
  if (mag < -.5f) mag = -.5f;
  float f = powf(10.f, -.4f * (mag - 2.f));
  float t = u01(hash3(i, 4, 21));
  float3 c = t < .3f ? f3(.78f, .88f, 1.18f) : t < .72f ? f3(1.f, .98f, .95f) : f3(1.15f, .92f, .68f);
  const float len = sqrtf((q1.x - q0.x) * (q1.x - q0.x) + (q1.y - q0.y) * (q1.y - q0.y));
  const int m = min(64, 1 + int(len));
  float g = gain * f * 65536.f / m;
  auto q = [](float a) { return (unsigned long long)fminf(4e9f, fmaxf(0.f, a)); };
  for (int j = 0; j < m; j++) {
    float x = (j + .5f) / m * (CAM_TS - 1);
    int k = min(int(x), CAM_TS - 2);
    float w = x - k;
    float2 u, v;
    if (!at(P.c[k], u) || !at(P.c[k + 1], v)) continue;
    int X = int(floorf(u.x + (v.x - u.x) * w)), Y = int(floorf(u.y + (v.y - u.y) * w));
    if (X < 0 || Y < 0 || X >= W || Y >= H) continue;
    size_t o = (size_t(Y) * W + X) * 2;
    atomicAdd(b + o, (q(c.x * g) << 32) | q(c.y * g));
    atomicAdd(b + o + 1, (q(c.z * g) << 32));
  }
}
__global__ void kBehind(float4* c, int w, int h, const unsigned long long* st, int SS) {  // the stars behind everything, filtered like the picture itself
  const int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
  if (x >= w || y >= h) return;
  const int W = w * SS, H = h * SS, R = (3 * SS) / 2;
  const float sg = .46f * SS, cx = (x + .5f) * SS - .5f, cy = (y + .5f) * SS - .5f;
  float3 T = f3(0);
  float ws = 0;
  const int x0 = int(ceilf(cx - R)), x1 = int(floorf(cx + R)), y0 = int(ceilf(cy - R)), y1 = int(floorf(cy + R));
  for (int j = y0; j <= y1; j++)
    for (int i = x0; i <= x1; i++) {
      const float q = expf(-.5f * ((i - cx) * (i - cx) + (j - cy) * (j - cy)) / (sg * sg));
      ws += q;
      if (i < 0 || j < 0 || i >= W || j >= H) continue;
      const unsigned long long a = st[(size_t(j) * W + i) * 2], b = st[(size_t(j) * W + i) * 2 + 1];
      T += f3(float(a >> 32), float(a & 0xffffffffu), float(b >> 32)) * (q / 65536);
    }
  float4& a = c[y * w + x];
  const float3 o = f3(a.x, a.y, a.z) + T * (float(SS * SS) / ws * clampf(1 - a.w, 0, 1));
  a = make_float4(o.x, o.y, o.z, a.w);
}
