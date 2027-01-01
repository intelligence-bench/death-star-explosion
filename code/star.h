// star.h - what a lens makes of light that is far too bright for it: some of it bends at the edges of the iris's blades, at dust and at fine scratches in the glass, and lies around where it
// belongs as rays. Worked out from the iris itself: far behind it a wave is as strong as the Fourier transform of what lets it through, squared; for many colours of light, each of them
// so much wider as its waves are longer. How much of all light goes there is set for every frame (Look::star)
#pragma once
#include <cufft.h>
#include "post.h"

namespace iris {
constexpr int N = 4096, BLADES = 8, DUST = 260, SCRATCHES = 26;  // N: points across, of the iris and of the star: one of these is a pixel of a picture of 1080 lines
constexpr float WIDE = 1500;                                     // points that the iris is wide: the smaller, the wider the star
constexpr float CORE = 4;                                        // pixels: what stays so close is no ray
constexpr int WAVES = 27;
constexpr float SHORTEST = .42f, LONGEST = .68f, EVEN = .55f;  // micrometres; and of light that long a pixel is one point
DV float luck(int k, int n) { return u01(hash3(k, n, 77)); }
DV float evenly(int k, int n) { return 2 * luck(k, n) - 1; }  // -1 to 1

__global__ inline void kIris(float2* out) {  // how much of the light every point of it lets through
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= N * N) return;
  const float x = float(i % N - N / 2), y = float(i / N - N / 2), r = WIDE / 2;
  float open = 1;
  for (int k = 0; k < BLADES; k++) {  // each a little out of place, and its edge very slightly round, one more than another: the straighter it is, the thinner and longer its ray
    const float turn = 2 * M_PIf * (k + .13f) / BLADES + .02f * evenly(k, 1), far = r * cosf(M_PIf / BLADES) * (1 + .01f * evenly(k, 2)), along = y * cosf(turn) - x * sinf(turn);
    const float bends = (.1f + .9f * luck(k, 10) * luck(k, 10)) / 9;  // r divided by how wide the circle is that its edge belongs to
    open *= clampf(.5f + far - along * along * bends / (2 * r) - x * cosf(turn) - y * sinf(turn), 0, 1);
  }
  for (int k = 0; k < DUST && open > 0; k++) {
    const float dx = x - r * evenly(k, 3), dy = y - r * evenly(k, 4), size = .6f - 1.1f * logf(luck(k, 5) + 1e-6f);
    open *= 1 - .8f * expf(-(dx * dx + dy * dy) / (2 * size * size));
  }
  for (int k = 0; k < SCRATCHES && open > 0; k++) {
    const float turn = M_PIf * luck(k, 6), aside = x * cosf(turn) + y * sinf(turn) - r * evenly(k, 7), along = y * cosf(turn) - x * sinf(turn) - r * evenly(k, 8);
    if (fabsf(along) < r * (.1f + .6f * luck(k, 9))) open *= 1 - .35f * expf(-2 * aside * aside);
  }
  out[i] = make_float2(open, 0);
}
__global__ inline void kStrength(const float2* wave, float* out) {  // with the middle in the middle
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= N * N) return;
  const float2 q = wave[size_t(((i / N) + N / 2) % N) * N + (i % N + N / 2) % N];
  out[i] = q.x * q.x + q.y * q.y;
}
// The star around pixel 0, 0 of a picture of w x h that has no end, for one of the three layers of the film; each row has two places to spare (cuFFT)
__global__ inline void kLayer(const float* strength, float* out, int w, int h, float finer, int layer) {
  const int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
  if (x >= w || y >= h) return;
  static const float TAKES[3] = {.62f, .54f, .455f}, WIDELY[3] = {.03f, .03f, .024f};  // micrometres: what light each of them takes
  const float dx = (x < w / 2 ? x : x - w) / finer, dy = (y < h / 2 ? y : y - h) / finer, r2 = dx * dx + dy * dy, away = 1 - expf(-r2 / (2 * CORE * CORE));
  float sum = 0;
  for (int k = 0; k < WAVES; k++) {
    const float wave = SHORTEST + (LONGEST - SHORTEST) * k / (WAVES - 1), off = (wave - TAKES[layer]) / WIDELY[layer], s = EVEN / wave, u = dx * s + N / 2, v = dy * s + N / 2;
    if (u < 0 || v < 0 || u >= N - 1 || v >= N - 1) continue;
    const int i = int(u), j = int(v);
    const float a = u - i, b = v - j;
    const float* q = strength + size_t(j) * N + i;
    sum += expf(-.5f * off * off) * s * s * ((q[0] * (1 - a) + q[1] * a) * (1 - b) + (q[N] * (1 - a) + q[N + 1] * a) * b);
  }
  out[size_t(y) * (w + 2) + x] = sum * (1 - (1 - away) * (1 - away)) * smooth(.98f, .7f, sqrtf(r2) * 2 / N);  // and it ends softly where nobody knows more of it
}
__global__ inline void kPut(const float4* picture, int pw, int ph, float* out, int w, int h, int layer) {
  const int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
  if (x >= w || y >= h) return;
  out[size_t(y) * (w + 2) + x] = x < pw && y < ph ? (&picture[size_t(y) * pw + x].x)[layer] : 0;
}
__global__ inline void kTimes(float2* a, const float2* b, size_t n, float by) {
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < n) a[i] = make_float2(a[i].x * b[i].x - a[i].y * b[i].y, a[i].x * b[i].y + a[i].y * b[i].x) * by;
}
__global__ inline void kTake(const float* in, int w, float4* picture, int pw, int ph, int layer) {
  const int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
  if (x < pw && y < ph) (&picture[size_t(y) * pw + x].x)[layer] = fmaxf(in[size_t(y) * (w + 2) + x], 0);
}
}  // namespace iris

struct Star {
  int w = 0, h = 0;  // of the picture; all is worked out in one twice as wide and high, or what leaves it on one side would come back on the other
  Buf<float2> layer[3];  // the star's transform
  float sum[3];
  Buf<float> work;
  Buf<float4> rays;
  cufftHandle there = 0, back = 0;
  static void good(cufftResult r) {
    if (r != CUFFT_SUCCESS) fprintf(stderr, "cufft: %d\n", int(r)), exit(1);
  }
  static dim3 squares(int w, int h) { return dim3((w + 15) / 16, (h + 15) / 16); }
  size_t numbers() const { return size_t(w + 1) * (2 * h); }  // of a transform
  void make(int W, int H) {
    using namespace iris;
    w = W, h = H;
    const dim3 B(16, 16);
    Buf<float2> wave;
    Buf<float> strength;
    wave.need(size_t(N) * N), strength.need(size_t(N) * N);
    kIris<<<N * N / 256, 256>>>(wave.p);
    cufftHandle once;
    good(cufftPlan2d(&once, N, N, CUFFT_C2C)), good(cufftExecC2C(once, wave.p, wave.p, CUFFT_FORWARD)), good(cufftDestroy(once));
    kStrength<<<N * N / 256, 256>>>(wave.p, strength.p);
    wave.free();
    if (there) cufftDestroy(there), cufftDestroy(back);
    good(cufftPlan2d(&there, 2 * h, 2 * w, CUFFT_R2C)), good(cufftPlan2d(&back, 2 * h, 2 * w, CUFFT_C2R));
    work.need(2 * numbers()), rays.need(size_t(w) * h);
    for (int k = 0; k < 3; k++) {
      layer[k].need(numbers());
      kLayer<<<squares(2 * w, 2 * h), B>>>(strength.p, (float*)layer[k].p, 2 * w, 2 * h, h / 1080.f, k);
      good(cufftExecR2C(there, (float*)layer[k].p, layer[k].p));
      float2 all;  // the first of these numbers is what it adds up to
      layer[k].down(&all, 1), sum[k] = all.x;
    }
    strength.free();
  }
  const float4* around(const float4* picture, int W, int H) {  // what of its light goes there, if all of it did
    if (W != w || H != h) make(W, H);
    const dim3 B(16, 16);
    for (int k = 0; k < 3; k++) {
      iris::kPut<<<squares(2 * w, 2 * h), B>>>(picture, w, h, work.p, 2 * w, 2 * h, k);
      good(cufftExecR2C(there, work.p, (float2*)work.p));
      iris::kTimes<<<int((numbers() + 255) / 256), 256>>>((float2*)work.p, layer[k].p, numbers(), 1 / (sum[k] * 4 * w * h));
      good(cufftExecC2R(back, (float2*)work.p, work.p));
      iris::kTake<<<squares(w, h), B>>>(work.p, 2 * w, rays.p, w, h, k);
    }
    return rays.p;
  }
};
