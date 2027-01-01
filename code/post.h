// post.h - what a camera makes of light: glare, exposure, film curve, grain; image files.
#pragma once
#include "dmath.h"
#include "buffer.h"
#include <zlib.h>

struct Look {
  float exposure = 1.0f, bloom = 0.045f, grain = 0.012f, vignette = 0.18f, holdBack = 0;  // the last: the glare, 0 not at all .. 1
  float print = 1, rich = 1;  // contrast about the brightness of sunlit steel; how strongly its layers hold each other back, which makes colours stronger
  float deep = 0;             // contrast in what is darker than that; 0: the same
  float warm = 0;             // an orange filter in front of the lens, in mired: 159 turns daylight into lamplight
  float own = 1;              // so much of that contrast each layer of the film has of its own, which drives colours apart; the rest makes only brighter or darker
  float turns = 1;            // 1: what is too bright gets clipped in each layer for itself, and orange turns yellow before it gets white; 0: it pales and keeps its hue
  float star = 0;             // so much of the light goes into the rays of the lens (star.h)
  float both = 0;             // two exposures at once, as cameras take them that film how a rocket is lit: so much of the longer one is laid over the shorter one, ...
  float longer = 1;           // ... where that is dark, and this is its exposure. It has no glare, and where it is blinded it is just evenly bright. So it is there for the hull only, and not for fire
                              // (the fourth number of a pixel: up to 1: how much of the sky is hidden; and above that, which part of the light is not the hull's): that would be flat like paper
  float faint = 0;            // but fire that is no brighter than about this (as the numbers of the pictures of light: the hull in the sun is .2) counts as well, or it would be a black hole in it
  float local = 0;            // 1: the longer exposure is closed further wherever fire lights the hull so much that it would be one blank patch: by what the hull around that place has
  float soft = 0;             // no lens is as sharp as a computed edge: how wide it draws a point, in pixels of a picture of 1080 lines
  float halo = 0;             // so much of the light goes through the film, comes back from its base some pixels further on, and lies there in the red layer, which is the lowest
};

// ---- glare
// The glass of a lens scatters a little of the light all over the picture: the less the further away from where it belongs, about as distance ^ -2.4, but that never
// ends, so what is bright enough veils all of it. A sum of bells comes close to that, each twice as wide as the last; each is worked out in a picture half as large,
// with a black margin around it, so that they do not end where the picture does
struct Margin {
  int x, y;  // pixels of the picture that is half as large
};
__global__ inline void kDown(const float4* s, int w, int h, float4* d, int dw, int dh, Margin m) {
  int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
  if (x >= dw || y >= dh) return;
  float4 a = make_float4(0, 0, 0, 0);
  float W = 0;
  static const float k[4] = {1, 3, 3, 1};
  for (int j = 0; j < 4; j++)
    for (int i = 0; i < 4; i++) {
      int u = 2 * (x - m.x) - 1 + i, v = 2 * (y - m.y) - 1 + j;
      float q = k[i] * k[j];
      W += q;
      if (u >= -1 && v >= -1 && u <= w && v <= h) a += s[min(max(v, 0), h - 1) * w + min(max(u, 0), w - 1)] * q;
    }
  d[y * dw + x] = a * (1 / W);
}
__global__ inline void kBlur(const float4* s, float4* d, int w, int h, int dx, int dy, float sig) {
  int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
  if (x >= w || y >= h) return;
  int R = int(ceilf(sig * 4.5f));  // so far out that one does not see where it ends, however bright the light
  float4 a = make_float4(0, 0, 0, 0);
  float W = 0;
  for (int i = -R; i <= R; i++) {
    int u = x + i * dx, v = y + i * dy;
    if (u < 0 || v < 0 || u >= w || v >= h) {
      W += expf(-.5f * i * i / (sig * sig));
      continue;
    }
    float q = expf(-.5f * i * i / (sig * sig));
    a += s[v * w + u] * q;
    W += q;
  }
  d[y * w + x] = a * (1 / W);
}
DV float4 smoothAt(const float4* s, int w, int h, float x, float y) {  // cubic splines: straight lines from pixel to pixel would show as bands
  const int i = int(floorf(x)), j = int(floorf(y));
  const auto weights = [](float f, float (&k)[4]) {
    const float g = 1 - f;
    k[0] = g * g * g / 6, k[1] = (4 - 6 * f * f + 3 * f * f * f) / 6, k[2] = (4 - 6 * g * g + 3 * g * g * g) / 6, k[3] = f * f * f / 6;
  };
  float kx[4], ky[4];
  weights(x - i, kx), weights(y - j, ky);
  float4 sum = make_float4(0, 0, 0, 0);
  for (int b = 0; b < 4; b++)
    for (int a = 0; a < 4; a++) sum += s[min(max(j - 1 + b, 0), h - 1) * w + min(max(i - 1 + a, 0), w - 1)] * (kx[a] * ky[b]);
  return sum;
}
// A picture of its own (none: null), so much of it, and what is in the one half as large, which is sw x sh with its margin
__global__ inline void kUp(const float4* own, float share, const float4* s, int sw, int sh, Margin m, float4* d, int w, int h) {
  int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
  if (x >= w || y >= h) return;
  float4 sum = own ? own[y * w + x] * share : make_float4(0, 0, 0, 0);
  if (s) sum += smoothAt(s, sw, sh, (x + .5f) * .5f - .5f + m.x, (y + .5f) * .5f - .5f + m.y);
  d[y * w + x] = sum;
}

// film-like curve: soft toe, long shoulder, highlights lose colour slowly as they saturate (each layer clips on its own, with some
// cross-talk)
HD float curve(float x) {
  x = fmaxf(0.f, x);
  const float a = 2.35f, b = 0.05f, c = 2.25f, d = 0.62f, e = 0.10f;
  return clampf((x * (a * x + b)) / (x * (c * x + d) + e), 0, 1);
}
HD float harder(float x, float print, float deep) {  // from one contrast to the other over some two stops
  if (print == 1 && deep == 1) return x;
  const float stops = log2f(fmaxf(x, 1e-9f) / .18f);
  return .18f * exp2f(deep * stops + (print - deep) * log2f(1 + exp2f(1.5f * stops)) / 1.5f);
}
HD float3 film(float3 c, float print, float deep = 1, float own = 1, float turns = 1) {  // see Look
  const float3 m = f3(.88f * c.x + .09f * c.y + .03f * c.z, .055f * c.x + .885f * c.y + .06f * c.z, .025f * c.x + .095f * c.y + .88f * c.z);
  float3 on;  // the light on each layer
  if (own < 1) {
    const float l = fmaxf(lum(m), 1e-9f), all = harder(l, print, deep), each = own * print + 1 - own;
    on = f3(powf(fmaxf(m.x, 1e-9f) / l, each), powf(fmaxf(m.y, 1e-9f) / l, each), powf(fmaxf(m.z, 1e-9f) / l, each)) * all;
  } else on = f3(harder(m.x, print, deep), harder(m.y, print, deep), harder(m.z, print, deep));
  float3 o = f3(curve(on.x), curve(on.y), curve(on.z));
  if (turns < 1) {  // the middle one of the three stays as far between the other two as it was
    const float low = fminf(m.x, fminf(m.y, m.z)), high = fmaxf(m.x, fmaxf(m.y, m.z)), least = fminf(o.x, fminf(o.y, o.z)), most = fmaxf(o.x, fmaxf(o.y, o.z));
    const float3 keeps = f3(least) + (m - f3(low)) * ((most - least) / fmaxf(high - low, 1e-9f));
    o = o + (keeps - o) * ((1 - turns) * smooth(.25f, .85f, most));
  }
  return o;
}
HD float srgb(float x) { return x <= .0031308f ? 12.92f * x : 1.055f * powf(x, 1 / 2.4f) - .055f; }
struct Halo {  // see Look::halo: a small and blurred picture, w x h with its margin
  const float4* light;
  int w, h;
  Margin m;
  float small;  // so many times as large as the picture
};
// Only what comes from the outside of the hull: see Look::longer and Look::faint
DV float3 ofHull(float4 light, float faint) {
  const float3 c = f3(light.x, light.y, light.z);
  const float fire = clampf(light.w - 1, 0, 1) * (faint > 0 ? smooth(.1f * faint, faint, lum(c)) : 1), hull = 1 - fire, only = hull * hull * hull * hull;
  return c * (only * only);
}
DV float4 softly(const float4* s, int w, int h, int x, int y, float wide, float faint, float3& hull) {  // see Look::soft; wide: in pixels; hull: gets what of that is the hull's
  const int R = int(ceilf(3.5f * wide));
  float4 sum = make_float4(0, 0, 0, 0);
  float all = 0;
  hull = f3(0);
  for (int b = -R; b <= R; b++)
    for (int a = -R; a <= R; a++) {
      const float q = expf(-.5f * (a * a + b * b) / (wide * wide));
      const float4 light = s[min(max(y + b, 0), h - 1) * w + min(max(x + a, 0), w - 1)];
      sum += light * q, hull += ofHull(light, faint) * q, all += q;
    }
  return hull = hull * (1 / all), sum * (1 / all);
}
// How bright the hull is there (x: its logarithm times w; w: how much of the place is hull): blurred, that is what Look::local goes by
__global__ inline void kHullOf(const float4* s, int w, int h, float faint, float4* o) {
  const int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
  if (x >= w || y >= h) return;
  const float4 q = s[y * w + x];
  const float fire = clampf(q.w - 1, 0, 1), there = clampf(q.w, 0, 1) * (1 - fire) * (1 - fire) * (1 - fire) * (1 - fire);
  o[y * w + x] = make_float4(there * log2f(lum(ofHull(q, faint)) + 1e-3f), 0, 0, there);
}
// By how much the longer exposure is closed here
DV float closedFor(const Halo& hull, int x, int y, float longer) {
  constexpr float FROM = .35f, SHARE = .85f;  // light on the film from which on it closes; and that share of what is above it, in stops
  const float4 q = smoothAt(hull.light, hull.w, hull.h, (x + .5f) * hull.small - .5f, (y + .5f) * hull.small - .5f);
  return q.w > 1e-3f ? powf(1 + exp2f(q.x / q.w) * longer / FROM, -SHARE) : 1;
}
__global__ inline void kTone(const float4* s, const float4* bl, const float4* rays, Halo halo, Halo around, int w, int h, Look L, int frame, uchar3* o8, ushort3* o16) {
  int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
  if (x >= w || y >= h) return;
  int i = y * w + x;
  float3 hull = ofHull(s[i], L.faint);
  float4 a = L.soft > 0 ? softly(s, w, h, x, y, L.soft * h / 1080, L.faint, hull) : s[i], b = bl[i];
  float3 c = f3(a.x, a.y, a.z) * (1 - L.bloom - (rays ? L.star : 0)) + f3(b.x, b.y, b.z) * L.bloom;
  if (rays) c += f3(rays[i].x, rays[i].y, rays[i].z) * L.star;
  if (L.halo > 0) {
    const float4 q = smoothAt(halo.light, halo.w, halo.h, (x + .5f) * halo.small - .5f + halo.m.x, (y + .5f) * halo.small - .5f + halo.m.y);
    c += f3(1, .22f, .04f) * (L.halo * lum(f3(q.x, q.y, q.z)));
  }
  float u = (x + .5f) / w * 2 - 1, v = ((y + .5f) / h * 2 - 1) * h / w;
  float r2 = u * u + v * v;
  c = c * L.exposure;
  if (L.both > 0) {
    const float3 o = hull * (L.longer * (L.local > 0 ? closedFor(around, x, y, L.longer) : 1));
    const float l = lum(o);
    c += o * (L.both * (1 - smooth(.08f, .6f, lum(c))) / sqrtf(1 + 2 * l * l));
  }
  c = c * (1 - L.vignette * r2 * .75f);
  if (L.warm != 0) c = f3(c.x, c.y * expf(-.002575f * L.warm), c.z * expf(-.00839f * L.warm));  // as glowing bodies differ in 0.55 and 0.45 um from 0.61
  if (L.holdBack > 0) c = c * powf(1 + 25 * lum(c) * lum(c), -.275f * L.holdBack);
  if (L.rich != 1) c = f3(lum(c)) + (c - f3(lum(c))) * L.rich, c = f3(fmaxf(c.x, 0.f), fmaxf(c.y, 0.f), fmaxf(c.z, 0.f));
  c = film(c, L.print, L.deep > 0 ? L.deep : L.print, L.own, L.turns);
  // grain: strongest in the mid-tones, about 1.3 px at 1080p
  float gs = 1080.f / h;
  auto G = [&](int k) {
    float X = x * gs / 1.25f, Y = y * gs / 1.25f;
    int X0 = int(floorf(X)), Y0 = int(floorf(Y));
    float fx = X - X0, fy = Y - Y0;
    auto R = [&](int p, int q) {
      uint32_t hh = hash3(X0 + p, Y0 + q, frame * 3 + k);
      return u01(hh) + u01(hh * 31u + 7) - 1.f;
    };
    return (R(0, 0) * (1 - fx) + R(1, 0) * fx) * (1 - fy) + (R(0, 1) * (1 - fx) + R(1, 1) * fx) * fy;
  };
  float gm = G(0);
  c = f3(srgb(c.x), srgb(c.y), srgb(c.z));
  float l = lum(c);
  float ga = L.grain * (0.25f + 1.6f * l * (1.1f - l) * 1.3f);
  c = f3(c.x + ga * (gm + .35f * G(1)), c.y + ga * (gm + .35f * G(2)), c.z + ga * (gm + .35f * G(3)));
  float d = (u01(hash3(x, y, frame * 7 + 5)) - .5f);
  if (o8)
    o8[i] = make_uchar3(
        clampf(c.x * 255 + .5f + d * .99f, 0, 255), clampf(c.y * 255 + .5f + d * .99f, 0, 255), clampf(c.z * 255 + .5f + d * .99f, 0, 255));
  if (o16) o16[i] = make_ushort3(clampf(c.x * 65535, 0, 65535), clampf(c.y * 65535, 0, 65535), clampf(c.z * 65535, 0, 65535));
}

struct Post {
  std::vector<Buf<float4>> lv, tm, hulls;  // the last: see Look::local
  Buf<float4> glow;
  Buf<uchar3> o8;
  Buf<ushort3> o16;
  std::vector<uchar3> h8;
  std::vector<ushort3> h16;
  static dim3 grid(int w, int h) { return dim3((w + 15) / 16, (h + 15) / 16, 1); }
  static constexpr float FIRST = .30f, NEXT = .73f;  // of all glare, what is in the narrowest bell, 4 pixels wide in a picture of 1080 lines; and in every wider one, compared with the last
  void run(const float4* img, int W, int H, const Look& L, int frame, bool deep, const float4* rays = nullptr) {  // rays: Star::around, if there are to be any
    dim3 B(16, 16, 1);
    struct Size {
      int w, h;
      Margin m;
    };
    std::vector<Size> of{{W, H, {0, 0}}};
    int n = 0;
    for (int least = std::min(W, H); least > 3; least /= 2) n++;
    const int unit = 1 << (n - 1);  // what the margin of the largest has to be a multiple of, or the smaller ones would lie beside each other
    for (int i = 0, x = (W / 4 + unit - 1) / unit * unit, y = (H / 4 + unit - 1) / unit * unit, w = W / 2, h = H / 2; i < n; i++, x /= 2, y /= 2, w /= 2, h /= 2) of.push_back({w + 2 * x, h + 2 * y, {x, y}});
    const int fine = H > 1500 ? 1 : 0;  // so many of the narrowest are left out, for the same look
    lv.resize(n), tm.resize(n);
    for (int i = 0; i < n; i++) {
      const Size &a = of[i], &b = of[i + 1];
      lv[i].need(size_t(b.w) * b.h), tm[i].need(size_t(b.w) * b.h);
      kDown<<<grid(b.w, b.h), B>>>(i ? lv[i - 1].p : img, a.w, a.h, lv[i].p, b.w, b.h, i ? Margin{0, 0} : b.m);
    }
    for (int i = n - 1; i >= 0; i--) {
      const Size& a = of[i + 1];
      const float share = i < fine ? 0 : FIRST * powf(NEXT, float(i - fine));
      kBlur<<<grid(a.w, a.h), B>>>(lv[i].p, tm[i].p, a.w, a.h, 1, 0, 2.0f);
      kBlur<<<grid(a.w, a.h), B>>>(tm[i].p, lv[i].p, a.w, a.h, 0, 1, 2.0f);
      if (i == n - 1) kUp<<<grid(a.w, a.h), B>>>(lv[i].p, share, nullptr, 0, 0, Margin{0, 0}, tm[i].p, a.w, a.h);
      else kUp<<<grid(a.w, a.h), B>>>(lv[i].p, share, tm[i + 1].p, of[i + 2].w, of[i + 2].h, Margin{0, 0}, tm[i].p, a.w, a.h);
    }
    glow.need(size_t(W) * H);
    kUp<<<grid(W, H), B>>>(nullptr, 0, tm[0].p, of[1].w, of[1].h, of[1].m, glow.p, W, H);
    const int back = 1 + fine;  // the light that comes back from the base of the film lies some 8 pixels around, in a picture of 1080 lines
    const Halo halo = {lv[back].p, of[back + 1].w, of[back + 1].h, of[back + 1].m, 1.f / (2 << back)};
    size_t N = size_t(W) * H;
    o8.need(N);
    if (deep) o16.need(N);
    Halo around = {nullptr, W, H, {0, 0}, 1};
    if (L.local > 0 && L.both > 0) {
      const int times = 4 + fine;  // halved so often: it goes by some 30 pixels around, in a picture of 1080 lines
      hulls.resize(times + 2);
      hulls[0].need(size_t(W) * H);
      kHullOf<<<grid(W, H), B>>>(img, W, H, L.faint, hulls[0].p);
      for (int i = 1; i <= times; i++) {
        const int w = around.w / 2, h = around.h / 2;
        hulls[i].need(size_t(w) * h), kDown<<<grid(w, h), B>>>(hulls[i - 1].p, around.w, around.h, hulls[i].p, w, h, Margin{0, 0});
        around.w = w, around.h = h, around.small *= .5f;
      }
      hulls[times + 1].need(size_t(around.w) * around.h);
      kBlur<<<grid(around.w, around.h), B>>>(hulls[times].p, hulls[times + 1].p, around.w, around.h, 1, 0, 2.0f);
      kBlur<<<grid(around.w, around.h), B>>>(hulls[times + 1].p, hulls[times].p, around.w, around.h, 0, 1, 2.0f);
      around.light = hulls[times].p;
    }
    kTone<<<grid(W, H), B>>>(img, glow.p, rays, halo, around, W, H, L, frame, o8.p, deep ? o16.p : nullptr);
    h8.resize(N);
    o8.down(h8.data(), N);
    if (deep) {
      h16.resize(N);
      o16.down(h16.data(), N);
    }
  }
};

inline void writePNG(const std::string& f, int w, int h, const void* rgb, bool deep) {
  int bpp = deep ? 6 : 3;
  std::vector<unsigned char> raw(size_t(h) * (w * bpp + 1));
  for (int y = 0; y < h; y++) {
    unsigned char* r = &raw[size_t(y) * (w * bpp + 1)];
    r[0] = 1;
    const unsigned char* s = (const unsigned char*)rgb + size_t(y) * w * bpp;
    std::vector<unsigned char> line(w * bpp);
    if (deep)
      for (int i = 0; i < w * 3; i++) {
        line[2 * i] = s[2 * i + 1];
        line[2 * i + 1] = s[2 * i];
      }
    else memcpy(line.data(), s, w * bpp);
    for (int i = w * bpp - 1; i >= 0; i--) r[1 + i] = line[i] - (i >= bpp ? line[i - bpp] : 0);
  }
  uLongf cl = compressBound(raw.size());
  std::vector<unsigned char> z(cl);
  compress2(z.data(), &cl, raw.data(), raw.size(), 2);
  const std::string part = f + ".part";
  FILE* o = fopen(part.c_str(), "wb");
  if (!o) {
    fprintf(stderr, "cannot write %s\n", f.c_str());
    return;
  }
  auto be = [](uint32_t v, unsigned char* p) {
    p[0] = v >> 24;
    p[1] = v >> 16;
    p[2] = v >> 8;
    p[3] = v;
  };
  auto chunk = [&](const char* t, const unsigned char* d, uint32_t n) {
    unsigned char b[4];
    be(n, b);
    fwrite(b, 1, 4, o);
    fwrite(t, 1, 4, o);
    if (n) fwrite(d, 1, n, o);
    uint32_t c = crc32(0, (const Bytef*)t, 4);
    if (n) c = crc32(c, d, n);
    be(c, b);
    fwrite(b, 1, 4, o);
  };
  const unsigned char sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
  fwrite(sig, 1, 8, o);
  unsigned char ih[13];
  be(w, ih);
  be(h, ih + 4);
  ih[8] = deep ? 16 : 8;
  ih[9] = 2;
  ih[10] = ih[11] = ih[12] = 0;
  chunk("IHDR", ih, 13);
  chunk("IDAT", z.data(), cl);
  chunk("IEND", nullptr, 0);
  fclose(o);
  rename(part.c_str(), f.c_str());
}
