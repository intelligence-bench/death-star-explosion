// develop.h - from light (cd/m2) to a picture file: the glare of a lens, exposure, a film curve, PNG. All on the processor.
// The light itself can be kept in a file as well, so that a picture can be developed in another way without working it out again.
#pragma once
#include <zlib.h>
#include <string>
#include <vector>
#include "dmath.h"

struct Picture {
  int w = 0, h = 0;
  std::vector<float3> v;
  float3& at(int x, int y) { return v[size_t(y) * w + x]; }
  const float3& at(int x, int y) const { return v[size_t(y) * w + x]; }
};
inline void saveLight(const std::string& name, const Picture& p) {
  FILE* f = fopen(name.c_str(), "wb");
  if (!f || fwrite(&p.w, sizeof(int), 2, f) != 2 || fwrite(p.v.data(), sizeof(float3), p.v.size(), f) != p.v.size()) fprintf(stderr, "cannot write %s\n", name.c_str()), exit(2);
  fclose(f);
}
inline Picture loadLight(const std::string& name) {
  Picture p;
  FILE* f = fopen(name.c_str(), "rb");
  if (!f || fread(&p.w, sizeof(int), 2, f) != 2) fprintf(stderr, "cannot read %s\n", name.c_str()), exit(2);
  p.v.resize(size_t(p.w) * p.h);
  if (fread(p.v.data(), sizeof(float3), p.v.size(), f) != p.v.size()) fprintf(stderr, "%s is too short\n", name.c_str()), exit(2);
  fclose(f);
  return p;
}
inline Picture halved(const Picture& p) {
  Picture q{std::max(1, p.w / 2), std::max(1, p.h / 2), {}};
  q.v.resize(size_t(q.w) * q.h);
  for (int y = 0; y < q.h; y++)
    for (int x = 0; x < q.w; x++) {
      float3 s = f3(0);
      for (int k = 0; k < 4; k++) s += p.at(std::min(2 * x + (k & 1), p.w - 1), std::min(2 * y + (k >> 1), p.h - 1));
      q.at(x, y) = s * .25f;
    }
  return q;
}
inline void blur(Picture& p) {
  static const float k[7] = {.0702f, .1311f, .1907f, .2161f, .1907f, .1311f, .0702f};
  Picture q = p;
  for (int pass = 0; pass < 2; pass++) {
    for (int y = 0; y < p.h; y++)
      for (int x = 0; x < p.w; x++) {
        float3 s = f3(0);
        for (int i = -3; i <= 3; i++) {
          const int a = pass ? x : x + i, b = pass ? y + i : y;
          if (a >= 0 && b >= 0 && a < p.w && b < p.h) s += p.at(a, b) * k[i + 3];
        }
        q.at(x, y) = s;
      }
    p.v.swap(q.v);
  }
}
// Every lens throws a few per cent of the light around the place where it belongs, less and less further out
inline Picture glare(const Picture& p) {
  static const float share[7] = {.30f, .22f, .16f, .12f, .09f, .065f, .045f};
  Picture out{p.w, p.h, std::vector<float3>(p.v.size(), f3(0))}, small = p;
  for (int i = 0; i < 7; i++) {
    small = halved(small);
    blur(small);
    for (int y = 0; y < p.h; y++)
      for (int x = 0; x < p.w; x++) {
        const float X = clampf((x + .5f) * small.w / p.w - .5f, 0, small.w - 1.001f), Y = clampf((y + .5f) * small.h / p.h - .5f, 0, small.h - 1.001f);
        const int a = int(X), b = int(Y), a1 = std::min(a + 1, small.w - 1), b1 = std::min(b + 1, small.h - 1);
        out.at(x, y) += lerp3(lerp3(small.at(a, b), small.at(a1, b), X - a), lerp3(small.at(a, b1), small.at(a1, b1), X - a), Y - b) * share[i];
      }
  }
  return out;
}
// The film curve of the film (post.h), with its cross-talk between the colours
inline float onFilm(float x) {
  x = fmaxf(0.f, x);
  const float y = clampf((x * (2.35f * x + .05f)) / (x * (2.25f * x + .62f) + .10f), 0, 1);
  return y <= .0031308f ? 12.92f * y : 1.055f * powf(y, 1 / 2.4f) - .055f;
}
inline void savePNG(const std::string& name, int w, int h, const std::vector<unsigned char>& rgb) {
  std::vector<unsigned char> raw;
  raw.reserve(size_t(h) * (w * 3 + 1));
  for (int y = 0; y < h; y++) raw.push_back(0), raw.insert(raw.end(), rgb.begin() + size_t(y) * w * 3, rgb.begin() + size_t(y + 1) * w * 3);
  uLongf n = compressBound(raw.size());
  std::vector<unsigned char> z(n);
  compress2(z.data(), &n, raw.data(), raw.size(), 5);
  FILE* f = fopen(name.c_str(), "wb");
  if (!f) fprintf(stderr, "cannot write %s\n", name.c_str()), exit(2);
  const auto number = [](uint32_t v, unsigned char* p) { p[0] = v >> 24, p[1] = v >> 16, p[2] = v >> 8, p[3] = v; };
  const auto chunk = [&](const char* kind, const unsigned char* d, uint32_t len) {
    unsigned char b[4];
    number(len, b), fwrite(b, 1, 4, f), fwrite(kind, 1, 4, f), fwrite(d, 1, len, f);
    uint32_t c = crc32(0, (const Bytef*)kind, 4);
    if (len) c = crc32(c, d, len);
    number(c, b), fwrite(b, 1, 4, f);
  };
  static const unsigned char head[8] = {137, 80, 78, 71, 13, 10, 26, 10};
  unsigned char size[13] = {0, 0, 0, 0, 0, 0, 0, 0, 8, 2, 0, 0, 0};
  number(w, size), number(h, size + 4);
  fwrite(head, 1, 8, f), chunk("IHDR", size, 13), chunk("IDAT", z.data(), uint32_t(n)), chunk("IEND", size, 0);
  fclose(f);
}
constexpr float HULL = 1.1e4f;  // cd/m2: the sunlit hull, for which a camera is set at first
inline void onFilm(const float3& c, uint32_t luck, unsigned char* out) {  // c: 0.36 is the sunlit hull
  const float grain = (u01(luck) - .5f) * 1.6f + .5f;
  out[0] = (unsigned char)clampf(onFilm(.88f * c.x + .09f * c.y + .03f * c.z) * 255 + grain, 0, 255);
  out[1] = (unsigned char)clampf(onFilm(.055f * c.x + .885f * c.y + .06f * c.z) * 255 + grain, 0, 255);
  out[2] = (unsigned char)clampf(onFilm(.025f * c.x + .095f * c.y + .88f * c.z) * 255 + grain, 0, 255);
}
// An ordinary camera. stops: how many times it halves the light, against an exposure that is right for the sunlit hull
inline std::vector<unsigned char> develop(const Picture& p, const Picture& glow, float stops) {
  const float k = .36f / HULL * powf(2.f, -stops);
  std::vector<unsigned char> out(p.v.size() * 3);
  for (size_t i = 0; i < p.v.size(); i++) onFilm((p.v[i] * .94f + glow.v[i] * .06f) * k, uint32_t(i), &out[3 * i]);
  return out;
}

// ---- a camera for light that would blind any other, as was made for atomic tests: its film has layers of different speed, so that the sunlit hull and
// white hot gas a million times as bright both show their detail, and its lens throws no glare. What lies close together keeps its contrast
struct Even {  // means over squares of (2 r + 1)^2 pixels, cut off at the edges of the picture
  int w, h, r;
  std::vector<float> operator()(const std::vector<float>& f) const {
    std::vector<double> sum(size_t(w + 1) * (h + 1), 0.);
    for (int y = 0; y < h; y++)
      for (int x = 0; x < w; x++) sum[size_t(y + 1) * (w + 1) + x + 1] = f[size_t(y) * w + x] + sum[size_t(y) * (w + 1) + x + 1] + sum[size_t(y + 1) * (w + 1) + x] - sum[size_t(y) * (w + 1) + x];
    std::vector<float> out(f.size());
    for (int y = 0; y < h; y++)
      for (int x = 0; x < w; x++) {
        const int a = std::max(0, x - r), b = std::min(w, x + r + 1), c = std::max(0, y - r), d = std::min(h, y + r + 1);
        out[size_t(y) * w + x] = float((sum[size_t(d) * (w + 1) + b] - sum[size_t(c) * (w + 1) + b] - sum[size_t(d) * (w + 1) + a] + sum[size_t(c) * (w + 1) + a]) / double(size_t(b - a) * (d - c)));
      }
    return out;
  }
};
// How many stops above the sunlit hull it shows what is that many stops above it: a third of a stop for the first one, less and less further up. White hot
// gas, 13 to 18 stops up, then still lies below the white of the picture, so that one sees what is in it. The same for all pictures, so that they can be
// compared, and so that nothing flickers when they move
inline float layers(float stops) { return stops < 0 ? .6f * stops : 3 * powf(stops / 17, .8f); }
inline std::vector<unsigned char> special(const Picture& p) {
  constexpr float DARK = .1f, RICH = 1.35f;  // the sunlit hull is shown darker than usual (.36); colours are made a little stronger
  const size_t n = p.v.size();
  std::vector<float> l(n), l2(n), a(n), b(n);
  for (size_t i = 0; i < n; i++) l[i] = log2f(fmaxf(lum(p.v[i]), 1e-4f * HULL) / HULL), l2[i] = l[i] * l[i];
  // what is broad (a guided filter: it follows edges of more than a stop or so, and smooths what is weaker)
  const Even even = {p.w, p.h, std::max(2, p.h / 24)};
  const std::vector<float> m = even(l), m2 = even(l2);
  for (size_t i = 0; i < n; i++) {
    const float spread = m2[i] - m[i] * m[i];
    a[i] = spread / (spread + 1), b[i] = m[i] * (1 - a[i]);
  }
  const std::vector<float> A = even(a), B = even(b);
  std::vector<unsigned char> out(3 * n);
  for (size_t i = 0; i < n; i++) {
    const float broad = A[i] * l[i] + B[i], level = layers(broad) + l[i] - broad, y = lum(p.v[i]);
    if (y <= 0) {
      onFilm(f3(0), uint32_t(i), &out[3 * i]);
      continue;
    }
    const float3 c = p.v[i] / y, strong = f3(1) + (c - f3(1)) * RICH;
    onFilm(f3(fmaxf(strong.x, 0), fmaxf(strong.y, 0), fmaxf(strong.z, 0)) * (DARK * exp2f(level)), uint32_t(i), &out[3 * i]);
  }
  return out;
}
