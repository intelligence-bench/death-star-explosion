// hullatlas.h - the hull as it was before the blast. The station of the film is built from nine million parts, and drawing those takes another program and ray tracing. So
// here it comes as pictures of them: from six sides without perspective, and once more from where the camera of this shot stands. This file reads them and answers what
// the hull looks like at any place. Each side has its light from the sun, from the planet and from its windows, its lamps, its paint, which way its surface leans, and how deep it is.
//
// THE FILES (FOLDER/*.mkv): every frame is a picture in 12 bit grey, side after side in the order of sides.txt.
//   sun, fill, windows, lamps, paint   how bright, 3072 x 3072, logarithms (levelled)
//   hue                                1536 x 1536, 11 for each side: the share of red and that of blue, for each of sun, fill, windows, lamps; the share of lamps with batteries; and red and blue of paint
//   lean                               2 for each side: how far the surface leans to the right and up
//   deep                               km below the sphere of the station, logarithms; white: nothing there
//   sides.txt                          a line for each side: km from the middle to the edge; km to the eye, 0: no perspective; then where it is seen from, what is right, what is up
#pragma once
#include <cuda_fp16.h>
#include <string>
#include <vector>
#include "blackout.h"
#include "blueprint.h"
#include "run.h"

struct HullSpot {
  float3 sun, fill, windows;  // light, see above
  float3 lamps;               // as seen from straight above; at a slant they stand closer together: divide by the cosine
  float battery;
  float3 albedo, normal;
  float height;  // km
};

// What a kernel needs. Light is kept as brightness (16 bit floats) in full and colour in half the size
struct HullAtlas {
  static constexpr int SIDES = 7;
  cudaTextureObject_t light;   // mean of red, green and blue of sun, fill, windows, lamps
  cudaTextureObject_t hue[2];  // share of red and of blue in that: of sun and fill, of windows and lamps
  cudaTextureObject_t albedo;  // and battery
  cudaTextureObject_t lean;    // normal: to the right and up in the picture
  cudaTextureObject_t deep;    // km below bp::RK
  float3 axis[SIDES], right[SIDES], up[SIDES];
  float half[SIDES], away[SIDES];  // km: from the middle to the edge of what is kept; see above
  float pixels;                    // a side
};

namespace hull {
constexpr float BLEND = .10f;   // two sides are mixed where they suit almost equally well: so much difference in the cosine
constexpr float RELIEF = .5f;   // km: how far things stand out of the smooth shape of the hull, or go down into it
constexpr float HIDDEN = 1.2f;  // km: a side that finds something so far in front of a place does not see the place itself

// Where p (km) is in the picture of side k, 0..1 from the top left
DV float2 inPicture(const HullAtlas& H, int k, float3 p) {
  const float near = H.away[k] > 0 ? H.away[k] / (H.away[k] - dot(p, H.axis[k])) : 1.f, s = .5f * near / H.half[k];
  return make_float2(.5f + dot(p, H.right[k]) * s, .5f - dot(p, H.up[k]) * s);
}
DV float3 toSide(const HullAtlas& H, int k, float3 p) { return H.away[k] > 0 ? normalize(H.axis[k] * H.away[k] - p) : H.axis[k]; }
DV float pixelAt(const HullAtlas& H, int k, float3 p) {  // km
  return 2 * H.half[k] / H.pixels * (H.away[k] > 0 ? 1 - dot(p, H.axis[k]) / H.away[k] : 1.f);
}
// Which sides show a place, and how well
struct Views {
  static constexpr int N = HullAtlas::SIDES;
  float suits[N], best;  // cosine between the ways to that side and to the eye; far below -1 for a side that does not see the place
  float face[N], lod[N], height[N];
  float2 at[N];
};
DV Views views(const HullAtlas& H, float3 p, float3 out, float3 toEye, float km) {
  Views v;
  const float r = length(p), slant = fmaxf(.1f, dot(out, toEye));
  v.best = -9;
  for (int k = 0; k < Views::N; k++) {
    const float3 way = toSide(H, k, p);
    v.face[k] = dot(out, way), v.suits[k] = -9;
    if (v.face[k] <= 0) continue;
    v.at[k] = inPicture(H, k, p);
    const float edge = fmaxf(fabsf(v.at[k].x - .5f), fabsf(v.at[k].y - .5f));
    if (edge > .5f) continue;
    v.lod[k] = fmaxf(0.f, log2f(fmaxf(km, 1e-4f) * sqrtf(v.face[k] / slant) / pixelAt(H, k, p)));
    v.height[k] = bp::RK - tex2DLayeredLod<float>(H.deep, v.at[k].x, v.at[k].y, k, fmaxf(v.lod[k], 1.f));
    const float along = dot(p, way), before = sqrtf(fmaxf(0.f, along * along + v.height[k] * v.height[k] - r * r)) - along;  // what it sees is so far in front of p
    const float sees = smooth(0.f, .05f, v.face[k]) * (1 - smooth(.47f, .5f, edge)) *
                       (1 - smooth(.5f * HIDDEN, HIDDEN, before * fmaxf(v.face[k], along / r)));
    v.suits[k] = dot(way, toEye) - 3 * (1 - sees);
    v.best = fmaxf(v.best, v.suits[k]);
  }
  return v;
}
}  // namespace hull

// The smooth shape of the hull (bp::inside) in the direction dir from the middle of the station: how far it is there, km, and which way
// it faces
DV float hullShape(float3 dir, float3& out) {
  const float3 da = bp::dirLL(bp::DLAT, bp::DLON);
  const float ca = cosf(bp::DANG * .01745329f), sa = sinf(bp::DANG * .01745329f), ar = bp::RK * sa,
              rc = (ar * ar + bp::DDEP * bp::DDEP) / (2 * bp::DDEP);
  out = dir;
  if (dot(dir, da) > ca) {  // the bowl of the dish
    const float3 dc = da * (bp::RK * ca - bp::DDEP + rc);
    const float b = dot(dir, dc), r = b - sqrtf(fmaxf(0.f, b * b - dot(dc, dc) + rc * rc));
    if (r < bp::RK) {
      out = (dc - dir * r) / rc;
      return r;
    }
  }
  const float flat = sqrtf(dir.x * dir.x + dir.y * dir.y), floor = (bp::RK - bp::EQD) / fmaxf(flat, .1f), z = fabsf(dir.z);
  if (z * floor < bp::EQH) {  // the floor of the trench along the equator, and its walls
    out = f3(dir.x / flat, dir.y / flat, 0);
    return floor;
  }
  if (z * bp::RK < bp::EQH) {
    out = f3(0, 0, dir.z > 0 ? -1.f : 1.f);
    return bp::EQH / z;
  }
  return bp::RK;
}

// The hull as one sees it on looking at p (km from the middle of the station), a place on its smooth shape that faces the way `out`, from the
// direction toEye; averaged over a width of km across the line of sight (half a pixel, if 16 rays or more make up a pixel). All in the axes of
// the station as it was built: for a piece that has turned, turn toEye back. Sides that see p from where the eye is come first, for they see
// the same walls of whatever stands there
DV HullSpot hullSeen(const HullAtlas& H, float3 p, float3 out, float3 toEye, float km) {
  hull::Views v = hull::views(H, p, out, toEye, km);
  if (v.best < -1.5f && fabsf(out.z) > .9f && fabsf(p.z) < 1.01f * bp::EQH) {  // a wall of the trench that no side sees: like the floor beside it
    const float flat = sqrtf(p.x * p.x + p.y * p.y), floor = bp::RK - bp::EQD;
    out = f3(p.x / flat, p.y / flat, 0);
    p = out * floor + f3(0, 0, copysignf(bp::EQH - .1f - .6f * fmaxf(0.f, flat - floor), p.z));
    v = hull::views(H, p, out, toEye, km);
  }
  const float r = length(p), slant = fmaxf(.25f, dot(out, toEye));
  HullSpot s = {};
  float all = 0;
  for (int k = 0; k < HullAtlas::SIDES; k++) {
    const float share = v.suits[k] > -9 ? smooth(v.best - hull::BLEND, v.best, v.suits[k]) : 0.f, lod = v.lod[k];
    if (share <= 0) continue;
    float height = v.height[k];
    float2 at;
    for (int i = 0; i < 2; i++) {  // what stands out of the shape meets the line of sight earlier, what lies deeper later
      at = hull::inPicture(H, k, p + toEye * (clampf(height - r, -hull::RELIEF, hull::RELIEF) / slant));
      height = bp::RK - tex2DLayeredLod<float>(H.deep, at.x, at.y, k, fmaxf(lod, 1.f));
    }
    const float x = at.x, y = at.y, rough = fmaxf(0.f, lod - 1);
    const float4 light = tex2DLayeredLod<float4>(H.light, x, y, k, lod), paint = tex2DLayeredLod<float4>(H.albedo, x, y, k, lod),
                 hue0 = tex2DLayeredLod<float4>(H.hue[0], x, y, k, rough), hue1 = tex2DLayeredLod<float4>(H.hue[1], x, y, k, rough);
    const float2 lean = tex2DLayeredLod<float2>(H.lean, x, y, k, lod);
    auto coloured = [&](float bright, float red, float blue) { return f3(red, 1 - red - blue, blue) * (3 * bright * share); };
    s.sun += coloured(light.x, hue0.x, hue0.y);
    s.fill += coloured(light.y, hue0.z, hue0.w);
    s.windows += coloured(light.z, hue1.x, hue1.y);
    s.lamps += coloured(light.w * v.face[k], hue1.z, hue1.w);
    s.albedo += f3(paint.x, paint.y, paint.z) * share;
    s.battery += paint.w * share;
    s.normal += (H.right[k] * lean.x + H.up[k] * lean.y + H.axis[k] * sqrtf(fmaxf(0.f, 1 - lean.x * lean.x - lean.y * lean.y))) * share;
    s.height += height * share;
    all += share;
  }
  if (all <= 0) return {{}, {}, {}, {}, 0, {}, out, r};
  const float one = 1 / all;
  return {s.sun * one, s.fill * one, s.windows * one, s.lamps * one, s.battery * one, s.albedo * one, normalize(s.normal), s.height * one};
}
// The hull in the direction dir from the middle of the station, seen from straight above
DV HullSpot hullAt(const HullAtlas& H, float3 dir, float km) {
  float3 out;
  const float r = hullShape(dir, out);
  return hullSeen(H, dir * r, out, out, km);
}
// The finest that the pictures know of the hull's form at p, a place on its smooth shape, km from the middle: for light that they know nothing of. Every ray of a pixel has to find its own
// place there and see how that is lit, for gaps and edges are narrower than a pixel, and once they are averaged no light can bring them out
struct HullForm {
  float3 at, normal;  // at: where it really is
  int side;           // the one that looks down on it, so that nothing is hidden from it
};
DV float heightIn(const HullAtlas& H, int side, float3 p, float km) {  // km from the middle, of what this side sees where p is in its picture
  const float2 at = hull::inPicture(H, side, p);
  return bp::RK - tex2DLayeredLod<float>(H.deep, at.x, at.y, side, fmaxf(0.f, log2f(km / hull::pixelAt(H, side, p))));
}
DV int sideAbove(const HullAtlas& H, float3 p) {
  int k = 0;
  for (int n = 1; n < HullAtlas::SIDES; n++)
    if (H.away[n] <= 0 && dot(p, H.axis[n]) > dot(p, H.axis[k])) k = n;
  return k;
}
DV HullForm hullForm(const HullAtlas& H, float3 p, int k) {
  const float2 at = hull::inPicture(H, k, p), lean = tex2DLayeredLod<float2>(H.lean, at.x, at.y, k, 0);
  return {normalize(p) * heightIn(H, k, p, .01f), normalize(H.right[k] * lean.x + H.up[k] * lean.y + H.axis[k] * sqrtf(fmaxf(0.f, 1 - lean.x * lean.x - lean.y * lean.y))), k};
}
DV HullForm hullForm(const HullAtlas& H, float3 p) { return hullForm(H, p, sideAbove(H, p)); }
// Each side sees only the walls that face it. If light comes from one side of the border between two of them, the walls in the one picture are lit and those in the other are dark, and the
// border shows as a seam. So near it what each of them makes of the light has to count: this much for side k, not yet divided by the sum for all sides
DV float formShare(const HullAtlas& H, float3 p, int k, int best) {
  constexpr float WIDE = .45f;  // so much difference in the cosine: some 18 degrees to either side of the border
  return H.away[k] > 0 ? 0 : k == best ? 1 : smooth(dot(p, H.axis[best]) / length(p) - WIDE, dot(p, H.axis[best]) / length(p), dot(p, H.axis[k]) / length(p));
}
// Does light from the direction `to` get there past all that stands around it?
DV bool getsTo(const HullAtlas& H, const HullForm& f, float3 to) {
  constexpr float FIRST = .05f, WIDER = 1.3f, REACHES = 9, ROOM = .012f, SHARP = .15f;  // km: the first step; every step so much longer; no shadow is longer where one would see it; ...
  for (float s = FIRST; s < REACHES; s *= WIDER) {                                     // ... or it would shade itself; and so much of a step what throws it has to be wide
    const float3 q = f.at + to * s;
    if (dot(q, q) > (bp::RK + hull::RELIEF) * (bp::RK + hull::RELIEF)) return true;
    const float r = heightIn(H, f.side, q, SHARP * s), x = dot(q, H.right[f.side]), y = dot(q, H.up[f.side]), deep = r * r - x * x - y * y;
    if (deep > 0 && sqrtf(deep) > dot(q, H.axis[f.side]) + ROOM) return false;
  }
  return true;
}
// What is left of the light of the lamps in the direction dir, t seconds after the reactor goes; battery: see HullSpot
DV float hullLampsLeft(float3 dir, float battery, float t) {
  const float3 first = bp::dirLL(bp::DLAT, bp::DLON);
  return (1 - battery) * lampPower(outageAt(dir, first, false), t) + battery * lampPower(outageAt(dir, first, true), t);
}

// ==== getting it onto the card
namespace hull {
DV unsigned short toHalf(float v) { return __half_as_ushort(__float2half_rn(v)); }  // the bits of a 16 bit float
DV float fromHalf(unsigned short v) { return __half2float(__ushort_as_half(v)); }
constexpr int COLOURS = 4, BATTERY = 12, ALBEDO = 13, NORMAL = 16, DEEP = 19, CHANNELS = 20;  // in memory: sun, fill, windows, lamps (three each) ...
constexpr int FULL = 8, SMALL = 11;  // pictures for each side: these in full, and these half as wide
HD float levelled(float v, float low, float most) { return low * (exp2f(v * log2f(1 + most / low)) - 1); }
// p: all pictures of one side, one after the other: sun, fill, windows, lamps, paint, lean (2), deep; then hue
__global__ inline void kKeep(const unsigned short* p, float* o, int w) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x, x = i % w, y = i / w;
  if (y >= w) return;
  const size_t n = size_t(w) * w, small = n / 4, at = size_t(y / 2) * (w / 2) + x / 2;
  const auto full = [&](int k) { return p[n * k + i] * (1 / 4095.f); };
  const auto half = [&](int k) { return p[n * FULL + small * k + at] * (1 / 4095.f); };
  static const float low[5] = {.005f, .0003f, .0002f, .001f, .05f}, most[5] = {.6f, .02f, .06f, 1.2f, .45f};
  for (int k = 0; k < 5; k++) {
    const float all = 3 * levelled(full(k), low[k], most[k]), red = half(k < 4 ? 2 * k : 9), blue = half(k < 4 ? 2 * k + 1 : 10);
    const int to = k < 4 ? 3 * k : ALBEDO;
    o[n * to + i] = all * red, o[n * (to + 1) + i] = all * fmaxf(1 - red - blue, 0), o[n * (to + 2) + i] = all * blue;
    if (k == 3) o[n * BATTERY + i] = all * half(8);
  }
  const float a = 2 * full(5) - 1, b = 2 * full(6) - 1, deep = full(7);
  o[n * NORMAL + i] = a, o[n * (NORMAL + 1) + i] = b, o[n * (NORMAL + 2) + i] = sqrtf(fmaxf(1 - a * a - b * b, 0));
  o[n * DEEP + i] = deep > .94f ? bp::RK : levelled(deep, .05f, 24) - .3f;
}
__global__ inline void kHalve(const float* s, float* o, int w) {  // the next smaller picture
  const int i = blockIdx.x * blockDim.x + threadIdx.x, h = w / 2, x = i % h, y = i / h;
  if (y >= h) return;
  for (int c = 0; c < CHANNELS; c++) {
    const float* q = s + size_t(w) * w * c + size_t(2 * y) * w + 2 * x;
    o[size_t(h) * h * c + size_t(y) * h + x] = .25f * (q[0] + q[1] + q[w] + q[w + 1]);
  }
}
struct Packed {  // one picture, as it goes into the textures
  ushort4* light;
  uchar4 *hue[2], *albedo;
  char2* lean;
  unsigned short* deep;
};
__global__ inline void kPack(const float* s, Packed o, int w) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x, x = i % w, y = i / w;
  if (y >= w) return;
  const size_t n = size_t(w) * w;
  uint32_t dice = hash3(x, y, w);
  auto byte = [&](float v) { return (unsigned char)(clampf(v, 0, 1) * 254.99f + u01(dice++)); };  // rounded up or down by chance: no banding
  auto root = [](float v) { return v <= .0031308f ? 12.92f * v : 1.055f * powf(v, 1 / 2.4f) - .055f; };  // as the texture unit undoes it
  auto small = [](float v) { return (signed char)floorf(clampf(v, -1, 1) * 127 + .5f); };
  float sum[COLOURS];
  unsigned char hue[2 * COLOURS];
  for (int k = 0; k < COLOURS; k++) {
    const float r = s[n * 3 * k + i], g = s[n * (3 * k + 1) + i], b = s[n * (3 * k + 2) + i];
    sum[k] = fmaxf(0.f, r + g + b);
    hue[2 * k] = byte(sum[k] > 1e-7f ? r / sum[k] : 1 / 3.f), hue[2 * k + 1] = byte(sum[k] > 1e-7f ? b / sum[k] : 1 / 3.f);
  }
  o.light[i] = make_ushort4(toHalf(sum[0] / 3), toHalf(sum[1] / 3), toHalf(sum[2] / 3), toHalf(sum[3] / 3));
  for (int k = 0; k < 2; k++) o.hue[k][i] = make_uchar4(hue[4 * k], hue[4 * k + 1], hue[4 * k + 2], hue[4 * k + 3]);
  auto of = [&](int c) { return s[n * c + i]; };
  o.albedo[i] = make_uchar4(byte(root(of(ALBEDO))), byte(root(of(ALBEDO + 1))), byte(root(of(ALBEDO + 2))), byte(of(BATTERY) / fmaxf(sum[3], 1e-7f)));
  const float3 lean = normalize(f3(of(NORMAL), of(NORMAL + 1), of(NORMAL + 2)));
  o.lean[i] = make_char2(small(lean.x), small(lean.y));
  o.deep[i] = toHalf(of(DEEP));
}
}  // namespace hull

class HullAtlasFiles {
public:
  HullAtlas atlas = {};
  size_t bytes = 0;  // of the card's memory
  bool load(const std::string& folder) {
    static const struct {
      const char* name;
      int many, smaller;  // pictures for each side; so many times less wide
    } kinds[] = {{"sun", 1, 1}, {"fill", 1, 1}, {"windows", 1, 1}, {"lamps", 1, 1}, {"paint", 1, 1}, {"lean", 2, 1}, {"deep", 1, 1}, {"hue", hull::SMALL, 2}};
    std::vector<FILE*> from;
    for (const auto& q : kinds) from.push_back(popen(("ffmpeg -v error -nostdin -i '" + folder + "/" + q.name + ".mkv' -f rawvideo -pix_fmt gray12le -").c_str(), "r"));
    FILE* sides = fopen((folder + "/sides.txt").c_str(), "r");
    prepare();
    const size_t n = size_t(WIDE) * WIDE;
    std::vector<unsigned short> all(hull::FULL * n + hull::SMALL * (n / 4));
    bool whole = sides;
    for (int k = 0; k < HullAtlas::SIDES && whole; k++) {
      float3 &a = atlas.axis[k], &r = atlas.right[k], &u = atlas.up[k];
      whole = fscanf(sides, "%f %f %f %f %f %f %f %f %f %f %f", &atlas.half[k], &atlas.away[k], &a.x, &a.y, &a.z, &r.x, &r.y, &r.z, &u.x, &u.y, &u.z) == 11;
      size_t at = 0;
      for (size_t q = 0; q < from.size() && whole; q++) {
        const size_t part = kinds[q].many * n / (kinds[q].smaller * kinds[q].smaller);
        whole = from[q] && fread(all.data() + at, 2, part, from[q]) == part, at += part;
      }
      if (whole) side(all, k);
    }
    for (FILE* f : from)
      if (f) pclose(f);
    if (sides) fclose(sides);
    if (!whole) return fprintf(stderr, "cannot read the pictures of the hull in %s (they need ffmpeg)\n", folder.c_str()), false;
    finish();
    for (void* p : {(void*)raw, (void*)work, (void*)next, (void*)pack.light, (void*)pack.hue[0], (void*)pack.hue[1], (void*)pack.albedo,
             (void*)pack.lean, (void*)pack.deep})
      release(p);
    atlas.light = light.texture(), atlas.hue[0] = hue[0].texture(), atlas.hue[1] = hue[1].texture();
    atlas.albedo = albedo.texture(), atlas.lean = lean.texture(), atlas.deep = deep.texture();
    return true;
  }

private:
  struct Layers {  // the same pictures of all sides, in all sizes
    cudaMipmappedArray_t mips = nullptr;
    int size = 0, levels = 0, texelBytes = 0;
    cudaTextureReadMode read = cudaReadModeElementType;
    bool rooted = false;
    size_t make(int w, cudaChannelFormatDesc format, cudaTextureReadMode how, bool srgb = false) {
      size = w, read = how, rooted = srgb, texelBytes = (format.x + format.y + format.z + format.w) / 8;
      size_t all = 0;
      for (levels = 0; w >> levels >= 8; levels++) all += size_t(w >> levels) * (w >> levels) * texelBytes * HullAtlas::SIDES;
      ok(cudaMallocMipmappedArray(&mips, &format, make_cudaExtent(w, w, HullAtlas::SIDES), levels, cudaArrayLayered));
      return all;
    }
    void put(int side, int level, const void* from) {
      if (level < 0 || level >= levels) return;
      const int w = size >> level;
      cudaMemcpy3DParms c = {};
      ok(cudaGetMipmappedArrayLevel(&c.dstArray, mips, level));
      c.srcPtr = make_cudaPitchedPtr((void*)from, size_t(w) * texelBytes, w, w);
      c.dstPos = make_cudaPos(0, 0, side);
      c.extent = make_cudaExtent(w, w, 1);
      c.kind = cudaMemcpyDeviceToDevice;
      ok(cudaMemcpy3D(&c));
    }
    cudaTextureObject_t texture() const {
      cudaResourceDesc r = {};
      r.resType = cudaResourceTypeMipmappedArray;
      r.res.mipmap.mipmap = mips;
      cudaTextureDesc t = {};
      t.addressMode[0] = t.addressMode[1] = cudaAddressModeClamp;
      t.filterMode = t.mipmapFilterMode = cudaFilterModeLinear;
      t.readMode = read;
      t.sRGB = rooted;
      t.normalizedCoords = 1;
      t.maxMipmapLevelClamp = float(levels - 1);
      cudaTextureObject_t made = 0;
      ok(cudaCreateTextureObject(&made, &r, &t, nullptr));
      return made;
    }
  };
  Layers light, hue[2], albedo, lean, deep;
  unsigned short* raw = nullptr;
  float *work = nullptr, *next = nullptr;
  hull::Packed pack = {};
  static constexpr int WIDE = 3072;  // pixels a side

  void prepare() {
    atlas.pixels = float(WIDE);
    const int kept = WIDE;
    const size_t n = size_t(kept) * kept;
    raw = reserve<unsigned short>(hull::FULL * n + hull::SMALL * (n / 4)), work = reserve<float>(n * hull::CHANNELS), next = reserve<float>(n / 4 * hull::CHANNELS);
    pack = {reserve<ushort4>(n), {reserve<uchar4>(n), reserve<uchar4>(n)}, reserve<uchar4>(n), reserve<char2>(n), reserve<unsigned short>(n)};
    const auto asIs = cudaReadModeElementType, scaled = cudaReadModeNormalizedFloat;
    bytes = light.make(kept, cudaCreateChannelDescHalf4(), asIs) + albedo.make(kept, cudaCreateChannelDesc<uchar4>(), scaled, true) +
            lean.make(kept, cudaCreateChannelDesc<char2>(), scaled) + deep.make(kept, cudaCreateChannelDescHalf(), asIs);
    for (Layers& h : hue) bytes += h.make(kept / 2, cudaCreateChannelDesc<uchar4>(), scaled);
  }
  void side(const std::vector<unsigned short>& all, int k) {
    send(raw, all.data(), all.size());
    RUN(size_t(WIDE) * WIDE, hull::kKeep, raw, work, WIDE);
    float *now = work, *then = next;
    for (int level = 0; level < light.levels; level++) {
      const int w = WIDE >> level;
      RUN(size_t(w) * w, hull::kPack, now, pack, w);
      light.put(k, level, pack.light), albedo.put(k, level, pack.albedo), lean.put(k, level, pack.lean), deep.put(k, level, pack.deep);
      for (int i = 0; i < 2; i++) hue[i].put(k, level - 1, pack.hue[i]);
      RUN(size_t(w / 2) * (w / 2), hull::kHalve, now, then, w);
      std::swap(now, then);
    }
  }
};
