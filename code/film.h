// film.h - the blast as the film's camera sees it. scene.h would draw the calculation roughly; this draws the same calculation as finely as the bits it is
// followed by allow (wedge.h), with the hull of the film itself in pieces (plates.h, relief.h) and the frozen air around it (mist.h).
//   What is drawn by hand here: the pattern of seams and pieces, how the pieces turn, and which part of the station was light and which was heavy. Where, when and how
// far the hull opens, where gas is, how hot it is and how it shines comes from the calculation.
#pragma once
#include "wedge.h"

struct Ray {
  float3 o, d;
  float x, y;   // the pixel that it goes through
  float a;      // how far one gets along the camera's axis with every km of it
  float pixel;  // how wide one is with every km
  float later;  // s: so much after the middle of the time that the shutter is open
  Luck luck;
};
DV Ray rayOf(const Wedge& w, int x, int y, int n) {  // the n-th of those that make up a pixel, picked as the film's own path tracer does it
  Samp S{uint32_t(n), hash3(x, y, 13)};
  const float2 g = gauss2(S.next()) * .46f, u = S.next(), more = S.next();
  const CamPose c = poseIn(w, u.x);
  const float px = x + .5f + g.x, py = y + .5f + g.y, tanv = c.tanv;
  const float3 way = c.f + c.r * ((px / w.w * 2 - 1) * tanv * w.w / w.h) + c.u * ((1 - py / w.h * 2) * tanv);
  const float a = 1 / length(way);
  return {c.p, way * a, px, py, a, 2 * tanv / w.h, (u.x - .5f) * w.lasts, {n, more.x, more.y}};
}
// All light that comes to the camera along one ray, cd/m2; clear: how much of what lies behind everything can still be seen; outside: how much of the light comes from the outside of
// the hull; hit: what it meets
DV float3 seen(const Scenery& e, const Wedge& w, const Ray& ray, float& clear, float& outside, Plate& hit) {
  const auto [o, d, x, y, a, pixel, later, luck] = ray;
  hit = meets(e, o, d, pixel);
  const bool closed = hit.s >= 0 && !hit.loose;  // what glows right behind a closed hull must not shine through it
  const float4 before = closed && e.skin.shut ? make_float4(0, 0, 0, 1) : throughTo(w, x, y, hit.s >= 0 ? hit.s * a : 1e9f, closed);
  float3 L = f3(before.x, before.y, before.z);
  clear = before.w, outside = 0;
  if (hit.s < 0 || clear <= .003f) return L;
  const float3 hull = lightOf(e, hit, o + d * hit.s, d, pixel * hit.s, luck) * (clear * (1 - hit.chink));
  L += hull;
  if (hit.chink > 1e-4f) {  // and what shines through the gap beside it. That is deeper than wide, so that from the side one mostly sees its walls: this is the mean over all ways it can run
    const float4 all = throughTo(w, x, y, (hit.s + 40) * a);
    const float c = fmaxf(fabsf(dot(hit.n, d)), .05f), steep = hit.thick * sqrtf(fmaxf(1 - c * c, 0)) / (c * hit.gap);  // straight from above c can come out a hair larger than 1
    L += f3(all.x - before.x, all.y - before.y, all.z - before.z) * (hit.chink * powf(1 + steep, -1.5f));
  }
  if (hit.deep <= 0 && !fromBehind(hit, d)) outside = lum(hull);
  return clear = 0, L;
}
DV Scenery later(Scenery e, float s) { return e.k.t += s, e.skin.t += s, e; }  // the hull tears on while the shutter is open
__global__ void kFilm(Scenery e, Wedge w, int first, int samples, float4* out, float* outsides) {  // adds up; the last number: how much of the sky can be seen; outsides: see `seen`
  const int i = blockIdx.x * blockDim.x + threadIdx.x, x = i % w.w, y = i / w.w;
  if (y >= w.h) return;
  float4 sum = first ? out[i] : make_float4(0, 0, 0, 0);
  float hull = first ? outsides[i] : 0;
  for (int n = first; n < first + samples; n++) {
    const Ray ray = rayOf(w, x, y, n);
    float clear, outside;
    Plate hit;
    const float3 L = seen(later(e, ray.later), w, ray, clear, outside, hit);
    sum += make_float4(L.x, L.y, L.z, clear), hull += outside;
  }
  out[i] = sum, outsides[i] = hull;
}
