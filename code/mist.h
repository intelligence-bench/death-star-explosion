// mist.h - the station's own air, that freezes as it rushes out of the seams.
#pragma once
#include "veil.h"

struct Fog {
  float stops, above;  // 1/km; and how much of it lies further out: both as if it were even
  float uneven, edge;  // so much more or less of it there is here; km above the hull that the first of it has come
  float out;           // km above the hull
  float open;          // see Skin::front
};
// How unevenly it lies `out` km above the hull, 1 on average: at first in curtains over the seams it comes from (the large ones tear first), further up all of
// it flows into one. Nothing holds it up out there, so it keeps going straight ahead: in long, soft streams, without billows. late: s since it began
DV float curtains(cudaTextureObject_t grain, float3 was, float out, float late) {
  const float4 a = grainAt(grain, was / 5.2f), b = grainAt(grain, was / 1.7f + f3(out * .04f)), c = grainAt(grain, was / .6f + f3(out * .12f));
  const float streams = exp2f(1.2f * a.w + 1.4f * b.w + 1.1f * c.w), merged = smooth(.3f, 3.5f, out);
  const float leaks = 2.6f * smooth(0, .55f, .6f * a.x + .7f * b.x + .4f * c.x);  // along most of a seam doors and bulkheads hold; where they do not it shoots out
  if (merged >= 1) return streams;
  const float wide = .3f + .45f * out + .15f * late;  // it spreads on the way
  // it comes from rooms of all sizes behind the seam, here more and there less: so it does not follow that like a ruler
  const float3 strays = (f3(a.x, a.y, a.z) + f3(b.x, b.y, b.z) * .6f) * (.8f * wide);
  const Shard s = shardAt(grain, was + strays, int(late / .7f));
  const float x = s.edge / wide;
  return streams * (merged + (1 - merged) * leaks * expf(-x * x) / clampf(3.2f * wide / s.size, .25f, 1));
}
// What it lies on: the hull, as if there were no trench along the equator, or that would show through as a line
DV float bedOf(float3 way) {
  const float beside = (bp::EQH + .2f) / bp::RK;
  if (fabsf(way.z) < beside) way = normalize(f3(way.x, way.y, way.z < 0 ? -beside : beside));
  float3 n;
  return hullShape(way, n);
}
DV Fog fogAt(const Scenery& e, float3 x) {
  Fog f = {0, 0, 0, 0, 1e9f, 0};
  const float r = length(x);
  const float3 way = x / r;
  const float2 front = frontAt(e.skin, way);
  if (front.x <= 0) return f;
  const float moved = hullAt(e.v, way).x, shape = bedOf(way);
  const float3 was = way * shape;
  // it does not come out of all rooms as fast: so many km further or less far, but in no thin spikes
  const cudaTextureObject_t grain = e.veil.grain;
  const auto more = [&](float wide, float shift) { return grainAt(grain, was / wide + f3(shift)).w * fminf(.6f * front.x, .5f * wide); };
  f.out = r - shape - moved, f.edge = fmaxf(front.x + more(9, 2.2f) + more(3.2f, 5.1f) + more(1.1f, 8.3f), .02f);
  // by the time that the hull is out so far the hot gas behind it has caught up with the air: not everywhere at once
  const float gone = smooth(15, 5, moved + 5 * grainAt(grain, was / 12 + f3(6.4f)).w + 3 * grainAt(grain, was / 4 + f3(1.9f)).w);
  if (f.out > f.edge || f.out < -.5f || gone <= 0) return f;
  const float2 ice = puff(e.air.fast, f.edge / e.air.fast, f.out);
  const float covers = e.air.covers / (r * r) * front.y * gone;
  f.open = front.y, f.stops = covers * ice.x, f.above = covers * ice.y, f.uneven = curtains(grain, was, fmaxf(f.out, 0.f), front.x / e.air.fast);
  return f;
}
// Its light, cd/m2 for every 1/km that it stops; stays: share of it that the light of the gas leaves as ice
DV float3 fogLight(const Scenery& e, float3 x, const Fog& f, float& stays) {
  const float3 way = normalize(x);
  const Given g = shedAt(e.shed, way);
  const float up = fmaxf(f.out, 0.f);
  const float4 fire = gridAt(e.veil, x - way * (up + 3 * e.v.fine.cell), 2);  // what glows below shines up through the gaps
  const float3 below = fire.w > 0 ? f3(fire.x, fire.y, fire.z) * (M_PIf * f.open / (fire.w * e.veil.unit)) : f3(0);
  stays = iceLeft(shedAt(e.warm, way).lux.y + iceHeat(below), .3f + up / e.air.fast);
  if (stays <= 1e-3f) return f3(0);
  float dim = 0;  // on the way to the sun; fog throws light mostly ahead, so that it takes some seven times as much of it to be thick
  for (float s = .2f, last = 0; s < 8 && dim < 40; last = s, s *= 2.3f) {
    const Fog q = fogAt(e, x + e.k.sun * s);
    dim += q.stops * q.uneven * (s - last);
  }
  const float direct = .8f * expf(-.4f * dim) + .2f * expf(-.03f * dim);
  const float3 from = g.lux * (.35f + .65f * expf(-.05f * f.above));
  return (e.k.lux * (sunAt(e.v, x + e.k.sun * widthAt(e.v.rough, x)) * direct + .004f) + from) * (.8f / M_PIf);
}
