// relief.h - how a ray meets the hull: where that is still whole, its smooth shape; and beside the holes and wherever it has come apart its pieces, as solid plates that stand
// up, fly and throw shadows on each other. All of these are kept as a map (Relief) that is made anew for every picture.
#pragma once
#include "plates.h"

// How far the hull goes down right beside a place, as it was built, km. The walls of the trench are higher than a piece is thick, and they belong to it, or one could look through below its rim
DV float wallAt(float3 way, float3 east, float built) {
  constexpr float BESIDE = .1f, LEAST = .15f, MORE = .1f;  // km; less than that is no wall; so much further, to be sure
  float lowest = built;
  for (int n = 0; n < 4; n++) {
    float3 any;
    lowest = fminf(lowest, hullShape(normalize(way + (n & 1 ? east : cross(way, east)) * ((n & 2 ? BESIDE : -BESIDE) / bp::RK)), any));
  }
  return built - lowest > LEAST ? built - lowest + MORE : 0;
}
__global__ void kRelief(Scenery e, float pixel) {  // pixel: km that one is wide
  const int i = blockIdx.x * blockDim.x + threadIdx.x, layer = i / (RELIEF_U * RELIEF_V), x = i % RELIEF_U, y = i / RELIEF_U % RELIEF_V;
  if (layer >= LAYERS) return;
  const float3 way = wayAt((x + .5f) / RELIEF_U, (y + .5f) / RELIEF_V);
  Plate h;
  const float built = hullShape(way, h.n), moved = hullAt(e.v, way).x;
  h.was = way * built;
  float4& q = e.relief.at[i];
  q = make_float4(0, 0, 0, 0);
  if (!holds(e, h, layer, pixel)) return;
  if (!h.loose && layer) return;
  constexpr float STEEP = .3f;  // where the hull itself is steeper than that, as on the walls of the trench, the map cannot follow it
  const float3 east = normalize(f3(-way.y, way.x, 1e-6f)), rises = h.rises - h.n / fmaxf(dot(h.n, way), STEEP);
  q = make_float4((built + moved * layerMoves(layer, h.late) + h.high) * (h.loose ? 1 : -1), dot(rises, east), dot(rises, cross(way, east)), fmaxf(h.thick, wallAt(way, east, built)));
}
// Each place on the map is a small flat piece of its plate, or the slope of a plate would be a stair, and one would see the sides of its steps. How wide such a place is, km
HD float2 wideOf(float3 way, float r) { return make_float2(2 * M_PIf * r * sqrtf(fmaxf(1 - way.z * way.z, 0)) / RELIEF_U, M_PIf * r / RELIEF_V); }
__global__ void kTall(Relief r) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x, U = RELIEF_U / TALL, V = RELIEF_V / TALL, x = i % U, y = i / U;
  if (y >= V) return;
  float2 o = make_float2(0, 1e9f);
  const float2 each = wideOf(wayAt((x + .5f) / U, (y + .5f) / V), bp::RK);
  const int wide = min(int(1 / fmaxf(sinf((y + .5f) / V * M_PIf), .02f)) + 1, U / 2 - 1);  // near the poles they are narrow
  for (int b = max(y - 1, 0) * TALL; b < min(y + 2, V) * TALL; b++)
    for (int a = (x - wide) * TALL; a < (x + wide + 1) * TALL; a++)
      for (int l = 0; l < LAYERS; l++)
        if (const float4 h = r.at[size_t(l * RELIEF_V + b) * RELIEF_U + ((a % RELIEF_U) + RELIEF_U) % RELIEF_U]; h.x > 0) {
          const float rises = .5f * (fabsf(h.y) * each.x + fabsf(h.z) * each.y);
          o.x = fmaxf(o.x, h.x + rises), o.y = fminf(o.y, h.x - rises);
        }
  r.tall[i] = o.x > 0 ? o : make_float2(0, 0);
}

struct Found {  // a loose piece on the way
  float s;      // km along the ray; < 0: none
  int layer;
  float deep;   // see Plate
};
// The map does not know quite how high a piece lies, and between two of its places there is a small step. What a ray meets so close below the outside of a piece is its outside, or
// wherever it only grazes one there would be a line for every step. km
constexpr float ROUGH = .16f;
// The first one from s = from to s = until; least: km that a step is long at least; into: only what lies so many km below the outside of a piece counts; whole: what is still whole
// counts, too, for a ray that has passed over the border of a piece must not get below that
DV Found findLoose(const Relief& q, float3 o, float3 d, float from, float until, float least, float into = 0, bool whole = false) {
  Found f = {-1, 0, 0};
  const float close = -dot(o, d);
  const float3 past = o + d * close;  // where it comes closest to the middle; from far away the difference of two squares would be nothing but rounding
  const float miss2 = dot(past, past);
  if (q.highest <= 0 || miss2 >= q.highest * q.highest) return f;
  const float half = sqrtf(q.highest * q.highest - miss2);
  const float SAFE = 2 * M_PIf * bp::RK / RELIEF_U * TALL;  // km: so far to all sides Relief::tall knows
  until = fminf(until, close + half);
  float s = fmaxf(from, close - half);
  for (int k = 0; k < 500 && s < until; k++) {
    const float3 p = o + d * s;
    const float r = length(p);
    if (r < q.lowest - THICK && s > close) return f;
    const float3 way = p / r;
    const float2 w = wayOf(way), each = wideOf(way, r);
    const int x = min(max(int(w.x * RELIEF_U), 0), RELIEF_U - 1), y = min(max(int(w.y * RELIEF_V), 0), RELIEF_V - 1);
    const float2 tall = q.tall[y / TALL * (RELIEF_U / TALL) + x / TALL];
    const float free = tall.x <= 0 ? SAFE : fmaxf(r - tall.x, tall.y - THICK - r);
    if (free > least) {
      s += fminf(free, SAFE);
      continue;
    }
    const float3 east = normalize(f3(-way.y, way.x, 1e-6f)), north = cross(way, east);
    const float toEast = (w.x * RELIEF_U - x - .5f) * each.x, toNorth = (w.y * RELIEF_V - y - .5f) * each.y;  // km from the middle of that place
    float nearest = 1e9f;
    for (int l = 0; l < LAYERS; l++) {
      float4 h = q.at[size_t(l * RELIEF_V + y) * RELIEF_U + x];
      if (h.x == 0 || (h.x < 0 && !whole)) continue;
      h.x = fabsf(h.x);
      const float above = r - h.x - h.y * toEast - h.z * toNorth, gets = dot(d, way) - h.y * dot(d, east) - h.z * dot(d, north);  // km above its outside; how that changes with every km of the way
      const float was = above - gets * least;                                                                                    // and what it was a step ago
      if ((above < -h.w && was <= 0) || (above >= -into && was >= -h.w)) continue;  // still below it, or above; or it has left it again
      const bool enters = was > 0, rises = was < -h.w;                              // it has come through its outside, or through its back; else through its edge
      const float back = enters ? above / gets : rises ? (above + h.w) / gets : 0;  // km: so far ago
      if (-back < nearest) nearest = -back, f = {s - back, l, rises ? h.w : enters || above > -ROUGH ? 0 : -above};
    }
    if (f.s >= 0) return f;
    s += least;
  }
  return f;
}
// Which way the broken edge of a piece faces that a ray meets at p: to where close by there is nothing of its layer, or only what lies deeper; streams: see Plate
DV float3 edgeFaces(const Relief& q, int layer, float3 p, float3 d, float& streams) {
  constexpr int WAYS = 12;
  constexpr float NEAR = .3f, HOLE = 3;  // km; so many of these ways have to end in a hole until all that streams through it gets here
  const float r = length(p);
  const float3 way = p / r, east = normalize(f3(-way.y, way.x, 1e-6f)), north = cross(way, east);
  const float2 w = wayOf(way), each = wideOf(way, r);
  float3 open = f3(0);
  int holes = 0;
  for (int n = 0; n < WAYS; n++) {
    const float a = cosf(2 * M_PIf * n / WAYS), b = sinf(2 * M_PIf * n / WAYS);
    const int x = int(floorf(w.x * RELIEF_U + a * NEAR / each.x)), y = min(max(int(floorf(w.y * RELIEF_V + b * NEAR / each.y)), 0), RELIEF_V - 1);
    const auto high = [&](int l) { return fabsf(q.at[size_t(l * RELIEF_V + y) * RELIEF_U + ((x % RELIEF_U) + RELIEF_U) % RELIEF_U].x); };
    if (high(layer) < r) open += east * a + north * b;
    bool any = false;
    for (int l = 0; l < LAYERS; l++) any |= high(l) != 0;
    holes += !any;
  }
  streams = fminf(holes / HOLE, 1);
  if (length(open) < .5f) open = way * dot(d, way) - d;  // it is all around, or nowhere: then to whoever looks at it
  return normalize(normalize(open) + way * .2f);
}
// What share of the light from the direction `to` gets to p past the loose pieces: all or nothing. Without some room every piece would throw a shadow on itself wherever the light just
// grazes it, in black dots
DV float pastLoose(const Relief& q, float3 p, float3 to) {
  constexpr float REACHES = 14, OFF = .3f, ROOM = ROUGH;  // km
  return q.highest > 0 && findLoose(q, p, to, OFF, REACHES, .22f, ROOM).s >= 0 ? 0.f : 1.f;
}

// What a ray meets `deep` km below the outside of a piece need not be its broken edge: the trench and the dish have walls of their own. There the hull goes down that far as it was built, too
DV bool ownWall(float3 p, float3 d, float deep) {
  constexpr float BEFORE = .5f;  // km: so far to the side that the ray comes from
  const float3 way = normalize(p), aside = d - way * dot(d, way);
  float3 n;
  return hullShape(way, n) - hullShape(normalize(p - normalize(aside) * BEFORE), n) > deep;
}
// Where a ray meets the smooth shape of the hull as it was built, but moved outwards by what the calculation says
DV Plate meetsWhole(const Views& v, float3 o, float3 d) {
  Plate h = {-1};
  const float close = -dot(o, d), R = v.fine.half;
  const float3 past = o + d * close;  // where it comes closest to the middle. The way is counted from there: from an eye far away the numbers would be too large for small steps
  const float miss = length(past);
  if (close < 0 || miss >= R) return h;
  float s = fmaxf(-sqrtf(R * R - miss * miss), -close);
  for (int k = 0; k < 160 && s < 30; k++) {
    const float3 p = past + d * s;
    const float r = length(p);
    if (r < 55) return h;
    const float3 way = p / r;
    float3 n;
    h.was = p - way * hullAt(v, way).x;
    const float out = -bp::inside(h.was, n);
    if (out < .004f) return h.s = close + s, h.n = -n, h;
    s += fmaxf(.75f * out, .01f);
  }
  return h;
}
// The hull along a ray; pixel: how wide one is with every km of the way
DV Plate meets(const Scenery& e, float3 o, float3 d, float pixel) {
  Plate h = meetsWhole(e.v, o, d);
  if (h.s >= 0) {  // it is the map that says what is whole: where a ray thought otherwise it would slip through between the two, and all that has torn would have an outline of dots
    if (e.relief.at[placeOf(normalize(h.was), RELIEF_U, RELIEF_V)].x < 0) asBuilt(e, h);
    else if (!holds(e, h, 0, pixel * h.s) || h.loose) h.s = -1;
  }
  const Found f = findLoose(e.relief, o, d, 0, h.s < 0 ? 1e9f : h.s, fmaxf(.12f, .5f * pixel * (length(o) - bp::RK)), 0, h.s < 0);
  if (f.s < 0) return h;
  const float3 way = normalize(o + d * f.s);
  Plate q;
  q.was = way * hullShape(way, q.n);
  holds(e, q, f.layer, pixel * f.s);
  const float3 p = o + d * f.s;
  if ((q.deep = f.deep > 0 && !ownWall(p, d, f.deep) ? f.deep : 0) > 0) q.faces = edgeFaces(e.relief, f.layer, p, d, q.streams);
  return q.s = f.s, q.loose = true, q;
}
DV float3 lightOf(const Scenery& e, const Plate& h, float3 p, float3 d, float km, const Luck& luck) {  // cd/m2; km: how wide a pixel is there
  const auto past = [&](float3 to) { return pastLoose(e.relief, p, to); };
  return h.deep > 0 ? edgeLight(e, h, p, d, km, luck, past) : hullLight(e, h, p, d, km, luck, past);
}
