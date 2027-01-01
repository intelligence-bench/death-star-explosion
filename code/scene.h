// scene.h - rough pictures of the blast as a camera far away would see it: every cell with the light it stops and gives off (looks.h), the hull with the
// cracks between its pieces, the light of the hot gas and of the sun on everything else. The grid follows the matter only so far; what has left it
// flies on in straight lines, as parcels.
//   What is drawn by hand here: only the pattern of cracks and pieces, whose sizes come from pieces.h. Where, when and how far they open, and where
// gas is and how hot, comes from the calculation.
#pragma once
#include "burst.h"
#include "looks.h"

struct Eye {
  float3 p, r, u, f;  // where it stands, km; to the right, up, ahead
  float tanv;         // half the height of the picture, one km ahead
};
struct Cube {  // even cells around the middle
  int n;
  float cell, half;  // km
};
// Cells around the middle that get wider and wider outwards, and alike in all directions: were they stretched along each side for itself, those on the axes
// would be long and narrow, and light would find its way out along them. x, a share of the way from the middle to a side, lies half * sinh(widens * x) /
// sinh(widens) km from the middle. What is further out than `half` does not count
struct Box {
  int n;
  float half, widens, sinh;  // km
};
inline Box boxOf(int n, float half, float middle) {  // middle: km that a cell in the middle is wide (at most)
  float a = .02f, b = 30;
  for (int i = 0; i < 60; i++) {
    const float w = .5f * (a + b);
    (2 * w * half / (sinhf(w) * n) > middle ? a : b) = w;
  }
  return {n, half, a, sinhf(a)};
}
HD float smallest(const Box& b) { return b.widens * b.half / b.sinh; }  // km for a share of 1, if all cells were as small as those in the middle
HD float3 sideOf(const Box& b, float x, float y, float z) {              // km: where the cell with these numbers begins
  const float3 u = f3(x, y, z) * (2.f / b.n) - f3(1);
  const float share = length(u);
  return u * (share > 1e-3f ? b.half / b.sinh * sinhf(b.widens * share) / share : smallest(b));
}
HD float sharesAt(const Box& b, float r) {  // 1/km: how many shares go into one km on the way from the middle to a place r km from it
  return r * b.sinh > 1e-3f * b.half ? asinhf(r * b.sinh / b.half) / (b.widens * r) : 1 / smallest(b);
}
HD float3 cellOf(const Box& b, float3 p) { return (p * sharesAt(b, length(p)) + f3(1)) * (.5f * b.n); }  // the number of the cell at p, and how far into it
HD float lengthAt(const Box& b, float r) { return 2 * smallest(b) / b.n * sqrtf(1 + (r * b.sinh / b.half) * (r * b.sinh / b.half)); }  // km, outwards
HD float roomAt(const Box& b, float3 p) {  // km3 of the cell at p
  const float r = length(p), across = 2 / (b.n * sharesAt(b, r));
  return lengthAt(b, r) * across * across;
}
HD float widthAt(const Box& b, float3 p) { return cbrtf(roomAt(b, p)); }
HD float2 through(const Box& b, float3 o, float3 d) {  // from where to where on its way a ray is within reach of what counts, km; none of it if the first is larger
  const float big = b.half - 1.5f * lengthAt(b, b.half), close = -dot(o, d), miss = dot(o, o) - close * close, in = sqrtf(fmaxf(big * big - miss, 0));
  return make_float2(fmaxf(close - in, 0), miss < big * big ? close + in : -1);
}
HD float3 middleOf(const Box& b, int i) { return sideOf(b, i % b.n + .5f, i / b.n % b.n + .5f, i / b.n / b.n + .5f); }
// what light meets in a place. The last five are weighed with what they belong to, so that one may look between cells
struct Spot {
  float white, smoke, lumps;  // kg/m3 of white hot gas; 1000 kg/m3 of what is smoke unless light turns it to vapour; kg/m3 of wreck
  float spray, haze;          // 1/km: how strongly spray, and that smoke, stop light
  float seems, dull;          // K: how hot the white gas seems; and the smoke and the spray
  float warm, tight, born;    // of the wreck: K; kg/m3 it was once pressed to; km from the middle where it was built
};
constexpr int SPOT = 10;
struct Views {  // memory on the card
  Cube fine;               // the grid itself
  Box far, rough;          // for what has left it; for the light that things throw on each other
  Spot *spot, *away;       // of the cells of the grid (in bricks, as there), and further out
  float4* stops;           // rough: 1/km, what gas and spray stop there whatever happens, and what wreck does; Spot::haze; Spot::smoke
  float2* dim;             // rough: 1/km, all that stops light there; and the same without the closed part of the station, whose shadow pastBall gives
  float4 *white, *dull;    // rough: light of hot gas, and of smoke and spray (cd/m2 as red, green, blue); 1/km, how strongly each stops light
  float4* gets;            // rough: light that comes there, lux
  float3* holds;           // rough: kg/m3 of white hot gas; MW that leave a m2 of its outside; and of that of smoke and spray
  float* loses;            // rough: MJ that a kg of white hot gas loses every second by shining
  float3* from;            // the direction that light comes from, on average
  float* sun;              // share of the sun's light that gets there (cells twice as fine)
  float4* hull;            // for every direction: km that the hull has moved outwards; share of it still there; when it opened, s; its speed, km/s
  float2* vents;           // for every direction, on a coarser map, and further and further out: the mist from all that is open on that side (ventsAt)
  float misty;             // km above the hull that the first of it has got
  int parcels;
};
constexpr int WAY_U = 256, WAY_V = 128;     // directions of the map of the hull
HD float2 wayOf(float3 d) {              // place of a direction on the map, 0..1
  return make_float2(atan2f(d.y, d.x) / 6.2831853f + .5f, asinf(clampf(d.z, -1, 1)) / 3.1415927f + .5f);
}
HD float3 wayAt(float u, float v) {
  const float a = (u - .5f) * 6.2831853f, b = (v - .5f) * 3.1415927f;
  return f3(cosf(b) * cosf(a), cosf(b) * sinf(a), sinf(b));
}

// ---- every cell
// flows, lumps: kg/m3 of what flows and of wreck
DV Spot spotOf(const Looks& k, float flows, const Birth& b, float lumps, float warm, float tight, float born) {
  Spot s = {};
  if (flows > 0) {
    const float white = whiteness(k, b), gas = boiled(b.heat), rest = (1 - white) * flows * 1000;
    const Dull d = dullOf(k, b, flows);
    s.white = white * flows, s.seems = s.white > 0 ? seems(k, b, flows) * s.white : 0.f;
    s.smoke = gas * rest, s.haze = d.covers * s.smoke, s.spray = (gas > .02f ? k.spray : .001f) * (1 - gas) * rest, s.dull = d.seems * (s.haze + s.spray);
  }
  s.lumps = lumps, s.warm = warm * lumps, s.tight = tight * lumps, s.born = born * lumps;
  return s;
}
DV float hotOf(const Spot& s) { return s.white > 0 ? s.seems / s.white : 0.f; }                            // K, its white gas
DV float dullOf(const Spot& s) { return s.haze + s.spray > 0 ? s.dull / (s.haze + s.spray) : 0.f; }         // K, its smoke and spray
DV float whiteStops(const Looks& k, const Spot& s) { return s.white > 0 ? 1000 * s.white * whiteStops(k, s.white, hotOf(s)) : 0.f; }  // 1/km, by its white gas
struct Holds {  // what a cell holds, sorted
  float flows, lumps;  // kg/m3
  float dense;         // kg/m3 of what flows, in the room that it has
  float3 v;            // km/s
  Birth birth;
  float warm, tight, born;
};
DV Holds holdsOf(const Grid& g, const Steel& s, const Looks& k, uint32_t i, float3 p) {
  Holds o = {};
  const float r = g.rho[i];
  if (r <= 0) return o;
  o.v = toStation(f3(g.mx[i], g.my[i], g.mz[i])) / r;
  const float heat = heatOf(r, g.all[i], .5f * r * dot(o.v, o.v), g.heat[i]), flows = unpack(g.tag[FLOWS][i]),
              hot = hotOf(flows, g.hot[i], g.heat[i], heat);
  o.flows = flows * r, o.lumps = (1 - flows) * r;
  if (flows > 0) {
    const Flowing f = flowing(r, flows, hot / r);
    const Push q = pushOf(s, r, heat / r, flows, hot / r, Built{});
    o.dense = f.rho, o.birth = birthOf(k, f.e, q.p * q.gas, f.rho, length(o.v), 
        fmaxf(heatFrom(unpack(g.tag[HOTTEST][i]) / flows), k.fresh * unpack(g.tag[REACTOR][i])), length(p) - bp::RK);
  }
  if (flows < 1) o.warm = patch(s.T, Steel::NR, rowOf(r), colOf((heat - hot) / o.lumps)).v;
  o.tight = fminf(o.lumps / fmaxf(g.fill[i], 1e-9f), 7850), o.born = unpack(g.tag[BORN][i]) * bp::RK;
  return o;
}
__global__ void kSpots(Grid g, Steel s, Looks k, Spot* out) {
  const Line line = myLine(g.G, 2);
  for (int z = 0; z < g.G; z++) {
    const uint32_t i = cellOf(line, z);
    const Holds h = holdsOf(g, s, k, i, placeOf(g, line.a, line.b, z));
    out[i] = spotOf(k, h.flows, h.birth, h.lumps, h.warm, h.tight, h.born);
  }
}
// Further out the cells are so coarse that one would see them: there the places looked up are shaken a little, by a pattern that flies along with the gas.
// Takes and gives places counted in cells
DV float3 shaken(const Box& b, float3 p, float t) {
  const float3 q = cellOf(b, p * (100 / fmaxf(t, .01f)));  // where it will be, or was, after 100 s: matter that flies freely keeps that
  const auto n = [&](float wide, float o) {
    const float3 a = q / wide + f3(o);
    return f3(vnoise(a), vnoise(a + f3(31.7f, 5.3f, 11.9f)), vnoise(a + f3(77.3f, 41.1f, 23.7f))) - f3(.5f);
  };
  return cellOf(b, p) + n(3.1f, 3.3f) * 1.6f + n(1.3f, 9.1f) * .7f;
}
template <class At> DV Spot between(int n, float3 q, At at) {  // smoothly between eight cells; q: place, in cells from the first one's middle
  const int x = int(floorf(q.x)), y = int(floorf(q.y)), z = int(floorf(q.z));
  Spot o = {};
  if (x < 0 || y < 0 || z < 0 || x >= n - 1 || y >= n - 1 || z >= n - 1) return o;
  const float3 f = q - f3(float(x), float(y), float(z));
  float* sum = (float*)&o;
  for (int c = 0; c < 8; c++) {
    const float w = (c & 1 ? f.x : 1 - f.x) * (c & 2 ? f.y : 1 - f.y) * (c & 4 ? f.z : 1 - f.z);
    const float* v = (const float*)&at(x + (c & 1), y + (c >> 1 & 1), z + (c >> 2));
#pragma unroll
    for (int i = 0; i < SPOT; i++) sum[i] += w * v[i];
  }
  return o;
}
HD float furthest(float3 p) { return fmaxf(fabsf(p.x), fmaxf(fabsf(p.y), fabsf(p.z))); }
DV bool within(const Views& v, float3 p) { return length(p) < v.fine.half - 1.5f * v.fine.cell; }  // the grid, as far as it is used: a ball, for its sides would show
DV Spot spotInside(const Views& v, float3 p) {
  return between(v.fine.n, (toGrid(p) + f3(v.fine.half)) / v.fine.cell - f3(.5f), [&](int x, int y, int z) -> const Spot& { return v.spot[cellAt(v.fine.n, x, y, z)]; });
}
DV Spot spotAway(const Views& v, float3 cell) {
  return between(v.far.n, cell - f3(.5f), [&](int x, int y, int z) -> const Spot& { return v.away[(size_t(z) * v.far.n + y) * v.far.n + x]; });
}
DV Spot spotAt(const Views& v, float3 p) { return within(v, p) ? spotInside(v, p) : spotAway(v, cellOf(v.far, p)); }
HD float seam(const Views& v) { return fmaxf(3 * lengthAt(v.far, v.fine.half), .4f * (v.fine.half - 145)); }  // km: over which the grid changes softly into what lies outside
DV Spot spotSeen(const Views& v, float3 p, float t) {
  if (!within(v, p)) return spotAway(v, shaken(v.far, p, t));
  Spot s = spotInside(v, p);
  const float in = (v.fine.half - 1.5f * v.fine.cell - length(p)) / seam(v);
  if (in < 1) {
    const Spot o = spotAway(v, shaken(v.far, p, t));
#pragma unroll
    for (int i = 0; i < SPOT; i++) ((float*)&s)[i] = ((const float*)&s)[i] * in + ((const float*)&o)[i] * (1 - in);
  }
  return s;
}

// ---- what leaves the grid: parcels, noted down on a cube just inside its sides, one for every patch of it and every moment
struct Parcel {
  float3 p, v;       // km, km/s
  float3 along[4];   // km/s by which its sides fly away from its middle: half of how much faster the four patches beside it are
  float3 behind;     // km/s by which what comes last is faster than what comes first. It is slower, as a rule: so all of it gets longer on its way
  float gas, lumps;  // 1e9 kg
  Birth birth;       // of the gas; its age and the heat it still has are reckoned anew
  float rho;         // kg/m3 that the gas had then
  float t, every;    // s: when that was; and how long a stretch of time it stands for
  float warm;        // K of the lumps
  float shone;       // MJ/kg that the gas has lost by shining, reckoned as if it had done so right there: what is left of it thins out with the rest
};
// The patches: ACROSS x ACROSS on each of the six faces of a cube, all about as large as seen from the middle
constexpr int ACROSS = 74, PATCHES = 6 * ACROSS * ACROSS;
constexpr float QUARTER = .7853982f;  // half the angle that a face covers
HD float3 along(int axis, float a, float b, float c) { return axis == 0 ? f3(a, b, c) : axis == 1 ? f3(c, a, b) : f3(b, c, a); }  // a: along this axis
HD int axisOf(float3 p) {  // that of the face of the cube that p lies on
  const float x = fabsf(p.x), y = fabsf(p.y), z = fabsf(p.z);
  return x >= y && x >= z ? 0 : y >= z ? 1 : 2;
}
HD float3 onCube(int i, float a, float b) {  // a place in patch number i, on a cube that reaches 1 km from the middle; a, b: 0..1
  const int face = i / (ACROSS * ACROSS), n = i % (ACROSS * ACROSS);
  return along(face / 2, face % 2 ? 1.f : -1.f, tanf(((n % ACROSS + a) * 2 / ACROSS - 1) * QUARTER), tanf(((n / ACROSS + b) * 2 / ACROSS - 1) * QUARTER));
}
HD void patchAt(float3 p, float3 side[2]) {  // the sides of the patch around p, on the cube that p lies on
  const int axis = axisOf(p);
  const float up = furthest(p), h = QUARTER / ACROSS;
  const auto wide = [&](float x) { const float a = atanf(x / up); return up * (tanf(a + h) - tanf(a - h)); };
  side[0] = along(axis, 0, wide(axis == 0 ? p.y : axis == 1 ? p.z : p.x), 0), side[1] = along(axis, 0, 0, wide(axis == 0 ? p.z : axis == 1 ? p.x : p.y));
}
HD float sizeOf(float3 p, bool ball) {  // km2 of that patch, or of its share of a ball that p lies on
  float3 side[2];
  patchAt(p, side);
  return length(side[0]) * length(side[1]) * (ball ? furthest(p) / length(p) : 1);
}
// What passes through a cube that reaches so far from the middle, or through a ball; moves: km/s with which that gets wider
__global__ void kParcels(Grid g, Steel s, Looks k, float reach, bool ball, float moves, float t, float dt, Parcel* out) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= PATCHES) return;
  const uint32_t luck = hash3(i, 5, floatBits(t));
  const float3 c = onCube(i, u01(luck), u01(luck * 3u + 1)), p = ball ? normalize(c) * reach : c * reach;
  const int axis = axisOf(c);
  const float3 d = ball ? normalize(c) : along(axis, axis == 0 ? c.x : axis == 1 ? c.y : c.z, 0, 0);  // straight through it
  const auto at = [&](float3 x) {
    const float3 q = toGrid(x) / g.cell + f3(.5f * g.G);
    return cellAt(g.G, int(q.x), int(q.y), int(q.z));
  };
  Parcel o = {};
  const Holds h = holdsOf(g, s, k, at(p), p);
  const float ahead = dot(h.v, d) - moves, through = ahead * dt * sizeOf(p, ball);  // km3
  if (h.flows + h.lumps > 0 && ahead > 0) {
    o.p = p, o.v = h.v, o.t = t, o.every = dt, o.gas = through * h.flows, o.lumps = through * h.lumps, o.birth = h.birth, o.rho = h.dense, o.warm = h.warm;
    float3 side[2];
    patchAt(p, side);
    for (int n = 0; n < 4; n++) {  // so that all of them stay in touch; but none reaches out of a jet to the wreck, or into empty space
      const uint32_t a = at(n % 2 ? p + side[n / 2] : p - side[n / 2]);
      const float3 u = g.rho[a] > 0 ? toStation(f3(g.mx[a], g.my[a], g.mz[a])) / g.rho[a] - h.v : f3(0);
      if (length(u) < .3f * length(h.v)) o.along[n] = u * .5f;
    }
    const float way = length(h.v) * dt, back = fmaxf(way, 2 * g.cell);  // km
    const uint32_t a = at(p - h.v * (back / length(h.v)));
    const float3 u = g.rho[a] > 0 ? toStation(f3(g.mx[a], g.my[a], g.mz[a])) / g.rho[a] - h.v : f3(0);
    if (length(u) < .5f * length(h.v)) o.behind = u * (way / back);
  }
  out[i] = o;
}
// A parcel is spread over all that it stands for, bit by bit: its patch, that has grown on the way, and its way in its stretch of time
struct Spread {
  float3 p, side[4], way;  // its middle; from there to the four sides, as Parcel::along
  float thins;             // how dense it is by now, as a share of what it was
  float luck;
  int bits;
};
constexpr int BITS = 48;  // at most
// Lumps fly on as they are. Gas gets faster: the heat it loses as it thins out goes into its motion. A little more than three quarters of what it has won
// by now count for the way it has come
DV Spread spreadOf(const Parcel& q, float t, const Box& box, bool gas) {
  Spread s = {q.p + q.v * (t - q.t), {}, q.v * q.every - q.behind * (t - q.t), 1, u01(hash3(floatBits(q.p.x), floatBits(q.t), 7)), 0};
  float3 patch[2];
  patchAt(q.p, patch);
  for (int i = 0; i < 4; i++) s.side[i] = patch[i / 2] * (i % 2 ? .5f : -.5f) + q.along[i] * (t - q.t);
  const float a = length(s.side[1] - s.side[0]), b = length(s.side[3] - s.side[2]), grown = length(patch[0]) * length(patch[1]) / fmaxf(a * b, 1e-9f);
  const float longer = fmaxf(length(s.way) / fmaxf(length(q.v) * q.every, 1e-9f), 1);
  const auto thins = [&] {
    const float out = fminf(length(q.p) / length(s.p), 1);
    return fminf(out * out, grown) / longer;
  };
  s.thins = thins();
  if (gas) {
    const float won = q.birth.left - q.shone - thinned(q.birth.left - q.shone, q.rho, q.rho * s.thins), faster = sqrtf(1 + 1.54f * won / fmaxf(dot(q.v, q.v), 1e-6f));
    s.p = q.p + q.v * ((t - q.t) * faster), s.way = s.way * faster, s.thins = thins();
  }
  const float cell = widthAt(box, s.p);
  s.bits = min(BITS, int((1 + length(s.way) / cell) * (1 + a / cell) * (1 + b / cell)));
  return s;
}
// What has become of its gas by the time it is at p
HD Birth later(const Parcel& q, const Spread& s, float3 p) {
  Birth b = q.birth;
  b.age = fmaxf((length(p) - bp::RK) / fmaxf(length(q.v), .05f), .3f), b.left = thinned(b.left - q.shone, q.rho, q.rho * s.thins);
  return b;
}
DV float3 bitOf(const Spread& s, int n) {  // evenly over it (Roberts' sequence)
  const auto at = [&](float a) { const float x = s.luck + n * a; return 2 * (x - floorf(x)) - 1; };
  const float a = at(.8191725f), b = at(.6710436f);
  return s.p + (a < 0 ? s.side[0] * -a : s.side[1] * a) + (b < 0 ? s.side[2] * -b : s.side[3] * b) + s.way * (.5f * at(.5497005f));
}
__global__ void kFly(const Parcel* parcel, int n, Looks k, Box box, float* sum) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  const Parcel& q = parcel[i];
  for (int gas = 0; gas < 2; gas++) {
    if ((gas ? q.gas : q.lumps) <= 0) continue;
    const Spread spread = spreadOf(q, k.t, box, gas);
    for (int c = 0; c < spread.bits; c++) {
      const float3 p = bitOf(spread, c), at = cellOf(box, p) - f3(.5f);
      const int x = int(floorf(at.x)), y = int(floorf(at.y)), z = int(floorf(at.z));
      if (length(p) > box.half || x < 0 || y < 0 || z < 0 || x >= box.n - 1 || y >= box.n - 1 || z >= box.n - 1) continue;
      const float part = 1 / (roomAt(box, p) * spread.bits);
      const Spot s = spotOf(k, gas ? q.gas * part : 0, later(q, spread, p), gas ? 0 : q.lumps * part, q.warm, 3000, 70);  // as if all of it were in one cell
      const float3 f = at - f3(float(x), float(y), float(z));
      for (int j = 0; j < 8; j++) {
        const float w = (j & 1 ? f.x : 1 - f.x) * (j & 2 ? f.y : 1 - f.y) * (j & 4 ? f.z : 1 - f.z);
        float* to = sum + ((size_t(z + (j >> 2)) * box.n + y + (j >> 1 & 1)) * box.n + x + (j & 1)) * SPOT;
#pragma unroll
        for (int m = 0; m < SPOT; m++) atomicAdd(to + m, w * ((const float*)&s)[m]);
      }
    }
  }
}

// ---- the hull, direction by direction: how much of it is there, how far out, how fast
__global__ void kHull(Grid g, float4* out) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= WAY_U * WAY_V) return;
  const float3 d = toGrid(wayAt((i % WAY_U + .5f) / WAY_U, (i / WAY_U + .5f) / WAY_V));
  float mass = 0, where = 0, speed = 0;
  const float step = .4f * g.cell;
  for (float r = 62; r < .49f * g.G * g.cell; r += step) {
    const float3 q = d * (r / g.cell) + f3(.5f * g.G);
    const uint32_t c = cellAt(g.G, int(q.x), int(q.y), int(q.z));
    if (g.rho[c] <= 0) continue;
    const float m = g.rho[c] * (1 - unpack(g.tag[FLOWS][c])) * unpack(g.tag[ARMOUR][c]) * step * r * r;
    mass += m, where += m * r, speed += m * dot(f3(g.mx[c], g.my[c], g.mz[c]), d) / g.rho[c];
  }
  out[i] = mass > 0 ? make_float4(mass, where / mass, speed / mass, 0) : make_float4(0, 0, 0, 0);
}
DV float4 hullAt(const Views& v, float3 d) {
  const float2 w = wayOf(d);
  const auto at = [&](int p, int q) { return v.hull[min(max(q, 0), WAY_V - 1) * WAY_U + ((p % WAY_U) + WAY_U) % WAY_U]; };
  const float x = w.x * WAY_U - .5f, y = clampf(w.y * WAY_V - .5f, 0, WAY_V - 1.001f);
  const int a = int(floorf(x)), b = int(y);
  const float f = x - a, h = y - b;
  float4 all = (at(a, b) * (1 - f) + at(a + 1, b) * f) * (1 - h) + (at(a, b + 1) * (1 - f) + at(a + 1, b + 1) * f) * h;
  // how far out it is so smoothly that its slope has no steps either: light that comes in low over the horizon would show every one of them
  const int c = int(floorf(x + .5f)), e = int(floorf(y + .5f));
  const auto near = [](float s, float* part) { part[0] = .5f * (.5f - s) * (.5f - s), part[1] = .75f - s * s, part[2] = .5f * (.5f + s) * (.5f + s); };  // s: -.5 to .5, from the middle of the nearest
  float across[3], up[3];
  near(x - c, across), near(y - e, up), all.x = 0;
#pragma unroll
  for (int n = 0; n < 9; n++) all.x += at(c + n % 3 - 1, e + n / 3 - 1).x * (across[n % 3] * up[n / 3]);
  return all;
}

// ---- the station's own air and steam, that freezes to white mist as it gets out
struct Air {
  float fast, covers;  // km/s that it runs ahead of the hull; m2/kg of ice
};
// Air that has been rushing out of an open hull for `late` s, where all of it is open: how much ice there is of it `out` km above, kg in 1000 m3, and how much
// further out than that, kg/m2; both times r x r. fire.h: ahead. Air that rushes into empty space gets thinner and thinner to the front
HD float2 puff(float fast, float late, float out) {
  const float edge = fast * late, left = 1 - fmaxf(out, 0.f) / fmaxf(edge, 1e-6f);
  if (late <= 0 || left <= 0 || out < -.3f * edge) return make_float2(0, 0);
  const float ice = 115 * sqrtf(late) * .008f * 6400 * 6 / edge * powf(left, 5);
  return make_float2(ice, ice * edge * left / 6);
}
// What comes out of an open part of the hull spreads to all sides, but no faster than it runs ahead: so there is mist above closed parts, too, where something
// near them has been open for long enough. A map of all directions, and of the way out from the hull to v.misty: finer near the hull
constexpr int VENTS_U = 128, VENTS_V = 64, VENTS_OUT = 32;
__global__ void kVents(Views v, Air air, float t, const int* open, int many) {  // open: which parts of the map of the hull are
  const int i = blockIdx.x * blockDim.x + threadIdx.x, d = i / VENTS_OUT;
  if (i >= VENTS_U * VENTS_V * VENTS_OUT) return;
  const float3 way = wayAt((d % VENTS_U + .5f) / VENTS_U, (d / VENTS_U + .5f) / VENTS_V), p = way * (bp::RK + v.misty * powf(i % VENTS_OUT / (VENTS_OUT - 1.f), 2));
  float2 all = make_float2(0, 0);
  for (int k = 0; k < many; k++) {
    const float3 from = wayAt((open[k] % WAY_U + .5f) / WAY_U, (open[k] / WAY_U + .5f) / WAY_V), to = p - from * bp::RK;
    const float up = dot(to, from), far = length(to), late = t - v.hull[open[k]].z;
    if (up <= 0 || far >= air.fast * late) continue;
    const float area = 2 * M_PIf * M_PIf / (WAY_U * WAY_V) * bp::RK * bp::RK * sqrtf(1 - from.z * from.z);  // km2; all of a wide plain adds up to 1
    const float part = area * up / (fmaxf(far, 1e-3f) * (2 * M_PIf * far * far + area));
    const float2 q = puff(air.fast, late, far);
    all.x += part * q.x, all.y += part * q.y;
  }
  v.vents[i] = all;
}
DV float2 ventsAt(const Views& v, float3 d, float out) {
  const float2 w = wayOf(d);
  const float x = w.x * VENTS_U - .5f, y = clampf(w.y * VENTS_V - .5f, 0, VENTS_V - 1.001f), z = sqrtf(fmaxf(out, 0.f) / fmaxf(v.misty, 1e-6f)) * (VENTS_OUT - 1);
  if (z >= VENTS_OUT - 1) return make_float2(0, 0);
  const int a = int(floorf(x)), b = int(y), c = int(z);
  float2 o = make_float2(0, 0);
  for (int k = 0; k < 8; k++) {
    const float2 q = v.vents[((b + (k >> 1 & 1)) * VENTS_U + (a + (k & 1) + VENTS_U) % VENTS_U) * VENTS_OUT + c + (k >> 2)];
    const float part = (k & 1 ? x - a : 1 - x + a) * (k & 2 ? y - b : 1 - y + b) * (k & 4 ? z - c : 1 - z + c);
    o.x += part * q.x, o.y += part * q.y;
  }
  return o;
}
struct Mist {
  float stops, above;  // 1/km that it stops; and how much of it lies further out, as optical depth
};
// In the direction d, `out` km above the hull, that has opened `late` s ago right there (or not yet: < 0)
DV Mist mistAt(const Views& v, const Air& air, float3 d, float r, float out, float late) {
  const float2 all = ventsAt(v, d, out);
  const float near = 1 - smooth(.5f, 4, out);  // so close above the hull that map is too coarse: there it is what comes out right below
  const float2 here = near > 0 ? puff(air.fast, late, out) : make_float2(0, 0);
  const float ice = fmaxf(here.x * near, all.x), above = fmaxf(here.y * near, all.y);
  if (ice <= 0) return {0, 0};
  // It comes out of many rooms and pushes itself aside on the way: uneven, but not in straight rays like the folds of a fan
  const float3 q = d * 5.f + f3(.02f * out), e = d + (f3(vnoise(q), vnoise(q + f3(7)), vnoise(q + f3(13))) - f3(.5f)) * .1f;
  const float uneven = exp2f(2.5f * (vnoise(e * 7.f + f3(40)) - .5f) + 2.f * (vnoise(e * 19.f + f3(80)) - .5f) + 1.5f * (vnoise(e * 47.f + f3(20)) - .5f));
  const float covers = air.covers * uneven / (r * r);
  return {covers * ice, covers * above};
}
// How much of the light that comes from one side (length of `from`: 1 for a small source, less for a wide one) a bank of fog hands on. A thick one looks
// like a white wall, as bright as its outside is turned to the light, and dark on its night side; thin fog takes light from everywhere. out: the way to
// its outside. Fog throws light mostly ahead, so that it takes some seven times as much of it to be thick
DV float fogTakes(const Mist& m, float3 out, float3 from) {
  const float turned = .5f * (1 - length(from)) + fmaxf(dot(out, from), 0.f), thick = 1 - expf(-.15f * m.above);
  return 1 + (turned - 1) * thick;
}

// ---- pieces: a pattern of cells of all shapes, laid out in the station as it was built
struct Piece {
  uint32_t id;
  float3 seed, next;  // its middle, and that of the one beside it, km
  float edge;         // km to the border between the two
};
DV Piece pieceAt(float3 x, float size) {
  const float3 q = x / size, c = f3(floorf(q.x), floorf(q.y), floorf(q.z));
  Piece o = {0, f3(0), f3(0), 0};
  float best = 1e9f, second = 1e9f;
  for (int k = 0; k < 27; k++) {
    const float3 n = c + f3(float(k % 3 - 1), float(k / 3 % 3 - 1), float(k / 9 - 1));
    const uint32_t h = hash3(uint32_t(int(n.x)), uint32_t(int(n.y)), uint32_t(int(n.z)));
    const float3 s = n + f3(u01(h), u01(h * 3u + 1), u01(h * 7u + 5));
    const float l = dot(q - s, q - s);
    if (l < best) second = best, o.next = o.seed, best = l, o.seed = s, o.id = h;
    else if (l < second) second = l, o.next = s;
  }
  o.edge = fabsf(second - best) / fmaxf(2 * length(o.next - o.seed), 1e-3f) * size;
  o.seed = o.seed * size, o.next = o.next * size;
  return o;
}
// Pieces that were packed without gaps and now lie `wide` times as far apart: is there one at x, and which side of it?
DV bool solidAt(float3 x, float size, float wide, Piece& o) {
  o = pieceAt(x, size);
  if (wide <= 1.0005f) return true;
  const float3 y = o.seed + (x - o.seed) * wide;
  const Piece q = pieceAt(y, size);
  if (q.id != o.id) return false;
  o = q;
  return true;
}

// ---- light from the hot gas on everything else, and shadows
DV float2 dimAt(const Views& v, float3 p) {  // see Views::dim
  const float3 q = cellOf(v.rough, p);
  const int n = v.rough.n, x = int(floorf(q.x)), y = int(floorf(q.y)), z = int(floorf(q.z));
  return x < 0 || y < 0 || z < 0 || x >= n || y >= n || z >= n ? make_float2(0, 0) : v.dim[(z * n + y) * n + x];
}
template <class Add> DV bool around(const Box& b, float3 p, Add add) {  // add(i, share) for each of the eight cells around p; false: p is too far out
  const float3 q = cellOf(b, p) - f3(.5f);
  const int n = b.n, x = int(floorf(q.x)), y = int(floorf(q.y)), z = int(floorf(q.z));
  if (x < 0 || y < 0 || z < 0 || x >= n - 1 || y >= n - 1 || z >= n - 1) return false;
  const float3 f = q - f3(float(x), float(y), float(z));
  for (int c = 0; c < 8; c++)
    add(((z + (c >> 2)) * n + y + (c >> 1 & 1)) * n + x + (c & 1), (c & 1 ? f.x : 1 - f.x) * (c & 2 ? f.y : 1 - f.y) * (c & 4 ? f.z : 1 - f.z));
  return true;
}
DV float wreckStops(const Looks& k, float lumps, float tight) {  // 1/km, by pieces that lie around at random: the less room between them, the more
  const float full = fminf(lumps / fmaxf(tight, 100.f), .98f);  // share of the space that they fill. Unbroken wreck lets nothing through
  return 1.5f * full / ((1 - full) * k.piece);
}
// The coarse cells do not know where the hull ends: with them it would throw shadows on itself. Where it is still closed a smooth ball does that for it
DV bool closedAt(const Views& v, float3 p, float t) { return hullAt(v, normalize(p)).z > t; }
DV bool indoors(const Views& v, float3 p, float t) {  // is p inside the station, behind a closed part of the hull?
  const float4 hull = hullAt(v, normalize(p));
  float3 n;
  return hull.z > t && bp::inside(p - normalize(p) * hull.x, n) > 0;
}
// That part of the light that comes to p from the direction u, out of a place so far away
DV float pastBall(const Views& v, float3 p, float3 u, float away, float t) {
  const float close = -dot(p, u), r = fminf(length(p), bp::RK);
  if (close <= 0 || close >= away) return 1;
  const float3 q = p + u * close;
  const float miss = length(q), half = sqrtf(fmaxf(bp::RK * bp::RK - miss * miss, 0));
  if (miss >= r || !(closedAt(v, q, t) || closedAt(v, q - u * half, t) || closedAt(v, q + u * half, t))) return 1;
  return smooth(r - 6, r, miss);
}
__global__ void kRough(Views v, Looks k) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x, n = v.rough.n;
  if (i >= n * n * n) return;
  constexpr int FINE = 4;
  const float most = 10 / widthAt(v.rough, middleOf(v.rough, i));
  float4 stops = make_float4(0, 0, 0, 0);
  float3 light[2] = {f3(0), f3(0)};  // light, power and ...: of white gas; of smoke and spray
  float power[2] = {0, 0}, stop[2] = {0, 0}, white = 0;
  for (int c = 0; c < FINE * FINE * FINE; c++) {
    const Spot s = spotAt(v, sideOf(v.rough, i % n + (c % FINE + .5f) / FINE, i / n % n + (c / FINE % FINE + .5f) / FINE, i / n / n + (c / (FINE * FINE) + .5f) / FINE));
    const float hot = hotOf(s), dull = dullOf(s), byWhite = whiteStops(k, s), a = fminf(byWhite, most), b = fminf(s.haze + s.spray, most);
    stops = stops + make_float4(byWhite + s.spray, s.lumps > 0 ? wreckStops(k, s.lumps, s.tight / s.lumps) : 0.f, s.haze, s.smoke);
    light[0] += shine(k, hot) * a, power[0] += spends(hot) * a, stop[0] += a, white += s.white;
    light[1] += shine(k, dull) * b, power[1] += glows(dull) * b, stop[1] += b;
  }
  constexpr float EACH = 1.f / (FINE * FINE * FINE);
  for (int m = 0; m < 2; m++)
    if (stop[m] > 0) light[m] = light[m] / stop[m], power[m] /= stop[m];
  v.stops[i] = stops * EACH, v.holds[i] = f3(white * EACH, power[0], power[1]);
  v.white[i] = make_float4(light[0].x, light[0].y, light[0].z, stop[0] * EACH), v.dull[i] = make_float4(light[1].x, light[1].y, light[1].z, stop[1] * EACH);
}
// How dim it is everywhere, by the light known so far: smoke cannot last too close to white hot gas
__global__ void kDim(Views v, Looks k, Air air) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x, n = v.rough.n;
  if (i >= n * n * n) return;
  const float4 s = v.stops[i];
  const float3 p = middleOf(v.rough, i);
  const float3 light = f3(v.gets[i].x, v.gets[i].y, v.gets[i].z);
  const float r = length(p), lux = lum(light), smoke = smokeStops(k, s.z, s.w, lux, widthAt(v.rough, p));
  const float4 hull = hullAt(v, p / fmaxf(r, 1e-3f));
  const bool shut = r < bp::RK + hull.x + 1.5f * widthAt(v.rough, p) && hull.z > k.t;  // that part of it which the hull shares
  // fog hands most light on: a tenth of it counts
  const float mist = air.fast > 0 && r > 60 && r < 1.3f * v.far.half ? .1f * mistAt(v, air, p / r, r, r - bp::RK - hull.x, k.t - hull.z).stops * iceLeft(iceHeat(light), 1) : 0.f;
  const float rest = s.x + smoke + mist;
  v.dim[i] = make_float2(rest + s.y, indoors(v, p, k.t) ? 0.f : rest + (shut ? 0.f : s.y));
}
struct Leaves {  // of the light that leaves p in some direction
  float gone, lost;  // the share that gets away; and the share that is gone for good: what stands in its way soon glows as well, and sends some of it back
};
DV Leaves leaves(const Views& v, float3 p, float3 d) {
  float dim = 0;
  for (float s = .4f * widthAt(v.rough, p); dim < 1e7f;) {
    const float3 q = p + d * s;
    if (length(q) > v.rough.half) break;
    const float step = .8f * widthAt(v.rough, q);
    dim += dimAt(v, q).x * step, s += step;
  }
  return {expf(-dim), 1 / (1 + .75f * dim)};
}
// What gets out of each cell through those of its sides where it is clearer outside: the light that falls on other things, and power. The sides of the
// cells together are 1.5 times as large as the smooth outside that they stand for; and it is darker to its rim, by a quarter on the whole
struct Gives {
  float3 light;  // cd/m2 x km2 x sr, as red, green, blue
  float pays;    // TW that white gas loses
  float white, dull;  // TW that get away from here, visible or not: from white gas; from smoke and spray
  float comes;        // TW that come with that light, visible or not
};
__global__ void kGives(Views v, Looks k, Gives* out) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x, n = v.rough.n;
  if (i >= n * n * n) return;
  out[i] = {}, v.loses[i] = 0;
  const float3 p = middleOf(v.rough, i);
  if (v.white[i].w + v.dull[i].w <= 0 || indoors(v, p, k.t)) return;
  const float room = roomAt(v.rough, p);
  float open = 0, gone = 0, lost = 0;  // km2
  for (int side = 0; side < 6; side++) {
    const float s = side % 2 ? 1.f : -1.f;
    const float3 next = sideOf(v.rough, i % n + .5f + (side / 2 == 0 ? s : 0), i / n % n + .5f + (side / 2 == 1 ? s : 0), i / n / n + .5f + (side / 2 == 2 ? s : 0));  // the middle of the cell there
    const float wide = length(next - p), area = room / wide;
    const float3 to = (next - p) / wide, at = p + to * (.501f * wide);
    const float clear = expf(-.5f * wide * dimAt(v, next).x);
    open += area * clear;
    if (clear < 1e-6f) continue;
    for (int c = 0; c < 8; c++) {
      const Leaves l = leaves(v, at, normalize(to + f3(c & 1 ? .577f : -.577f, c & 2 ? .577f : -.577f, c & 4 ? .577f : -.577f)));
      gone += area * l.gone / 8, lost += area * l.lost / 8;
    }
  }
  // of its sides as much is white gas as light does not get through; the rest is smoke and spray, as far as that goes
  const float white = 1 - expf(-v.white[i].w * cbrtf(room)), dull = (1 - white) * (1 - expf(-v.dull[i].w * cbrtf(room)));
  const float3 a = f3(v.white[i].x, v.white[i].y, v.white[i].z), b = f3(v.dull[i].x, v.dull[i].y, v.dull[i].z);
  out[i] = {(a * white + b * dull) * (.75f * 3.1415927f / 1.5f * open), v.holds[i].y * white / 1.5f * lost, v.holds[i].y * white / 1.5f * gone, v.holds[i].z * dull / 1.5f * gone,
            (v.holds[i].y * white + v.holds[i].z * dull) * (.75f / 1.5f * open)};
  if (v.holds[i].x > 0) v.loses[i] = 1e-3f * out[i].pays / (v.holds[i].x * room);
}
DV float losesAt(const Views& v, float3 p) {  // MJ/kg every second. Smoothly from cell to cell, or whole cells at a time would go dark
  float all = 0, white = 0;
  around(v.rough, p, [&](int i, float w) { all += w * v.holds[i].x * v.loses[i], white += w * v.holds[i].x; });
  return white > 0 ? all / white : 0.f;
}
// White hot gas pays for its light with its heat: what is in the grid, and what flies outside. pay = 0: this is only tried, for a time dt, for half of it,
// for a quarter, and so on; the heat then lost goes to the first of `sum` (1e15 J). Else it is done, with all losses times `pay`. Last in `sum`: 1e9 kg
// that are still white
constexpr int TRIES = 7;
DV void loses(double* sum, float each, float has, float white, bool tried) {  // each: MJ/kg at most; has: MJ/kg that it can lose
  for (int n = 0; n < (tried ? TRIES : 1); n++) sum[n] += fminf(each * exp2f(float(-n)), has) * white;
  sum[TRIES] += white;
}
DV void addUp(double* sum, const double* mine, double each) {
  for (int n = 0; n <= TRIES; n++)
    if (mine[n] > 0) atomicAdd(sum + n, mine[n] * each);
}
__global__ void kFade(Grid g, Steel s, Looks k, Views v, float dt, float pay, double volume, double* sum) {
  const Line line = myLine(g.G, 2);
  double mine[TRIES + 1] = {};
  for (int z = 0; z < g.G; z++) {
    const uint32_t i = cellOf(line, z);
    const float3 p = placeOf(g, line.a, line.b, z);
    const Holds h = holdsOf(g, s, k, i, p);
    const float white = h.flows > 0 ? whiteness(k, h.birth) * h.flows : 0.f;
    if (white <= 0) continue;
    const float each = losesAt(v, p) * dt * (pay > 0 ? pay : 1.f), has = h.birth.left - CLEAR, e = fminf(each, has) * white;
    loses(mine, each, has, white, pay <= 0);
    if (pay > 0) g.all[i] -= e, g.heat[i] -= e, g.hot[i] -= e;
  }
  addUp(sum, mine, volume);
}
__global__ void kFade(Parcel* parcel, int n, Looks k, Views v, float dt, float pay, double* sum) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n || parcel[i].gas <= 0) return;
  const Spread s = spreadOf(parcel[i], k.t, v.far, true);
  double mine[2][TRIES + 1] = {};  // outside the grid; still inside it, where the grid's own gas is what counts, but the parcel must not be hotter than that
  for (int c = 0; c < s.bits; c++) {
    const float3 p = bitOf(s, c);
    const Birth b = later(parcel[i], s, p);
    const float white = whiteness(k, b) / s.bits;
    if (white > 0) loses(mine[within(v, p)], losesAt(v, p) * dt * (pay > 0 ? pay : 1.f), b.left - CLEAR, white, pay <= 0);
  }
  addUp(sum, mine[0], parcel[i].gas);
  if (pay > 0) parcel[i].shone += float(mine[0][0] + mine[1][0]) / keeps(parcel[i].rho, parcel[i].rho * s.thins);
}
DV bool lonely(const Views& v, int i) {  // nobody asks for the light there: nothing is within three cells of it
  if (fabsf(length(middleOf(v.rough, i)) - bp::RK) < 40) return false;  // the hull is not in those cells while it is closed
  const int n = v.rough.n, x = i % n, y = i / n % n, z = i / n / n;
  for (int c = max(z - 3, 0); c <= min(z + 3, n - 1); c++)
    for (int b = max(y - 3, 0); b <= min(y + 3, n - 1); b++)
      for (int a = max(x - 3, 0); a <= min(x + 3, n - 1); a++)
        if (const float4 s = v.stops[(c * n + b) * n + a]; s.x + s.y + s.w > 0) return false;
  return true;
}
struct Lamp {  // a small group of cells that send out light
  float3 p, light;  // km: about its middle; as Gives::light
  float size;       // km: how far they lie from there, on average; 0: one cell alone
};
__global__ void kGets(Views v, Looks k, const Lamp* lamp, int lamps) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x, n = v.rough.n;
  if (i >= n * n * n) return;
  const float3 p = middleOf(v.rough, i);
  const float here = widthAt(v.rough, p);
  float3 sum = f3(0), way = f3(0);
  for (int l = 0; l < (lonely(v, i) ? 0 : lamps); l++) {
    const float3 d = lamp[l].p - p;
    const float r = length(d), there = fmaxf(widthAt(v.rough, lamp[l].p), lamp[l].size), close = fmaxf(here, lamp[l].size);
    if (r < .6f * here && lamp[l].size < .6f * here) continue;
    const float3 u = d / fmaxf(r, 1e-3f);
    float dim = 0;
    for (float s = 1.1f * here; s < r - 1.1f * there && dim < 9;) {
      const float3 q = p + u * s;
      const float step = widthAt(v.rough, q);
      dim += dimAt(v, q).y * step, s += step;
    }
    const float w = expf(-dim) * 2 / (4 * 3.1415927f * fmaxf(r * r, close * close)) * pastBall(v, p, u, r, k.t);
    sum += lamp[l].light * w, way += u * (lum(lamp[l].light) * w * fminf(r / close, 1));
  }
  v.gets[i] = make_float4(sum.x, sum.y, sum.z, 0), v.from[i] = lum(sum) > 0 ? way / lum(sum) : f3(0);
}
// Light follows on what it was a moment ago, for smoke takes its time to boil away, and to come back. share: of the new light
__global__ void kSettle(float4* gets, float3* from, float4* got, float3* came, int n, float share) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  const auto bright = [](float4 q) { return lum(f3(q.x, q.y, q.z)); };
  const float4 all = got[i] * (1 - share) + gets[i] * share;
  const float3 way = came[i] * (bright(got[i]) * (1 - share)) + from[i] * (bright(gets[i]) * share);
  gets[i] = got[i] = all, from[i] = came[i] = bright(all) > 0 ? way / bright(all) : f3(0);
}
HD Box finer(const Box& b) { return {2 * b.n, b.half, b.widens, b.sinh}; }  // for shadows
__global__ void kSun(Views v, Looks k) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  const Box b = finer(v.rough);
  if (i >= b.n * b.n * b.n) return;
  const float3 p = middleOf(b, i);
  float dim = 0;
  for (float s = .8f * widthAt(b, p); dim < 9;) {
    const float3 q = p + k.sun * s;
    if (length(q) > b.half) break;
    const float step = .7f * widthAt(b, q);
    dim += dimAt(v, q).y * step, s += step;
  }
  v.sun[i] = expf(-dim) * pastBall(v, p, k.sun, 1e9f, k.t);
}
DV float sunAt(const Views& v, float3 p) {
  float o = 0;
  return around(finer(v.rough), p, [&](int i, float w) { o += w * v.sun[i]; }) ? o : 1;
}
struct Given {
  float3 lux, from;
};
DV Given givenAt(const Views& v, float3 p) {
  Given o = {f3(0), f3(0)};
  around(v.rough, p, [&](int i, float w) {
    const float3 c = f3(v.gets[i].x, v.gets[i].y, v.gets[i].z) * w;
    o.lux += c, o.from += v.from[i] * lum(c);
  });
  if (lum(o.lux) > 0) o.from = o.from / lum(o.lux);
  return o;
}
// How much of that gets to p past the smoke close by. The coarse cells are some 5 km wide, and what is white hot in one of them would shine out of it through any
// amount of smoke, though a hundred metres of that let nothing through. wide: km, of a step; stops(x, step): 1/km there: of white hot gas; and of all
template <class Stops> DV float passes(const Views& v, const Given& g, float3 p, float wide, Stops stops) {
  const float one = length(g.from), far = 2.5f * widthAt(v.rough, p);  // one: 1 if all of it comes from one side
  if (one < .05f) return 1;
  float dim = 0;
  for (float s = .8f * wide; s < far && dim < 9;) {
    const float step = fmaxf(wide, .3f * s);
    const float2 q = stops(p + g.from * ((s + .5f * step) / one), step);
    if (q.x > .5f * q.y) break;  // that is where it comes from
    dim += step * (q.y - q.x), s += step;
  }
  return expf(-dim);
}
// light that a dull surface of this colour hands on; n: which way it faces
DV float3 lit(const Looks& k, const Given& g, float sun, float3 n, float3 colour) {
  const float3 s = k.lux * (sun * fmaxf(dot(n, k.sun), 0.f)), h = g.lux * fmaxf(.5f * (1 - length(g.from)) + dot(n, g.from), 0.f);  // the wider the source, the shorter g.from
  return (s + h + k.lux * .002f) * colour / 3.1415927f + shine(k, scorched(k, lum(h))) * .8f;
}

// ---- the picture
// Where a ray meets the hull, as it was built but moved outwards; returns the way in km, or -1
DV float meetHull(const Views& v, float3 o, float3 d, float from, float to, float3& was) {
  float s = from;
  for (int k = 0; k < 220 && s < to; k++) {
    const float3 p = o + d * s;
    const float r = length(p);
    if (r > 60) {
      const float3 way = p / r;
      const float4 h = hullAt(v, way);
      float3 n;
      was = p - way * h.x;
      const float in = bp::inside(was, n);
      if (in > 0) return s;
      s += fmaxf(-.6f * in, .12f);
    } else return -1;
  }
  return -1;
}
DV float3 hullColour(float3 was, float& bump) {
  const float r = length(was);
  const bp::Sect c = bp::section(asinf(clampf(was.z / r, -1, 1)), atan2f(was.y, was.x));
  const bool dish = r < 79.f && dot(was, bp::dirLL(bp::DLAT, bp::DLON)) > 60.f && fabsf(was.z) > 2.f, trench = fabsf(was.z) < 1.4f && !dish;
  const float tone = .82f + .3f * u01(c.id * 7u) + .16f * (vnoise(was * 1.7f) - .5f) + .12f * (vnoise(was * .31f) - .5f), joint = 1 - .45f * smooth(.35f, .05f, c.leaf);
  bump = dish ? .04f : .16f;
  return (dish ? f3(.172f, .183f, .199f) : f3(.2462f, .2615f, .2845f)) * (tone * joint * (trench ? .35f : 1.f));
}
constexpr float BIG = 1;  // km: from this size on the pieces of the wreck are drawn one by one
DV float3 blockFace(float3 built, const Piece& o, float3 d, uint32_t id) {  // which way the side of a block faces that one looks at
  const float3 n = normalize(o.next - o.seed + (f3(vnoise(built * 1.9f), vnoise(built * 1.9f + f3(5)), vnoise(built * 1.9f + f3(13))) - f3(.5f)) * (.8f * length(o.next - o.seed)));
  return dot(n, d) > 0 ? -n : n;
}
DV float3 blockColour(float3 built, float3 face) {  // torn decks, a storey of them every km or so
  const float storey = fabsf(built.z * 1.4f - floorf(built.z * 1.4f) - .5f) * 2;
  return f3(.13f, .135f, .14f) * ((.45f + .9f * vnoise(built * 2.3f)) * (fabsf(face.z) > .6f ? 1.1f : .45f + .9f * storey));
}
// How hot the white gas seems whose outside a ray d meets at p, K: the mean around there, for one sees some way into it and not one cell of it. It looks
// cooler, and so darker and redder, to its rim, as the sun does: at a slant one sees less deep
DV float outsideOf(const Views& v, float3 p, float3 d, float t) {
  const float wide = widthAt(v.rough, p);
  float T[6], heat = 0, n = 0;
  for (int i = 0; i < 6; i++) {
    const float side = i % 2 ? -wide : wide;
    const Spot s = spotSeen(v, p + f3(i / 2 == 0 ? side : 0, i / 2 == 1 ? side : 0, i / 2 == 2 ? side : 0), t);
    T[i] = log2f(s.white + 1e-9f);
    if (s.white > 1e-9f) heat += hotOf(s), n++;
  }
  const float mine = hotOf(spotSeen(v, p, t));
  const float3 in = f3(T[0] - T[1], T[2] - T[3], T[4] - T[5]);
  const float slant = clampf(dot(in, d) / fmaxf(length(in), 1e-6f), 0, 1);
  return (n > 0 ? .75f * heat / n + .25f * mine : mine) * powf((slant + .667f) / 1.667f, .25f);
}
// The sun's light on what floats. The skin of a dark cloud is far thinner than one of the coarse cells: through the first two of them the ray to the sun is
// followed closely, beyond them the map will do
DV float sunOn(const Views& v, const Looks& k, float3 p, float lux) {
  const float near = widthAt(v.rough, p);
  float dim = 0;
  for (float from = 0, to = .04f * near; from < 2 * near && dim < 9; from = to, to = fminf(1.5f * to, 2.001f * near)) {
    const Spot q = spotSeen(v, p + k.sun * (.5f * (from + to)), k.t);
    dim += (whiteStops(k, q) + q.spray + smokeStops(k, q.haze, q.smoke, lux, near) + (q.lumps > 0 ? wreckStops(k, q.lumps, q.tight / q.lumps) : 0.f)) * (to - from);
  }
  return expf(-dim) * sunAt(v, p + k.sun * (2.2f * near));
}
__global__ void kSee(Views v, Looks k, Eye e, Air air, int w, int h, uint32_t luck, float3* out) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= w * h) return;
  const uint32_t seed = hash3(uint32_t(i), luck, 3);
  const float x = (i % w + u01(seed)) / w * 2 - 1, y = 1 - (i / w + u01(seed * 3u)) / h * 2;
  const float3 d = normalize(e.f + e.r * (x * e.tanv * w / h) + e.u * (y * e.tanv)), o = e.p;
  const float2 reach = through(v.far, o, d);
  const float a = reach.x, b = reach.y;
  float3 L = f3(0);
  float clear = 1;
  if (a < b) {
    // the hull, where it still stands or drifts in pieces
    float3 was;
    const float close = -dot(o, d), miss = sqrtf(fmaxf(dot(o, o) - close * close, 0));
    const float R = v.fine.half;
    float at = miss < R ? meetHull(v, o, d, close - sqrtf(R * R - miss * miss), close, was) : -1;
    float hullAhead = at, outside = -1, seenAt = 1;
    float s = a + u01(seed * 7u) * v.fine.cell;
    for (int n = 0; n < 3000 && s < b && clear > .004f; n++) {
      if (hullAhead >= 0 && s >= hullAhead) {
        const float3 p = o + d * hullAhead, way = normalize(p);
        const float4 q = hullAt(v, way);
        const float wide = q.z > k.t ? 1.f : (length(was) + fmaxf(q.x, 0.f)) / length(was) / sqrtf(clampf(q.y, .02f, 1));  // no gaps while it is closed
        Piece piece;
        const float3 flat = was;
        if (q.y > .1f && solidAt(flat, k.block, wide, piece)) {
          float3 in;
          bp::inside(was, in);
          float bump;
          const float3 colour = hullColour(was, bump);
          const float3 face = normalize(-in + (f3(vnoise(was * 2.1f), vnoise(was * 2.1f + f3(9)), vnoise(was * 2.1f + f3(19))) - f3(.5f)) * bump +
                                        (f3(u01(piece.id), u01(piece.id * 5u), u01(piece.id * 11u)) - f3(.5f)) * fminf(1.6f * (wide - 1), .9f));
          const float near = widthAt(v.rough, p);
          Given g = givenAt(v, q.z > k.t ? p + way * (.1f * near) : p - d * (1.2f * near));
          if (q.z > k.t) g.lux = g.lux * smooth(0, .1f, .5f * (1 - length(g.from)) + dot(way, g.from));  // no wall of a trench gets light from below the horizon
          const Spot own = spotSeen(v, p - way * v.fine.cell, k.t);  // and what it glows with by itself
          L += (lit(k, g, sunAt(v, p + face * (.8f * near)), face, colour) + (own.lumps > 0 ? shine(k, fminf(own.warm / own.lumps, 2300)) * .7f : f3(0))) * clear;
          clear = 0;
          break;
        }
        s = fmaxf(s, hullAhead + .05f), hullAhead = -1;
      }
      const float3 p = o + d * s;
      float step = within(v, p) ? .8f * v.fine.cell : .7f * widthAt(v.far, p);
      Spot q = spotSeen(v, p, k.t);
      const float r = length(p);
      const float3 way = p / fmaxf(r, 1e-3f);
      Mist mist = {0, 0};
      if (r > 60 && r < 1.3f * v.far.half) {
        const float4 hull = hullAt(v, way);
        if ((hullAhead >= 0 || hull.z > k.t || r > bp::RK + hull.x - 2 * v.fine.cell) && hull.y > .1f) q.lumps = 0;  // the hull itself is drawn above
        if (air.fast > 0) mist = mistAt(v, air, way, r, r - bp::RK - hull.x, k.t - hull.z);
      }
      if (q.white + q.spray + q.haze + q.lumps + mist.stops > 0) {
        const float tight = q.lumps > 0 ? q.tight / q.lumps : 1000;
        float wreck = wreckStops(k, q.lumps, tight);
        if (k.piece > BIG && q.lumps > 0) {  // blocks so big that they are drawn one by one
          Piece piece;
          const float3 built = way * (q.born / q.lumps);
          if (solidAt(built, k.piece, cbrtf(fmaxf(tight / q.lumps, 1)), piece)) {
            const float3 face = blockFace(built, piece, d, piece.id);
            const float near = widthAt(v.rough, p);
            const Given g = givenAt(v, p - d * (1.2f * near));
            L += (lit(k, g, sunAt(v, p + face * (.8f * near)), face, blockColour(built, face)) +
                     shine(k, fminf(q.warm / q.lumps, 2300)) * .7f) * clear;
            clear = 0;
            break;
          }
          wreck = 0;
        }
        const float3 before = p - d * (.7f * widthAt(v.rough, p));
        Given g = givenAt(v, before);
        if (clear > .02f && lum(g.lux) > 1) g.lux = g.lux * passes(v, g, before, within(v, before) ? v.fine.cell : widthAt(v.far, before), [&](float3 x, float) {
          const Spot q = spotSeen(v, x, k.t);
          const float white = whiteStops(k, q);
          return make_float2(white, white + q.spray + smokeStops(k, q.haze, q.smoke, lum(g.lux), widthAt(v.rough, x)));
        });
        const float lux = lum(g.lux), smoke = smokeStops(k, q.haze, q.smoke, lux, widthAt(v.rough, p));
        const float fog = mist.stops * iceLeft(iceHeat(g.lux), 1), white = whiteStops(k, q), all = white + q.spray + smoke + wreck + fog, part = 1 - expf(-all * step);
        if (part * clear > .001f) {
          const float sun = sunOn(v, k, p, lux);
          const float3 in = k.lux * sun + g.lux;  // light that comes there; of that goes on: a share, spread over all directions
          float3 light = in * ((.15f * q.spray + .4f * smoke + .13f * wreck) * (.4f / 3.1415927f));  // a thick bank of smoke hands on 16 % (fire.h)
          if (fog > 0) {
            const float3 bank = p * .025f, side = normalize(way + (f3(vnoise(bank), vnoise(bank + f3(7)), vnoise(bank + f3(13))) - f3(.5f)) * 1.1f);
            light += (k.lux * (sun * fogTakes(mist, side, k.sun) + .004f) + g.lux * fogTakes(mist, side, g.from)) * (.8f / 3.1415927f * fog);
          }
          if (white > 0) {
            if (outside < 0 || clear < .8f * seenAt) outside = outsideOf(v, p, d, k.t), seenAt = clear;
            light += shine(k, outside) * white;
          }
          light += shine(k, fmaxf(SKIN_SHOWS * dullOf(q), heated(k, lux))) * (smoke + q.spray);
          if (wreck > 0) light += shine(k, fminf(fmaxf(q.warm / q.lumps, heated(k, lux)), 2300.f)) * (.7f * wreck);
          L += light * (part * clear / all);
        }
        clear *= 1 - part;
      }
      s += step;
      if (hullAhead >= 0 && s > hullAhead) s = hullAhead;
    }
  }
  out[i] = L;
}

// ---- a cut through the middle, as a drawing: what is where, by its colour, and how dense, by how bright it is
//   blue: rooms and decks as they were built; grey: pressed flat or in pieces, and more and more red the closer it is to melting; orange: molten, or spray;
//   white: gas that is white hot; brown: gas that has gone dark, and its smoke
struct Cut {
  float3 across, up;  // the plane
  float half;         // km from the middle to the left and right edge
};
__global__ void kCut(Views v, Looks k, Cut c, int w, int h, float3* out) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= w * h) return;
  const float each = 2 * c.half / w;
  const float3 p = c.across * ((i % w + .5f - .5f * w) * each) + c.up * ((.5f * h - i / w - .5f) * each), way = normalize(p);
  Spot q = spotSeen(v, p, k.t);
  float3 n;
  if (const float4 hull = hullAt(v, way); hull.z > k.t && bp::inside(p - way * hull.x, n) < 0) q.lumps = 0;  // the cells blur the closed hull outwards
  const float spray = q.spray / (1000 * k.spray), smoke = q.smoke * .001f, all = q.lumps + spray + smoke + q.white;
  if (all < 1e-7f) return void(out[i] = f3(0));
  const float hot = q.lumps > 0 ? smooth(500, 1750, q.warm / q.lumps) : 0, crushed = q.lumps > 0 ? smooth(1000, 2500, q.tight / q.lumps) : 0;
  const float3 wreck = lerp3(lerp3(f3(.10f, .24f, .55f), f3(.50f, .54f, .60f), crushed), f3(.85f, .13f, .06f), hot);
  // little gas between much steel would not show if it went by weight
  const float a = powf(q.lumps, .6f), b = powf(spray, .6f), d = 3 * powf(smoke, .6f), e = 6 * powf(q.white, .6f);
  const float3 colour = (wreck * a + f3(1, .42f, .04f) * b + f3(.42f, .29f, .20f) * d + f3(1, .95f, .78f) * e) / (a + b + d + e);
  out[i] = colour * clampf(.12f + .88f * (log10f(all) + 5) / 7.5f, 0, 1);
}
