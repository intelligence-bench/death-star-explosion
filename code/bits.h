// bits.h - the station as hundreds of millions of bits, each of them followed by itself. A cell of the grid knows only how much there is in it and how hot that is
// on average: where in it fire ends and wreck begins is lost, and with every step it blurs a little more. A bit never mixes with the ones beside it. So edges stay
// sharp, and what is stirred gets drawn out to threads and veils, as it does in nature.
//   Bits push nothing. The grid alone decides where matter goes, how hot it is and how much of it there is; they say how it is spread out within the cells. What has
// left the grid meets nothing any more that could stop it: from there on every bit flies on by itself.
#pragma once
#include <vector>
#include "drift.h"

constexpr int IN_BLOCK = 512;                           // bits in a block: 8 x 8 x 8
constexpr uint64_t GONE = ~0ull, FLOWING = 1ull << 63;  // see Bits::at
constexpr int PLACE = 19;                               // binary digits for a place along every axis
constexpr int WIDER = 4;                                // the box that places are counted in is so many times as wide as the grid
struct Count {  // of the bits in a cell: how many they are (the lower NUMBER digits); and how much of the station they were, in rooms of the smallest there can be / PARTS (the others)
  static constexpr int NUMBER = 20;
  static constexpr float PARTS = float(1 << 24);
  unsigned long long lumps, flows;
};
struct Bits {
  size_t laid = 0;            // the station was cut into so many at the start: IN_BLOCK for every block
  size_t spare = 0;           // and there is room for so many more: where gas gets thin, bits split, so that there are always enough of them (kSplit)
  size_t many = 0;            // laid, and those that have come since then
  uint32_t* block = nullptr;  // where it was built: 10 digits for every axis, counted in blocks of its size from the corner of the station; 2: how often it was halved
  uint64_t* at = nullptr;     // where a bit is now: PLACE digits for every axis, as a share of the width of that box; 6: how often it has split. FLOWING: it has melted
                              // or boiled; GONE: there is none, or it has left the box
  uint64_t* moves = nullptr;  // how fast it was last, in the grid's own directions: see packed; at most `fast`
  uint64_t* was = nullptr;    // of those that have come later: where they were built, as a share of the station's width, 20 digits for every axis; 2: as in `block`; SOWN
  unsigned* born = nullptr;   // so many of these there are
  Count* count = nullptr;     // for every cell of the grid what is in it ...
  Count* away = nullptr;      // ... and further out, for those of Views::far (wedge.h)
  float size = 0;             // km: of a block that was never halved
  float fast = 0;             // km/s
  static constexpr float CORNER = 81;  // km from the middle of the station, along every axis
  static constexpr int HALVED = 2;     // times at most
  static constexpr uint64_t SOWN = 1ull << 62;  // it did not split off another one (kSow)
};
HD float3 shareOf(uint64_t at) {  // of the width of the grid: from 0 to 1 inside of it
  constexpr uint32_t ALL = 1u << PLACE;
  const auto part = [&](int n) { return (float(uint32_t(at >> PLACE * n) & (ALL - 1)) + .5f) * (float(WIDER) / ALL) - .5f * (WIDER - 1); };
  return f3(part(0), part(1), part(2));
}
HD bool inBox(float3 share) {
  constexpr float MOST = .5f * WIDER;
  return fabsf(share.x - .5f) < MOST && fabsf(share.y - .5f) < MOST && fabsf(share.z - .5f) < MOST;
}
HD int splits(uint64_t at) { return int(at >> 3 * PLACE & 63); }
HD uint64_t placed(float3 share, bool flows, int splits, uint32_t luck) {  // luck: rounds up or down so that the mean stays right
  constexpr float ALL = float(1u << PLACE);
  const auto part = [&](float x, uint32_t l) { return uint64_t(fminf(fmaxf((x + .5f * (WIDER - 1)) * (ALL / WIDER) - .5f + u01(l), 0), ALL - 1)); };
  return part(share.x, hash1(luck)) | part(share.y, hash1(luck + 1)) << PLACE | part(share.z, hash1(luck + 2)) << 2 * PLACE | uint64_t(splits) << 3 * PLACE | (flows ? FLOWING : 0);
}
HD int halved(const Bits& b, size_t i) { return i < b.laid ? int(b.block[i / IN_BLOCK] >> 30) : int(b.was[i - b.laid] >> 60 & 3); }
HD bool sown(const Bits& b, size_t i) { return i >= b.laid && b.was[i - b.laid] & Bits::SOWN; }
HD uint64_t packed(float3 p, float most) {  // three numbers from -most to most, with 20 digits each; four digits are left
  const auto part = [&](float a) { return uint64_t(clampf((a + most) * (1048576.f / (2 * most)), 0, 1048575.f)); };
  return part(p.x) | part(p.y) << 20 | part(p.z) << 40;
}
HD float3 unpacked(uint64_t n, float most) {
  const auto part = [&](int k) { return (float(uint32_t(n >> 20 * k) & 0xfffff) + .5f) * (2 * most / 1048576.f) - most; };
  return f3(part(0), part(1), part(2));
}
HD uint64_t builtIn(float3 p, uint64_t more) { return packed(p, Bits::CORNER) | more; }  // see Bits::was
HD float3 builtAt(const Bits& b, size_t i) {  // km from the middle of the station
  if (i >= b.laid) return unpacked(b.was[i - b.laid], Bits::CORNER);
  // in each of the 8 x 8 x 8 places of a block one bit, but not in rows
  const uint32_t n = b.block[i / IN_BLOCK], j = uint32_t(i % IN_BLOCK), h = hash1(uint32_t(i));
  const float wide = b.size / float(8 << (n >> 30));
  const auto at = [&](uint32_t block, uint32_t place, float luck) { return (float(block * 8 + place) + luck) * wide - Bits::CORNER; };
  return f3(at(n & 1023, j & 7, u01(h)), at(n >> 10 & 1023, j >> 3 & 7, u01(hash1(h + 1))), at(n >> 20 & 1023, j >> 6, u01(hash1(h + 2))));
}
HD float gridEnds(int G, float cell) { return (.5f * G - 1.5f) * cell; }  // km from the middle: further out nobody asks the grid (scene.h: within)
HD float roomOf(const Bits& b, size_t i, uint64_t at) {  // km3 of the station that it was
  const float wide = b.size / float(8 << halved(b, i));
  return wide * wide * wide * exp2f(-float(splits(at)));
}

// At the start: all that lies in the station, and in the empty hall in its middle what the reactor will fill it with
__global__ void kPlace(Grid g, Bits b, float hall) {
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i >= b.laid) return;
  const float3 p = builtAt(b, i);
  float3 out;
  const bool inHall = length(p) < hall;
  b.at[i] = inHall || bp::inside(p, out) > 0 ? placed(toGrid(p) / (g.cell * g.G) + f3(.5f), inHall, 0, uint32_t(i)) : GONE, b.moves[i] = packed(f3(0), b.fast);
}
// The eight cells around a place, that counts in cells: add(cell, share). at: where in memory a cell is
template <class At, class Add> DV void eight(int G, float3 q, At at, Add add) {
  const float3 o = q - f3(.5f), c = f3(floorf(o.x), floorf(o.y), floorf(o.z)), f = o - c;
  const int x = int(c.x), y = int(c.y), z = int(c.z);
  for (int n = 0; n < 8; n++) {
    const int a = x + (n & 1), b = y + (n >> 1 & 1), d = z + (n >> 2);
    if (a < 0 || b < 0 || d < 0 || a >= G || b >= G || d >= G) continue;
    add(at(a, b, d), (n & 1 ? f.x : 1 - f.x) * (n & 2 ? f.y : 1 - f.y) * (n & 4 ? f.z : 1 - f.z));
  }
}
DV bool stirredAt(const Grid& g, float3 q) {  // q: place in cells. Has anything moved in one of the eight cells around it?
  bool any = false;
  eight(g.G, q, [&](int x, int y, int z) { return areaAt(g.G, x, y, z); }, [&](uint32_t area, float) { any |= g.stirred[area] != 0; });
  return any;
}
// What flows in every cell: its kg/m3 times its km/s, and its kg/m3. All of it in one place, for a bit that looked everything up by itself in the eight cells
// around it would wait ten times as long for the card's memory. What has seeped ahead counts as speed. cell, dt: see Since
constexpr float TRACES = 1e-5f;  // where less than this share of the matter flows, a bit that flows goes along with the rest
struct Since {  // the last time that this was done
  float cell, dt;  // km, how wide the cells were then; s that have gone by. 0: they stay where they are for now
};
__global__ void kStreams(Grid g, float4* streams, Since since) {
  const Line line = myLine(g.G, 2);
  const float seeping = since.dt > 0 ? .5f * (since.cell + g.cell) / (STEPS_IN * since.dt) : 0;  // km/s for every step that `ahead` counts in
  for (int z = 0; z < g.G; z++) {
    const uint32_t c = cellOf(line, z);
    const float rho = g.rho[c], part = rho > 0 ? unpack(g.tag[FLOWS][c]) : 0;
    if (part <= TRACES) {
      streams[c] = make_float4(0, 0, 0, 0);
      continue;
    }
    const float3 all = (f3(g.mx[c], g.my[c], g.mz[c]) + f3(g.ahead[0][c], g.ahead[1][c], g.ahead[2][c]) * (seeping * rho)) * part;
    streams[c] = make_float4(all.x, all.y, all.z, rho * part);
  }
}

// Takes every bit along, as fast as what it is made of moves there: in parts, so that none goes further than STRIDE cells before it asks the grid again.
// A bit of wreck begins to flow when that share of all wreck around it has: which ones first is a matter of chance
constexpr float STRIDE = .4f;
__global__ void kCarry(Grid g, Bits b, const float4* streams, Since flowing, Since wreck, uint32_t luck) {
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i >= b.many || b.at[i] == GONE) return;
  const uint64_t at = b.at[i];
  bool flows = at & FLOWING;
  const float was = flows ? flowing.cell : wreck.cell;
  float dt = flows ? flowing.dt : wreck.dt;
  if (dt <= 0) return;
  const float3 share = shareOf(at);
  float3 p = (share - f3(.5f)) * (g.G * was), v = unpacked(b.moves[i], b.fast);  // km; km/s: where the grid knows nothing it goes on as it did
  if (!flows && was == g.cell && length(p) < gridEnds(g.G, was) && !stirredAt(g, share * float(g.G))) return;
  const int parts = min(int(length(v - p * (g.grow / was)) * dt / (STRIDE * was)) + 1, 16);
  dt /= parts;
  const auto cells = [&](int x, int y, int z) { return cellAt(g.G, x, y, z); };
  for (int n = 0; n < parts; n++, p += v * dt) {
    const float wide = was + (g.cell - was) * n / parts;  // km: of a cell by then
    if (length(p) >= gridEnds(g.G, wide)) continue;
    const float3 q = p / wide + f3(.5f * g.G);
    if (flows) {
      float3 push = f3(0);
      float all = 0;
      eight(g.G, q, cells, [&](uint32_t c, float w) {
        const float4 o = streams[c];
        push += f3(o.x, o.y, o.z) * w, all += o.w * w;
      });
      if (all > 0) {
        v = push / all;
        continue;
      }
    }
    float3 mine = f3(0), any = f3(0);
    float own = 0, all = 0, melted = 0;
    eight(g.G, q, cells, [&](uint32_t c, float w) {
      const float rho = g.rho[c];
      if (rho <= 0) return;
      const float part = unpack(g.tag[FLOWS][c]), m = w * (flows ? part : 1 - part);  // times rho: kg/m3 of its kind
      const float3 push = f3(g.mx[c], g.my[c], g.mz[c]);
      mine += push * m, own += m * rho, any += push * w, all += w * rho, melted += w * rho * part;
    });
    if (all > 0) v = own > TRACES * all ? mine / own : any / all, flows = flows || u01(hash1(uint32_t(i) ^ 0x9e3779b9u)) < melted / all;
  }
  const float3 now = p / (g.cell * g.G) + f3(.5f);
  b.moves[i] = packed(v, b.fast);
  b.at[i] = inBox(now) ? placed(now, flows, splits(at), uint32_t(i) * 3u ^ luck) : GONE;
}
__global__ void kRest(Grid g) {  // forgets how far gas has seeped
  const Line line = myLine(g.G, 2);
  for (int z = 0; z < g.G; z++)
    for (int n = 0; n < 3; n++) g.ahead[n][cellOf(line, z)] = 0;
}

// What is in every cell. A bit counts for one of the eight cells around it, always by the same luck, so that nothing jumps
DV void countIn(Count& c, const Bits& b, size_t i, uint32_t luck) {
  float parts = Count::PARTS * exp2f(float(3 * (Bits::HALVED - halved(b, i)) - splits(b.at[i])));
  parts = floorf(parts + (parts < 1000 ? u01(luck) : 0.f));
  atomicAdd(b.at[i] & FLOWING ? &c.flows : &c.lumps, (unsigned long long)(parts) << Count::NUMBER | 1ull);
}
DV float3 luckOf(size_t i) {  // which one of the eight
  const uint32_t h = hash1(uint32_t(i) ^ 0x2545f491u);
  return f3(u01(h), u01(hash1(h + 1)), u01(hash1(h + 2))) - f3(.5f);
}
__global__ void kCount(Grid g, Bits b) {
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i >= b.many || b.at[i] == GONE) return;
  const float3 q = shareOf(b.at[i]) * float(g.G) + luckOf(i);
  const int x = int(floorf(q.x)), y = int(floorf(q.y)), z = int(floorf(q.z));
  if (x < 0 || y < 0 || z < 0 || x >= g.G || y >= g.G || z >= g.G) return;
  countIn(b.count[cellAt(g.G, x, y, z)], b, i, hash1(uint32_t(i) * 5u + 3));
}
struct Crowd {
  float many;   // bits in a cell there
  float tight;  // km3 of the station that by now lie in one km3
};
template <class At> DV Crowd crowdIn(const Bits& b, const Count* count, int G, float room, float3 q, bool flows, At at) {  // q: place in cells; room: km3 of one of them
  Crowd o = {0, 0};
  eight(G, q, at, [&](size_t c, float w) {
    const unsigned long long n = flows ? count[c].flows : count[c].lumps;
    o.many += w * float(unsigned(n) & ((1u << Count::NUMBER) - 1)), o.tight += w * float(n >> Count::NUMBER);
  });
  const float smallest = b.size / float(8 << Bits::HALVED);
  o.tight *= smallest * smallest * smallest / (room * Count::PARTS);
  return o;
}
DV Crowd crowdAt(const Bits& b, int G, float cell, float3 q, bool flows) {
  return crowdIn(b, b.count, G, cell * cell * cell, q, flows, [&](int x, int y, int z) { return cellAt(G, x, y, z); });
}

// ---- more of them. What shines the most has blown up to many thousand times the room that it had: far too thin for the bits it was. So wherever one can see it a bit
// splits in two, as often as it takes; both keep what they know of where they came from. And where no bit has got to at all new ones are sown
constexpr int SHOWS_U = 256, SHOWS_V = 128;  // a map of all directions: km from the middle, down to where one can see from outside
__global__ void kShows(Grid g, float* shows, unsigned* most) {  // most: kg/m2 of gas that can be seen, in the direction where that is the most
  constexpr float DEEP = 300, OF_WRECK = .05f;  // kg/m2 of gas that nobody can see through; wreck has gaps, it hides far less for its weight
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= SHOWS_U * SHOWS_V) return;
  const float u = (i % SHOWS_U + .5f) / SHOWS_U * 2 * M_PIf, v = 1 - 2 * (i / SHOWS_U + .5f) / SHOWS_V, flat = sqrtf(1 - v * v);
  const float3 d = f3(flat * cosf(u), flat * sinf(u), v);  // in the grid's own directions
  float r = .5f * g.G / fmaxf(fabsf(d.x), fmaxf(fabsf(d.y), fabsf(d.z))) - 1, dim = 0, gas = 0;  // cells
  for (; r > 2 && dim < DEEP; r -= .8f) {
    const float3 q = d * r + f3(.5f * g.G);
    const uint32_t c = cellAt(g.G, int(q.x), int(q.y), int(q.z));
    const float part = unpack(g.tag[FLOWS][c]);
    dim += g.rho[c] * (part + (1 - part) * OF_WRECK) * .8f * g.cell * 1000, gas += g.rho[c] * part * .8f * g.cell * 1000;
  }
  shows[i] = fmaxf(r - 4, 0) * g.cell, atomicMax(most, floatBits(gas));
}
DV bool showsAt(const float* shows, float3 p, float r) {
  const float u = atan2f(p.y, p.x) / (2 * M_PIf), v = .5f - .5f * p.z / fmaxf(r, 1e-3f);
  return r > shows[min(int(v * SHOWS_V), SHOWS_V - 1) * SHOWS_U + min(int((u - floorf(u)) * SHOWS_U), SHOWS_U - 1)];
}
constexpr float ROOMS = 450;                                          // kg/m3 of the station, about
constexpr float THIN = 1e-4f;                                         // kg/m3: gas that one can see many cells deep into: there fewer will do
HD float wantedIn(float gas) { return gas > THIN ? 24.f : 5.f; }     // bits that there shall be in a cell
constexpr float DRAWN = .15f;                                         // what streams out of a gap one after the other lies so much closer together, in terms of Bits::was
HD float sownWide(float r) { return fmaxf(r / bp::RK, 1); }           // so many times as far from each other as in Bits::was are those that were sown, across the stream
__global__ void kSplit(Grid g, Bits b, const float* shows, uint32_t luck) {
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i >= b.many || b.at[i] == GONE || !(b.at[i] & FLOWING) || splits(b.at[i]) >= 60) return;
  const uint64_t at = b.at[i];
  const float3 share = shareOf(at), p = (share - f3(.5f)) * (g.cell * g.G), q = share * float(g.G);
  const float r = length(p);
  if (r > gridEnds(g.G, g.cell) || !showsAt(shows, p, r)) return;
  const float many = fmaxf(crowdAt(b, g.G, g.cell, q, true).many, .3f);
  const uint32_t c = cellAt(g.G, min(int(q.x), g.G - 1), min(int(q.y), g.G - 1), min(int(q.z), g.G - 1)), h = hash1(uint32_t(i) ^ luck);
  if (u01(h) >= wantedIn(g.rho[c] * unpack(g.tag[FLOWS][c])) / many - 1) return;
  const unsigned n = atomicAdd(b.born, 1u);
  if (n >= b.spare) return;
  const auto somewhere = [&](uint32_t k) { return f3(u01(hash1(h + k)), u01(hash1(h + k + 1)), u01(hash1(h + k + 2))) - f3(.5f); };
  const float3 off = somewhere(1) * (cbrtf(1 / many) * g.cell);  // km
  float3 was;
  if (sown(b, i)) {
    const float3 way = toStation(p) / fmaxf(r, 1e-3f), o = toStation(off);
    was = (o - way * (dot(o, way) * (1 - DRAWN))) / sownWide(r);
  } else was = somewhere(4) * cbrtf(roomOf(b, i, at));
  b.was[n] = builtIn(builtAt(b, i) + was, uint64_t(halved(b, i)) << 60 | (sown(b, i) ? Bits::SOWN : 0));
  b.at[b.laid + n] = placed(share + off / (g.cell * g.G), true, splits(at) + 1, h + 7), b.moves[b.laid + n] = b.moves[i], b.at[i] = at + (1ull << 3 * PLACE);
}
// What those that are sown know of where they came from: from which place on the hull, and when. What streams out of the same gap a little later was built close by: so
// what is uneven there gets drawn out along the stream. fast: km/s that this place wanders to and fro
__global__ void kSow(Grid g, Bits b, const float* shows, float t, float fast, uint32_t luck) {
  const Line line = myLine(g.G, 2);
  for (int z = 0; z < g.G; z++) {
    const uint32_t c = cellOf(line, z);
    const float gas = g.rho[c] * unpack(g.tag[FLOWS][c]);  // kg/m3
    if (gas < 3 * g.thin || b.count[c].flows) continue;
    const uint32_t h = hash1(c ^ luck);
    const float3 share = (f3(float(line.a), float(line.b), float(z)) + f3(u01(h), u01(hash1(h + 1)), u01(hash1(h + 2)))) / float(g.G), p = toStation((share - f3(.5f)) * (g.cell * g.G));
    const float r = length(p);
    if (r > gridEnds(g.G, g.cell) || !showsAt(shows, toGrid(p), r)) continue;
    const float many = gas > THIN ? 6 : .7f;  // so many here; they soon split
    const float3 way = p / fmaxf(r, 1e-3f);
    const float3 moves = f3(g.mx[c], g.my[c], g.mz[c]) / g.rho[c];
    const float out = fmaxf(r - bp::RK, 0), left = t - out / fmaxf(dot(toStation(moves), way), .2f * fast);  // s: when it came out
    const float wave = fabsf(fmodf(fmaxf(left, 0) * fast, 40) - 20), depth = fminf(r, bp::RK) * (1 - wave / 80);  // km
    const float room = gas / ROOMS * g.cell * g.cell * g.cell / fmaxf(many, 1), whole = b.size / 8;  // km3 of the station that one stands for
    for (int k = 0; k < many; k++) {
      const uint32_t l = hash1(h + 17 * k + 3);
      if (many < 1 && u01(l) > many) break;
      const unsigned n = atomicAdd(b.born, 1u);
      if (n >= b.spare) return;
      const float3 off = (f3(u01(hash1(l + 1)), u01(hash1(l + 2)), u01(hash1(l + 3))) - f3(.5f)) * (k ? 1.f : 0.f), o = toStation(off) * g.cell;  // cells; km
      b.was[n] = builtIn(way * depth + (o - way * (dot(o, way) * (1 - DRAWN))) / sownWide(r), Bits::SOWN);
      b.at[b.laid + n] = placed(share + off / float(g.G), true, int(clampf(log2f(whole * whole * whole / room) + u01(hash1(l + 4)), 0, 59)), l + 5), b.moves[b.laid + n] = packed(moves, b.fast);
    }
  }
}

// Where the blocks lie, so that there are about so many bits
inline std::vector<uint32_t> blocksFor(size_t many, float& size) {
  constexpr float CLOSE[Bits::HALVED] = {45, 10};  // km from the middle: nearer than this once, or twice. What comes from there ends up all over the cloud
  const auto lay = [&](float wide) {
    std::vector<uint32_t> all;
    const auto cut = [&](auto& self, int times, uint32_t x, uint32_t y, uint32_t z) -> void {
      const float side = wide / float(1 << times), half = .866f * side;
      const float far = length(f3(x + .5f, y + .5f, z + .5f) * side - f3(Bits::CORNER));
      if (far - half > bp::RK) return;
      if (times < Bits::HALVED && far < CLOSE[times]) {
        for (uint32_t n = 0; n < 8; n++) self(self, times + 1, 2 * x + (n & 1), 2 * y + (n >> 1 & 1), 2 * z + (n >> 2));
        return;
      }
      all.push_back(x | y << 10 | z << 20 | uint32_t(times) << 30);
    };
    const uint32_t n = uint32_t(ceilf(2 * Bits::CORNER / wide));
    for (uint32_t z = 0; z < n; z++)
      for (uint32_t y = 0; y < n; y++)
        for (uint32_t x = 0; x < n; x++) cut(cut, 0, x, y, z);
    return all;
  };
  float low = .65f, high = 27;  // km: a block that has been halved twice still has to be counted in 10 digits
  for (int i = 0; i < 12; i++) {
    const float wide = sqrtf(low * high);
    (lay(wide).size() * IN_BLOCK > many ? low : high) = wide;
  }
  return lay(size = high);
}
