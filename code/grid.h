// grid.h - the grid: what its cells hold, where a cell lies in memory, and how threads share the work. One thread takes one whole line of
// cells and changes it in place, so there is no second copy of the grid: 47 bytes a cell are all that is needed. Units in all files of this
// folder: km, s, kg/m3, km/s; energies in MJ/kg (= km2/s2) or MJ/m3, pressures in MPa (= kg/m3 km2/s2).
//   Every cell holds two things that move together, each with its own heat: lumps, steel in plates, decks and wreckage; and what flows, gas and melt. All that
// has melted flows at once: the wind of the gas would tear it to drops within some 5 s for 3.2e24 J.
#pragma once
#include "blueprint.h"
#include "run.h"

// Amounts that every bit of matter carries along, as shares from 0 to 1 (HOTTEST: see heatShare)
enum Tag {
  REACTOR,
  ARMOUR,
  BORN,
  HOTTEST,
  FLOWS,
  WHOLE,
  STRAIN,
  TAGS
};  // from the reactor, from the armour, where it started (1 = 80 km), highest heat of what flows (times its share), share that flows, how much of its
    // strength against being pulled apart is left, how far it has given way since it was built (.5: not at all; 1: pressed as far as it can bear, 0: pulled)

struct Grid {
  int G;                      // cells a side: a multiple of 16, at most 1280
  float cell;                 // km: how wide a cell is now
  float grow;                 // km/s by which a cell gets wider; so a face moves with this times its distance from the middle in cells
  float thin;                 // kg/m3: cells with less than this are empty
  float *rho, *mx, *my, *mz;  // kg/m3; momentum, kg/m3 km/s
  float *all, *heat, *hot;    // MJ/m3: all energy; heat alone; the heat of what flows
  float* fill;                // share of the space here that the lumps would fill if they lay as tight as they ever have; gas between them does not count
  uint16_t* tag[TAGS];
  uint8_t* shock;  // bit 0, 1, 2: a shock runs along x, y, z here
  int16_t* ahead[3];  // how far gas has got ahead of everything else here since bits.h last asked, in STEPS_IN-ths of a cell; none if nobody asks
  uint8_t* stirred;   // 1: something has moved or flowed since then in this area of AREA x AREA x AREA cells (areaAt)
};
constexpr int AREA = 8;
HD uint32_t areaAt(int G, int x, int y, int z) { return (uint32_t(z / AREA) * (G / AREA) + y / AREA) * (G / AREA) + x / AREA; }
constexpr float STEPS_IN = 2048;
constexpr double BYTES = 8 * 4 + TAGS * 2 + 1;  // a cell
constexpr float COLD = 1e-3f;                   // MJ/kg: nothing is colder than this (301 K; matter.h counts from 300 K)
constexpr float SOLID = 1.05f, MELTS = .247f;   // MJ/kg: with that much heat steel begins to melt, and that much more it takes (as in scorch.h)
constexpr float LIQUID = 2.4f;                  // MJ/kg: what has more than that boils

// Cells lie in memory in bricks of 4 x 4 x 2, so that threads side by side find their cells side by side, whichever way their lines run
HD uint32_t cellAt(int G, int x, int y, int z) {
  return (uint32_t(x & 3) | uint32_t(y & 3) << 2 | uint32_t(z & 1) << 4) +
         32u * (uint32_t(x >> 2) + uint32_t(G >> 2) * (uint32_t(y >> 2) + uint32_t(G >> 2) * uint32_t(z >> 1)));
}
// The line a thread works on; axis: which way it runs. Lines are dealt out in squares of 16 x 16
struct Line {
  int G, axis, a, b;
};
DV Line myLine(int G, int axis) {
  const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x, square = i >> 8;
  return {G, axis, int(square % (G / 16)) * 16 + int(i & 15), int(square / (G / 16)) * 16 + int((i >> 4) & 15)};
}
HD uint32_t cellOf(const Line& l, int j) {
  return l.axis == 0 ? cellAt(l.G, j, l.a, l.b) : l.axis == 1 ? cellAt(l.G, l.a, j, l.b) : cellAt(l.G, l.a, l.b, j);
}
HD float middleOf(const Grid& g, int k) { return (k + .5f - .5f * g.G) * g.cell; }  // km from the middle of the grid

// The grid stands at a slant to the station. However fine it is, what moves along its lines gets on a little differently from what moves across them, and hot gas
// breaks out along its diagonals first: so none of its lines may lie level or upright in a picture, and the film's camera looks along one of the diagonals.
// Places and speeds as the grid counts them, from those of the station (whose poles lie on z), and the other way round
HD float3 toGrid(float3 p) {
  return f3(-.1324167f * p.x + .9081768f * p.y + .3970904f * p.z, .6820724f * p.x - .2071944f * p.y + .7013185f * p.z, .7191961f * p.x + .3637107f * p.y - .5920063f * p.z);
}
HD float3 toStation(float3 p) {
  return f3(-.1324167f * p.x + .6820724f * p.y + .7191961f * p.z, .9081768f * p.x - .2071944f * p.y + .3637107f * p.z, .3970904f * p.x + .7013185f * p.y - .5920063f * p.z);
}
HD float3 placeOf(const Grid& g, int x, int y, int z) { return toStation(f3(middleOf(g, x), middleOf(g, y), middleOf(g, z))); }  // the middle of a cell

// Heat ranges widely, so its logarithm is carried; where matter mixes, that gives the geometric mean
HD float heatShare(float e) { return clampf((log2f(e) + 10) / 44, 0, 1); }  // MJ/kg, from 0.001 to 1.7e10
HD float heatFrom(float s) { return exp2f(s * 44 - 10); }
// Shares are kept in 16 bits, the finer the closer they are to 0 or 1: within a hundredth even of a ten millionth. A trace of gas in a cell full of wreck holds a
// lot of heat, which is kept exactly; if the gas itself were counted in even steps, it would be rounded to a tenth of itself now and then, and be ten times as hot
HD float ofSteps(float n) { return n * n * n * float(.5 / 32767. / 32767. / 32767.); }
HD float unpack(uint16_t v) { return v & 0x8000 ? 1 - ofSteps(65535 - v) : ofSteps(v); }
HD uint16_t pack(float share, float luck) {  // luck, 0 to 1: rounds up or down so that the mean stays right
  const float x = clampf(share, 0, 1), y = fminf(x, 1 - x), n = fminf(floorf(32767 * cbrtf(2 * y)), 32766), low = ofSteps(n);
  const uint16_t steps = uint16_t(n + (y - low > luck * (ofSteps(n + 1) - low) ? 1 : 0));
  return x > .5f ? 65535 - steps : steps;
}
