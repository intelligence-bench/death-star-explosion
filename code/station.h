// station.h - lays the station onto the grid, and feeds in the energy of the reactor.
#pragma once
#include "grid.h"

struct Layout {
  float even = 0;    // kg/m3: only an even ball, for tests
  float hall = 0;    // km: the empty hall in its middle
  float uneven = 1;  // 1: some districts are heavier than others; the way out from the middle then crosses a sixth more or less, as the case may be; 0: none
  float seed = 0;    // where these districts lie is a matter of chance: every number stands for another station
};
// kg/m3. The station with nothing in it that one would have to guess: the same decks and machinery everywhere, the hall in the middle, and the bowl of the dish and
// the trench cut out of its surface, as one sees them in the film of 1977. The shaft that the torpedoes take is two metres wide, and the beams of the main gun
// need no more than some tens of metres: too narrow to matter
HD float plainAt(float3 p, float hall, float uneven, float seed) {
  constexpr float MEAN = 435;  // so that all of it weighs about reactor::MASS; kScale does the rest
  float3 out;
  if (length(p) < hall || bp::inside(p, out) <= 0) return 0;
  // The districts lie at an odd angle: else some way out from the middle would stay in one plane of their pattern, and be all heavy or all light
  const float3 q = f3(.36f * p.x + .48f * p.y - .8f * p.z, .6f * p.y - .8f * p.x, .48f * p.x + .64f * p.y + .6f * p.z);
  const auto varies = [&](float wide, float strong, float o) { return strong * (vnoise(q * (1 / wide) + f3(o, o + 311 * seed, o)) - .5f); };  // districts; then blocks, halls and tanks in them
  return MEAN * expf(uneven * (varies(14, 1.5f, 61.37f) + varies(5, .9f, 83.71f) + varies(2.1f, 1.1f, 27.13f) + varies(.9f, 1, 45.91f)));
}
// What lies in every cell at the start: the mean of `fine` looks along each side
__global__ void kStation(Grid g, Layout plan, float3 from, float srcR, int fine, float give) {
  const Line line = myLine(g.G, 2);
  for (int z = 0; z < g.G; z++) {
    const float3 low = f3(middleOf(g, line.a), middleOf(g, line.b), middleOf(g, z)) - f3(.5f * g.cell);
    float mass = 0, reactor = 0, armour = 0, born = 0;
    for (int n = 0; n < fine * fine * fine; n++) {
      const float3 p = toStation(low + f3(n % fine + .5f, n / fine % fine + .5f, n / (fine * fine) + .5f) * (g.cell / fine));
      const float r = length(p), rho = plan.even > 0 ? (r < bp::RK && r > plan.hall ? plan.even : 0.f) : plainAt(p, plan.hall, plan.uneven, plan.seed);
      if (rho <= 0) continue;
      float3 out;
      mass += rho, born += rho * r, reactor += bp::srcDist(p, from) < srcR ? rho : 0.f, armour += bp::inside(p, out) < 4 ? rho : 0.f;
    }
    if (mass <= 0) continue;
    const uint32_t i = cellOf(line, z);
    const float o = 1 / mass, rho = mass / (fine * fine * fine);
    g.rho[i] = rho, g.all[i] = g.heat[i] = rho * COLD;
    g.tag[REACTOR][i] = pack(reactor * o, .5f), g.tag[ARMOUR][i] = pack(armour * o, .5f), g.tag[BORN][i] = pack(born * o / bp::RK, .5f);
    g.fill[i] = 1 - give, g.tag[STRAIN][i] = pack(.5f, .5f);  // it can still give way a little
    // no two parts of it are equally strong: some have hangars and shafts running through them
    constexpr float PART = 1 / 3.f;  // 1/km
    g.tag[WHOLE][i] = pack(.6f + .4f * u01(hash3(int(floorf(low.x * PART)), int(floorf(low.y * PART)), int(floorf(low.z * PART)))), .5f);
  }
}

// Makes everything heavier by the same factor
__global__ void kScale(Grid g, float by) {
  const Line line = myLine(g.G, 2);
  for (int z = 0; z < g.G; z++) {
    const uint32_t i = cellOf(line, z);
    g.rho[i] *= by, g.all[i] *= by, g.heat[i] *= by;
  }
}

// How many cells of the reactor's region there are (less than srcR km from where it starts), and how much matter in them (kg/m3, summed up)
__global__ void kRegion(Grid g, float3 from, float srcR, double* sum) {
  const Line line = myLine(g.G, 2);
  double cells = 0, mass = 0;
  for (int z = 0; z < g.G; z++)
    if (bp::srcDist(placeOf(g, line.a, line.b, z), from) < srcR)
      cells += 1, mass += g.rho[cellOf(line, z)];
  if (cells > 0) atomicAdd(sum, cells), atomicAdd(sum + 1, mass);
}
// Adds matter of the reactor's own (kg/m3 in every cell of the region, at rest) that holds all the heat, MJ in every kg of it: gas between the
// walls and decks there. Without such matter the heat goes to all that is there, evenly
__global__ void kFeed(Grid g, float3 from, float srcR, float matter, float heat) {
  const Line line = myLine(g.G, 2);
  for (int z = 0; z < g.G; z++) {
    const float3 p = placeOf(g, line.a, line.b, z);
    if (bp::srcDist(p, from) >= srcR) continue;
    const uint32_t i = cellOf(line, z);
    const float was = g.rho[i], rho = was + matter;
    if (rho <= 0) continue;
    const float o = 1 / rho, more = matter > 0 ? matter * (COLD + heat) : rho * heat;
    if (matter > 0) {
      const float share[TAGS] = {1, 0, length(p) / bp::RK, heatShare(COLD), 1, 0, .5f};
#pragma unroll
      for (int k = 0; k < TAGS; k++) g.tag[k][i] = pack((was * unpack(g.tag[k][i]) + matter * share[k]) * o, .5f);
    }
    g.rho[i] = rho, g.all[i] += more, g.heat[i] += more, g.hot[i] += more;
    if (matter <= 0) g.hot[i] = g.heat[i], g.tag[FLOWS][i] = 65535;
  }
}
