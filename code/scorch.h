// scorch.h - what hot gas does to the steel that it meets: it softens it, blows it away from outside, and seeps into it as long as it stands there as a wall.
// Units: kg, m, s, K, J.
#pragma once
#include <cmath>
#ifndef HD
#define HD inline
#endif

namespace scorch {
// J/kg: with that much heat (counted from 300 K) steel begins to melt, and with that much it has melted
constexpr float SOLID = 1.05e6f, MELTED = 1.297e6f;
constexpr float MELTING = 1811;  // K
// Share of its strength that hot steel still has when it is pressed for seconds, as in a rolling mill: 100 MPa at 1273 K, 45 MPa at 1473 K. (Under a load that
// lasts for an hour, as in a burning building, it is down to half at 870 K.)
HD float soft(float T) { return 1 / (1 + expf((T - 1326) / 145)); }
// Pa: harder than that, pressed wreck gives way like dough. Half of it is steel, which does so at 3.5e8 Pa while it is cold. As long as gas pushes harder, it
// squeezes every gap shut and only gets at the wreck when that falls: a bomb, too, swells first, and its case splits once the pressure is down to that
HD float yields(float T) { return 1.7e8f * soft(T); }
HD float parts(float push, float T) { return fminf(fmaxf(2 - push / fmaxf(yields(T), 1), 0), 1); }  // share of the gaps that are open

// ---- m2 of its outside for every kg of a piece `size` m wide
// With that of the smaller pieces that come with each large one (pieces.h: fines), counting those that gas eats up within half a metre
HD float outsides(float size) { return 2.5e-5f * powf(300 / size, .7f); }

struct Gas {
  float T, push, holds, rho;  // K; Pa; J and kg in every m3
};
// J in every m3 that it can give to steel that melts: no more than cools it down to that itself. Spray of molten steel holds much heat and gives little
HD float gives(const Gas& g) { return fmaxf(g.holds - g.rho * MELTED, 0); }
// J that it takes to be rid of a kg of steel that holds `warm` J/kg: once it is molten the wind sweeps it off; the hotter the gas, the more of it boils first
HD float costs(const Gas& g, float warm) { return fmaxf(MELTED - warm, 1e5f) + 3e5f + 4e6f * fminf(fmaxf(g.T - 3100, 0) / 3000, 1); }
// kg that a m2 of the outside loses in a second to the light of the gas around it; but only as much as at 4000 K, for hotter gas boils so much off the steel that
// no more light gets through that
HD float glares(const Gas& g, float warm) {
  const float t = fminf(g.T, 4000) * 1e-3f, own = MELTING * 1e-3f;
  return g.T < MELTING ? 0 : .5f * 5.67e4f * (t * t * t * t - own * own * own * own) / costs(g, warm);
}
// and to gas that streams past it with `rush` m/s: steel takes up a thousandth of the heat that goes past it (.0004 to .003, going by what laws measured on smaller
// things say about things so large), and less the more comes off it and keeps the gas away
HD float sweeps(const Gas& g, float warm, float rush) {
  const float cost = costs(g, warm), off = fmaxf(gives(g) / g.rho / cost, 1e-3f);
  return g.T < MELTING ? 0 : .0012f * rush * gives(g) * logf(1 + off) / off / cost;
}
// kg behind every m2 of a wall of wreck that melt in a second because gas seeps in between the flattened decks. What pushes the wall pushes the gas into it, too:
// so much in all over DEEP m of wreck, against plates of PLATE m (Ergun's law for beds of rubble). It makes a few m/s at most, and all the heat stays there. Pieces
// that drift along with the gas have no such push behind them, and as it falls they breathe out. tight: kg/m3 of the wall; warm: J in every kg of the steel
constexpr float PLATE = .1f, DEEP = 5000;
HD float seeps(const Gas& g, float tight, float warm) {
  const float room = fmaxf(1 - tight / 7850, .02f);  // share of it that is not steel
  return g.T < MELTING ? 0 : (gives(g) + g.push) * sqrtf(g.push / DEEP / g.rho * 3 * PLATE * room * room * room / (1.75f * (1 - room))) / fmaxf(MELTED - warm, 1e5f);
}
// How much a layer of pieces holds up gas that streams between them, as a multiple of half rho w2: it has to squeeze through the narrowest of the gaps, and
// loses its motion behind every piece. open: share of the cross-section; w: speed, spread over all of it
HD float hinders(float open) {
  const float x = (1 - open) / (.7f * open + 1e-9f);
  return x * x + .5f * (1 - open);
}
}  // namespace scorch
