// pieces.h - what the station breaks into, and how much of the view the pieces cover. Units: kg, m, s, K, J.
#pragma once
#include <algorithm>
#include <cmath>
#include "iron.h"

namespace pieces {
struct Choices {
  double tear = 1e6;     // J per m2 of steel torn through (thick, tough plate: 3e5 to 5e6)
  double fines = .7;     // the share of the mass in pieces smaller than L grows as (L / typical size)^fines
  double paint = .002;   // share of the mass that is paint, cables, cloth and the like, which chars and smokes above 700 K
  double soot = .15;     // share of that which ends as soot
  double drop = 3e-4;    // m: radius of the drops that boiled metal turns into
  double blob = .01;     // m: radius of the blobs of melt that boiling tears apart; quiet melt pulls itself into blobs of metres
};
// Grady's law: matter that is being pulled apart breaks into pieces so small that the energy of flying apart within one piece just pays for its tears.
// The energy to tear a section grows with the steel in it, just as the mass does, so the density of the structure drops out
inline double solid(const Choices& c, double rate) { return cbrt(24 * c.tear / 7850 / (rate * rate)); }
// Pa: what a body of steel plates in 5.7 % of the space holds when it is pulled apart at this rate (1/s). It is full of cracks to start from, and they need time to
// grow: the strength goes with the cube root of the rate (Grady), until all plates are at the end of their own strength
inline double strength(const Choices& c, double rate) { return .057 * std::min(1.2e8, cbrt(3 * 7850 * 5000. * c.tear * 2.1e11 * rate)); }
// the same as `solid` for melt, where only the skin of the liquid resists
inline double melt(double rate) { return cbrt(60 * 1.8 / (6800 * rate * rate)) / 2; }  // m: radius
// Share of the view that a layer lets through that was `layers` pieces thick when it tore at radius Rt and is now at R. One layer of plates that fly
// apart leaves gaps of 1 - (Rt/R)^2; a view through several needs a gap in each
inline double through(double layers, double Rt, double R) { return R <= Rt ? 0 : pow(1 - Rt * Rt / (R * R), std::max(1., layers)); }
// m2 per kg that drops of radius a put in the way
inline double drops(double a, double rho = 6800) { return .75 / (rho * a); }
inline double share(const Choices& c, double L, double typical) { return L >= typical ? 1 : pow(L / typical, c.fines); }
}  // namespace pieces
