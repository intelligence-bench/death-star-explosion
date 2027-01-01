// fire.h - what the station holds besides steel, and what becomes of it: air that burns, mist, smoke and dust. Units: kg, m, s, K, J.
#pragma once
#include <algorithm>
#include <cmath>

namespace fire {
constexpr double ROOMS = 2.0e15, AIR = .9, OXYGEN = .2314;  // m3 of rooms; kg of air in every m3 of them; share of it that is oxygen
constexpr double PER_KG = 13.1e6, PER_KG_IRON = 17e6;       // J that a kg of oxygen gives with plastics (all much the same) and with iron
// What else there is, as shares of the mass: from the lists of what real ships are made of, scaled down as nearly all here is steel. Each could be off
// by a factor of three
struct Stores {
  double water = .01, plastic = .005, mineral = .003, paint = .0015, ammunition = .001;
  double damp = .008;  // share of the air that is water vapour
  double soot = .1;    // share of the plastic that burns badly enough to end as soot
  double fine() const { return mineral + paint + soot * plastic; }  // of the mass of rooms that are pressed flat or burn out: ends as fine dust
};
inline double air() { return ROOMS * AIR; }
inline double most() { return air() * OXYGEN * PER_KG; }  // J if all of the oxygen burns something
// m2 of cover per kg of grains of radius r (m); measured and calculated alike: finer is thicker, down to a fraction of the wavelength of light
inline double iron(double r) { return std::min(1740., 138 / (r * 1e6)); }
constexpr double SOOT = 7000, ICE = 1200, FINES = 150;  // soot; frozen fog of a micrometre; mineral and paint dust of some micrometres
// Smoke grains grow by running into each other: radius after they have been packed at rho (kg/m3 of smoke) for t (s)
inline double grain(double rho_t) { return pow(3.1e-16 * rho_t, .4); }
// The station's own air and steam that has run ahead of the outer wreck t s after the hull has opened, kg per m2. How fast its edge
// flies, m/s: air of 300 K gets no faster than sqrt(2 x 1005 J/kg K x 300 K) in empty space, and what the blast has pushed ahead of it, with u m/s, has that as well
inline double ahead(double t, bool hot) { return hot ? 700 * pow(t, .34) : 115 * sqrt(t); }
inline double edge(double u) { return hypot(777, u); }
constexpr double FREEZES = 2e25;  // J: from there on the water is too hot to freeze
}  // namespace fire
