// reactor.h - what goes off. Nobody knows what the reactor is: all that is taken for granted is how much energy it lets go, in an empty hall in the middle.
// Everything else follows from that. Units: kg, m, s, J.
#pragma once
#include <algorithm>
#include <cmath>

namespace reactor {
constexpr double HALL = 8e3;       // m: radius of the hall; a tenth of the station, as in the plan of it that the film of 1977 shows
constexpr double MASS = 9.91e17;   // kg: of the station
// kg of gas that holds the energy at first. Its light boils the walls around it until that gas has cooled so far that it hardly gets any further: light goes
// with the 4th power of the heat, so that is some 800 MJ/kg for 3.2e24 J, and grows with the 4th root of the energy. At most a twentieth of the station.
// It hardly matters: a second later the blast has heated far more than that by running over it
inline double gas(double E) { return std::min(MASS / 20, E / (8e8 * pow(E / 3.2e24, .25))); }
// s: so long sound takes to cross the hall in that gas, at most as fast as sound in pure light. Whatever the reactor does within that time comes to the same
inline double takes(double E) { return HALL / std::min(1.7e8, sqrt(1.3 * .3 * E / gas(E))); }
// m/s: how fast the wreck flies, about, for things that depend on it only a little: a twentieth of the energy becomes motion at 1e22 J, two fifths at 3.2e24 J,
// three quarters at 1e26 J
inline double flies(double E) {
  const double y = pow(E / MASS / 8.5e6, .43);
  return sqrt(2 * y / (1 + y) * E / MASS);
}
}  // namespace reactor
