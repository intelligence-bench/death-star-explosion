// steel.h - what the station is made of, as tables on the card: density and heat give pressure and speed of sound. Everything in the tables
// comes from matter.h, so a change there needs no change here. An ideal gas can take its place for tests.
#pragma once
#include "grid.h"
#include "matter.h"
#include "scorch.h"

struct Steel {
  static constexpr int NR = matter::Table::NR, NE = matter::Table::NE, NP = 241;
  static constexpr float PER_R = 10, PER_E = 20,
                         PER_P = 160;  // steps for every factor of ten in density, in heat, and in the density of packed metal
  static constexpr float GIVE = .03f;  // by this share the structure can be pressed together before it breaks
  static constexpr float HARDEN = .5f;  // how it gets harder as it is pressed
  const float* push;                   // log2 of pressure / (density x heat), without the push of metal against metal
  const float* contact;                // MPa: that push, in finer steps, from 1000 kg/m3 up
  const float *T, *liquid;             // K; share that is not gas
  float holds;                         // MPa: what it takes to press the unbroken structure together, 0: nothing
  float pulls;                         // MPa: what it takes to pull it apart
};

struct Patch {
  float v, byRow, byCol;  // a value between four entries of a table, and how it changes with every step along both sides
};
HD Patch patch(const float* t, int rows, float row, float col) {
  const int i = int(fminf(row, rows - 1.001f)), j = int(col);
  const float a = row - i, b = col - j, *q = t + i * Steel::NE + j;
  const float lo = q[0] + (q[1] - q[0]) * b, hi = q[Steel::NE] + (q[Steel::NE + 1] - q[Steel::NE]) * b;
  return {lo + (hi - lo) * a, hi - lo, (q[1] - q[0]) * (1 - a) + (q[Steel::NE + 1] - q[Steel::NE]) * a};
}
constexpr float LG = .30103f, LOG = .4342945f;  // log10 of 2 and of e
HD float rowOf(float rho) { return clampf((log2f(rho) * LG + 9) * Steel::PER_R, 0, Steel::NR - 1.001f); }
HD float colOf(float e) { return clampf((log2f(e) * LG + 3) * Steel::PER_E, 0, Steel::NE - 1.001f); }

struct Push {
  float p, c2, gas;  // MPa; square of the speed of sound, km2/s2; share of the pressure that comes from what flows
};
// What flows in a cell: it fills the room that the lumps leave
struct Flowing {
  float rho, e;  // kg/m3 in that room; MJ/kg
  float room;    // share of the cell
};
HD Flowing flowing(float rho, float flows, float hot) {
  const float room = fmaxf(1 - (1 - flows) * rho / 7850, .05f);
  return {flows * rho / room, hot / flows, room};
}
struct Built {  // what is left of the structure in a cell
  float fill, whole, strain;  // see Grid::fill and the tags WHOLE and STRAIN
};
// What it takes to press the structure together further, MPa, when at its tightest its lumps have filled `most` of the space with steel. Loose parts hold
// nothing
HD float hardness(const Steel& s, float most) {
  constexpr float LOOSE = .005f;
  const float room = 1 - fminf(most, .8f);
  return s.holds * powf(most / .057f, Steel::HARDEN) / (room * room) * clampf(most / LOOSE - 1, 0, 1);
}
// How close it is to that: 1, or less than 0 where it is being pulled apart. What has not broken yet knows how far it has given way; how full its cell is does
// not tell, for at its edges cells are only partly full. Rubble pushes back when it is pressed as tight again as it ever was
HD float loadOf(const Built& b) { return fminf(b.whole > 0 ? 2 * b.strain - 1 : 1 + (b.fill - 1) / Steel::GIVE, 1); }
HD bool tears(const Steel& s, const Built& b) { return loadOf(b) * s.holds < -s.pulls * b.whole; }
// e: MJ in every kg of all matter; hot: what of that is in what flows; flows: see Tag
struct Frame {
  float push, stiff;  // MPa: how the structure pushes back when it is pressed, or pulls (< 0); how that grows with ln(density)
  float shear;        // MPa: what it takes to stretch it sideways while it is pressed: it sticks together, and its parts rub against each other
};
DV Frame frameOf(const Steel& s, float rho, float e, float flows, float hot, const Built& b) {
  if (s.holds <= 0 || b.fill <= 0 || flows >= 1 || tears(s, b)) return {0, 0, 0};
  // The structure pushes back once it is pressed tighter than ever before, by a little; when it opens up again it is only rubble. As long as it is
  // whole it also resists being pulled apart
  constexpr float RUBS = .6f;
  const float T = patch(s.T, Steel::NR, rowOf(rho), colOf(fmaxf(e - hot, 0) / (1 - flows))).v, firm = (1 - flows) * scorch::soft(T),
              hard = firm * hardness(s, (1 - flows) * rho / (7850 * b.fill)) * fminf(b.fill, 1), load = loadOf(b), push = hard * load;
  return {push, hard * (b.whole > 0 ? 1 : load) / Steel::GIVE, .667f * (firm * s.pulls * b.whole + RUBS * fmaxf(push, 0))};
}
DV Push pushOf(const Steel& s, float rho, float e, float flows, float hot, const Built& b) {
  float p = 0, byRho = 0;  // pressure, and its change with ln(density) while nothing gives off heat
  if (flows > 0 && hot > 0) {
    const Flowing f = flowing(rho, flows, hot);
    const Patch q = patch(s.push, Steel::NR, rowOf(f.rho), colOf(f.e));
    p = exp2f(q.v) * f.rho * f.e;  // beyond the ends of the table pressure goes on in step with density and heat
    byRho = p * (1 + q.byRow * Steel::PER_R * LG) / f.room + p / (rho * hot) * p * (1 + q.byCol * Steel::PER_E * LG);
  }
  const float gas = p;
  if (rho > 1000) {
    const Patch d = patch(s.contact, Steel::NP, (log2f(rho) * LG - 3) * Steel::PER_P, colOf(e));
    p += d.v, byRho += d.byRow * Steel::PER_P * LOG + p / (rho * e) * d.byCol * Steel::PER_E * LOG;
  }
  const Frame f = frameOf(s, rho, e, flows, hot, b);
  p += f.push, byRho += f.stiff;
  return {p, fmaxf(1e-6f, fmaxf(byRho, 1.1f * p) / rho), gas <= 0 ? 0.f : p > gas ? gas / p : 1.f};
}

// ---- filling the tables
inline const float* onCard(const std::vector<float>& v) {
  float* p = reserve<float>(v.size());
  send(p, v.data(), v.size());
  return p;
}
inline Steel realSteel(float holds, float pulls) {
  using matter::Table;
  const Table& t = matter::table();
  std::vector<float> push(t.p.size()), contact(size_t(Steel::NP) * Steel::NE);
  for (int k = 0; k < Steel::NE; k++) {
    const double e = pow(10., Table::E0 + k / double(Steel::PER_E));  // J/kg
    for (int r = 0; r < Steel::NR; r++)
      push[r * Steel::NE + k] = float(log2(pow(10., t.p[r * Steel::NE + k]) / (pow(10., Table::R0 + r / double(Steel::PER_R)) * e)));
    for (int r = 0; r < Steel::NP; r++) {
      const double rho = pow(10., 3 + r / double(Steel::PER_P));
      contact[r * Steel::NE + k] = float(1e-6 * matter::contact(rho, Table::mix(t.T, t.at(rho, e))));
    }
  }
  return {onCard(push), onCard(contact), onCard(t.T), onCard(t.liq), holds, pulls};
}
inline Steel idealGas(float gamma) {
  const size_t n = size_t(Steel::NR) * Steel::NE;
  return {onCard(std::vector<float>(n, log2f(gamma - 1))), onCard(std::vector<float>(size_t(Steel::NP) * Steel::NE, 0.f)),
      onCard(std::vector<float>(n, 300.f)), onCard(std::vector<float>(n, 0.f)), 0, 0};
}
