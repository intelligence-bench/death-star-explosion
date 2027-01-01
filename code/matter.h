// matter.h - what the station is made of, from cold steel with rooms in it to plasma hotter than the middle of the Sun. One table for all of it:
// density (rooms included) and heat give temperature, pressure and how much of it is still drops. Units: kg, m, s, K, J.
#pragma once
#include <thread>
#include "iron.h"

namespace matter {
using iron::EV;
using iron::KB;
using iron::MA;
using iron::ME;
using iron::RS;
constexpr double RAD = 7.5657e-16;  // J/(m3 K4): light that is shut in
constexpr int Z = 26;
constexpr double CHI[Z] = {7.902, 16.199, 30.651, 54.91, 75.0, 98.99, 124.98, 151.06, 233.6, 262.1, 290.9, 330.8, 361.0,  // eV for every electron
    392.2, 456.2, 489.3, 1262.7, 1357.8, 1460., 1575.6, 1687., 1798.4, 1950.4, 2045.8, 8828., 9277.7};

struct Ions {
  double z, e;  // electrons per atom that are free; J/kg that took
};
inline Ions ions(double rho, double T) {  // Saha, as in iron.h, for all 26 electrons
  const double n = rho / MA, nq = 2 * pow(2 * M_PI * ME * KB * T / (iron::HP * iron::HP), 1.5), kT = KB * T / EV;
  const double lower = 1.44e-9 / pow(3 / (4 * M_PI * n), 1. / 3);
  double R[Z], cum[Z + 1];
  cum[0] = 0;
  for (int k = 0; k < Z; k++) {
    const double chi = std::max(.1 * CHI[k], CHI[k] - lower * (k + 1));
    R[k] = log(nq) + iron::lnU(std::min(k + 1, 2), T) - iron::lnU(std::min(k, 2), T) - chi / kT;
    cum[k + 1] = cum[k] + chi;
  }
  double lo = -60, hi = log(double(Z));
  Ions o{0, 0};
  for (int it = 0; it < 48; it++) {
    const double lz = .5 * (lo + hi), lne = log(n) + lz;
    double w[Z + 1], top = 0, s = 0, zz = 0, ee = 0;
    w[0] = 0;
    for (int k = 0; k < Z; k++) w[k + 1] = w[k] + R[k] - lne, top = std::max(top, w[k + 1]);
    for (int k = 0; k <= Z; k++) {
      const double q = exp(w[k] - top);
      s += q, zz += k * q, ee += q * (cum[k] * EV / MA + (k < 2 ? iron::excited(k, T) : 0));
    }
    o.z = zz / s, o.e = ee / s;
    (o.z > exp(lz) ? lo : hi) = lz;
  }
  return o;
}
struct State {
  double e, p, z, liquid;
};
inline State state(double rho, double T) {  // everything but the push of metal against metal
  State s{};
  double rv = rho;
  if (T < iron::Boil::T1) {
    const double sat = exp(iron::boil().lnP(T)) / (RS * T), rl = iron::liquidDensity(T);
    if (rho > sat && sat < rl) {
      const double x = std::min(1., (1 / rho - 1 / rl) / (1 / sat - 1 / rl));
      s.liquid = 1 - std::max(0., x);
      rv = sat;
    }
  }
  const Ions i = ions(rv, T);
  const double ev = iron::SUBLIME - RS * 298 + 1.5 * RS * (T - 298) + i.e + 1.5 * i.z * RS * T;
  s.e = (1 - s.liquid) * ev + s.liquid * iron::liquidEnergy(T) + RAD * T * T * T * T / rho;
  s.z = i.z * (1 - s.liquid);
  s.p = rv * RS * T * (1 + i.z) + RAD * T * T * T * T / 3;
  return s;
}

struct Table {
  static constexpr int NR = 141, NE = 241;
  static constexpr double R0 = -9, R1 = 5, E0 = 3, E1 = 15;  // log10
  std::vector<float> T, p, liq, z;                           // K; log10 Pa; share that is drops; free electrons per atom
  Table() : T(NR * NE), p(NR * NE), liq(NR * NE), z(NR * NE) {
    iron::boil();
    auto work = [&](int first) {
      for (int r = first; r < NR; r += 6) {
        const double rho = pow(10., R0 + (R1 - R0) * r / (NR - 1));
        double Tlo = 299;
        for (int k = 0; k < NE; k++) {
          const double e = pow(10., E0 + (E1 - E0) * k / (NE - 1));
          double lo = Tlo * .99, hi = std::min(1e12, std::max(400., Tlo * 40));
          for (int it = 0; it < 40; it++) {
            const double m = sqrt(lo * hi);
            (state(rho, m).e < e ? lo : hi) = m;
          }
          Tlo = lo;
          const State s = state(rho, lo);
          T[r * NE + k] = float(lo), p[r * NE + k] = float(log10(std::max(1e-30, s.p))), liq[r * NE + k] = float(s.liquid), z[r * NE + k] = float(s.z);
        }
      }
    };
    std::vector<std::thread> t;
    for (int i = 0; i < 6; i++) t.emplace_back(work, i);
    for (auto& x : t) x.join();
  }
  struct At {
    int i;
    double a, b;
  };
  At at(double rho, double e) const {
    const double r = std::min(std::max((log10(rho) - R0) / (R1 - R0) * (NR - 1), 0.), NR - 1.001), k = std::min(std::max((log10(std::max(e, 1.)) - E0) / (E1 - E0) * (NE - 1), 0.), NE - 1.001);
    return {int(r) * NE + int(k), r - int(r), k - int(k)};
  }
  static double mix(const std::vector<float>& v, const At& q) {
    return (v[q.i] * (1 - q.b) + v[q.i + 1] * q.b) * (1 - q.a) + (v[q.i + NE] * (1 - q.b) + v[q.i + NE + 1] * q.b) * q.a;
  }
};
inline const Table& table() {
  static const Table t;
  return t;
}
// Metal against metal: once the rooms are pressed out of it, steel hardly gives way any more. Hot metal takes more room, and gives way more easily up to
// its critical point near 9500 K; beyond that it is a dense gas whose atoms still get in each other's way. Squeezed beyond the density of cold steel,
// they resist however hot it is
inline double contact(double rho, double T) {
  auto push = [](double x) { return x > 1 ? 1.4e11 * (x - 1) * (1 + 2 * (x - 1)) : 0; };
  double p = push(rho / 7850);
  if (T < 9500) p = std::max(p, (1 - T / 9500) * push(rho / (T < 1811 ? 7850 - .37 * (T - 300) : iron::liquidDensity(T))));
  if (T > 8000) p = std::max(p, .12 * sqrt(std::min(1., 9500 / T)) * push(rho / 2500));
  return p;
}
}  // namespace matter
