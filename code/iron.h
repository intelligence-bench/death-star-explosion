// iron.h - what iron does when it is hot, from textbook numbers: how much heat it holds, how hard it pushes, when it boils, when it turns
// to fog, how brightly it glows. Steel is nearly all iron. Units: kg, m, s, K, J. Energy is counted from solid iron at 300 K.
#pragma once
#include <algorithm>
#include <cmath>
#include <vector>

namespace iron {
constexpr double KB = 1.380649e-23, EV = 1.602177e-19, ME = 9.10938e-31, HP = 6.62607e-34, CL = 2.99792458e8, SB = 5.670374e-8;
constexpr double MA = 55.845 * 1.660539e-27;  // kg, one atom
constexpr double RS = KB / MA;                // J/(kg K)
constexpr double SUBLIME = 7.45e6;            // J/kg, solid at 298 K to vapour at 298 K (416 kJ/mol)
constexpr int NION = 8;
constexpr double CHI[NION] = {7.902, 16.199, 30.651, 54.91, 75.0, 98.99, 124.98, 151.06};  // eV, to take one more electron away

// ---- the atoms' own inner states (partition functions; Fe I and Fe II after Irwin 1981 and Gray, the rest about 25)
inline double lerpTab(const double* x, const double* y, int n, double v) {
  if (v <= x[0]) return y[0];
  for (int i = 1; i < n; i++)
    if (v < x[i]) return y[i - 1] + (y[i] - y[i - 1]) * (v - x[i - 1]) / (x[i] - x[i - 1]);
  return y[n - 1];
}
inline double lnU(int z, double T) {
  static const double t[9] = {1000, 2000, 3000, 4000, 5040, 6000, 7200, 8500, 10000};
  static const double a[9] = {1.24, 1.30, 1.34, 1.39, 1.447, 1.53, 1.62, 1.74, 1.88}, b[9] = {1.40, 1.50, 1.56, 1.60, 1.63, 1.66, 1.70, 1.75, 1.80};
  const double l = log(10.);
  if (z == 0) return l * lerpTab(t, a, 9, T);
  if (z == 1) return l * lerpTab(t, b, 9, T);
  return l * 1.4;
}
inline double excited(int z, double T) {  // J/kg held by those states
  const double h = .02 * T;
  return RS * T * T * (lnU(z, T + h) - lnU(z, T - h)) / (2 * h);
}

// ---- liquid
inline double liquidEnergy(double T) {  // J/kg above solid at 300 K; melts at 1811 K for 247 kJ/kg
  if (T < 1811) return 1.05e6 * std::max(0., (T - 300) / 1511) + (T > 1750 ? .247e6 * (T - 1750) / 61 : 0);
  return 1.297e6 + 825 * (T - 1811);
}
inline double liquidDensity(double T) { return std::max(1500., 7020 - .7 * std::max(0., T - 1811)); }

// ---- vapour: how many electrons each atom has lost, and the energy that took (Saha)
struct Ions {
  double z = 0, e = 0;  // electrons per atom; J/kg
};
inline Ions ions(double rho, double T) {
  const double n = rho / MA, nq = 2 * pow(2 * M_PI * ME * KB * T / (HP * HP), 1.5), kT = KB * T / EV;
  const double lower = 1.44e-9 / pow(3 / (4 * M_PI * n), 1. / 3);  // eV: in dense gas the neighbours help to pull electrons off
  double R[NION], cum[NION + 1];
  cum[0] = 0;
  for (int k = 0; k < NION; k++) {
    const double chi = std::max(.1 * CHI[k], CHI[k] - lower * (k + 1));
    R[k] = log(nq) + lnU(k + 1, T) - lnU(k, T) - chi / kT;
    cum[k + 1] = cum[k] + chi;
  }
  double lo = -60, hi = log(double(NION));
  Ions o;
  for (int it = 0; it < 60; it++) {
    const double lz = .5 * (lo + hi), lne = log(n) + lz;
    double w[NION + 1], top = 0, s = 0, zz = 0, ee = 0;
    w[0] = 0;
    for (int k = 0; k < NION; k++) w[k + 1] = w[k] + R[k] - lne, top = std::max(top, w[k + 1]);
    for (int k = 0; k <= NION; k++) {
      const double q = exp(w[k] - top);
      s += q, zz += k * q, ee += q * (cum[k] * EV / MA + (k < 2 ? excited(k, T) : 0));
    }
    zz /= s, ee /= s;
    o.z = zz, o.e = ee;
    if (zz > exp(lz)) lo = lz;
    else hi = lz;
  }
  return o;
}

// ---- where vapour and liquid balance (Clausius-Clapeyron from the boiling point, 3134 K at one atmosphere)
inline double latent(double T) {
  const double hv = SUBLIME + 2.5 * RS * (T - 298) + excited(0, T);
  return std::max(.3e6, hv - liquidEnergy(T));
}
struct Boil {
  static constexpr int N = 2000;
  static constexpr double T0 = 700, T1 = 9600;
  double lp[N];
  Boil() {
    const double h = (T1 - T0) / (N - 1);
    const int b = int((3134 - T0) / h);
    auto f = [&](double T) { return latent(T) / (RS * T * T); };
    lp[b] = log(101325.);
    for (int i = b + 1; i < N; i++) lp[i] = lp[i - 1] + h * f(T0 + (i - .5) * h);
    for (int i = b - 1; i >= 0; i--) lp[i] = lp[i + 1] - h * f(T0 + (i + .5) * h);
  }
  double lnP(double T) const {
    const double q = std::min(std::max((T - T0) / (T1 - T0) * (N - 1), 0.), N - 1.001);
    const int i = int(q);
    return lp[i] + (lp[i + 1] - lp[i]) * (q - i);
  }
};
inline const Boil& boil() {
  static const Boil b;
  return b;
}

// ---- everything at a density (all of it, drops included) and a temperature
struct State {
  double e, p, z, liquid;  // J/kg, Pa, electrons per atom, share that is drops
};
inline State state(double rho, double T) {
  State s{};
  double rv = rho;
  if (T < Boil::T1) {
    const double sat = exp(boil().lnP(T)) / (RS * T), rl = liquidDensity(T);
    if (rho > sat && sat < rl) {
      // vapour fills what the drops leave free
      const double x = std::min(1., (1 / rho - 1 / rl) / (1 / sat - 1 / rl));  // share that is vapour
      s.liquid = 1 - std::max(0., x);
      rv = sat;
    }
  }
  const Ions i = ions(rv, T);
  const double ev = SUBLIME - RS * 298 + 1.5 * RS * (T - 298) + i.e + 1.5 * i.z * RS * T;
  s.e = (1 - s.liquid) * ev + s.liquid * liquidEnergy(T);
  s.z = i.z * (1 - s.liquid);
  s.p = rv * RS * T * (1 + i.z);
  return s;
}

// ---- the same the other way round, as tables for the simulation: density and energy give heat, pressure and speed of sound
struct Table {
  static constexpr int NR = 141, NE = 181;
  static constexpr float R0 = -10, R1 = 4, E0 = 5.0f, E1 = 9.5f;  // log10 of kg/m3 and J/kg
  std::vector<float> T, g, c;  // K; pressure / (density * energy); (speed of sound)^2 / energy
  std::vector<float> liq;
  Table() : T(NR * NE), g(NR * NE), c(NR * NE), liq(NR * NE) {
    for (int r = 0; r < NR; r++) {
      const double rho = pow(10., R0 + (R1 - R0) * r / (NR - 1));
      double Tlo = 300;
      for (int k = 0; k < NE; k++) {
        const double e = pow(10., E0 + (E1 - E0) * k / (NE - 1));
        double lo = Tlo * .98, hi = 3e6;
        for (int it = 0; it < 46; it++) {
          const double m = sqrt(lo * hi);
          (state(rho, m).e < e ? lo : hi) = m;
        }
        Tlo = lo;
        const State s = state(rho, lo);
        T[r * NE + k] = float(lo);
        g[r * NE + k] = float(s.p / (rho * e));
        liq[r * NE + k] = float(s.liquid);
      }
    }
    // c2 = dp/drho at constant e + p/rho2 * dp/de
    auto P = [&](int r, int k) { return double(g[r * NE + k]) * pow(10., R0 + (R1 - R0) * r / (NR - 1)) * pow(10., E0 + (E1 - E0) * k / (NE - 1)); };
    for (int r = 0; r < NR; r++)
      for (int k = 0; k < NE; k++) {
        const int a = std::max(0, r - 1), b = std::min(NR - 1, r + 1), d = std::max(0, k - 1), f = std::min(NE - 1, k + 1);
        const double lr = log(10.) * (R1 - R0) / (NR - 1), le = log(10.) * (E1 - E0) / (NE - 1);
        const double p = P(r, k), rho = pow(10., R0 + (R1 - R0) * r / (NR - 1)), e = pow(10., E0 + (E1 - E0) * k / (NE - 1));
        const double dr = p > 0 ? (P(b, k) - P(a, k)) / ((b - a) * lr) / rho : 0, de = p > 0 ? (P(r, f) - P(r, d)) / ((f - d) * le) / e : 0;
        c[r * NE + k] = float(std::max(1e-4, (dr + p / (rho * rho) * de) / e));
      }
  }
};

// ---- light
inline double planck(double nm, double T) {  // W/(m2 sr m)
  const double l = nm * 1e-9, x = HP * CL / (l * KB * T);
  return 2 * HP * CL * CL / (l * l * l * l * l) / (exp(std::min(x, 700.)) - 1);
}
// the eye's response (CIE 1931, the usual fits by Wyman, Sloan and Shirley)
inline void cie(double nm, double* xyz) {
  auto g = [](double x, double m, double a, double b) {
    const double t = (x - m) / (x < m ? a : b);
    return exp(-.5 * t * t);
  };
  xyz[0] = 1.056 * g(nm, 599.8, 37.9, 31.0) + .362 * g(nm, 442.0, 16.0, 26.7) - .065 * g(nm, 501.1, 20.4, 26.2);
  xyz[1] = .821 * g(nm, 568.8, 46.9, 40.5) + .286 * g(nm, 530.9, 16.3, 31.1);
  xyz[2] = 1.217 * g(nm, 437.0, 11.8, 36.0) + .681 * g(nm, 459.0, 26.0, 13.8);
}
// linear red, green, blue of a surface at T that shines as strongly as anything can (cd/m2; daylight at 5778 K comes out white)
inline void glow(double T, double* rgb) {
  double X[3] = {}, c[3];
  for (double nm = 380; nm <= 780; nm += 5) {
    cie(nm, c);
    const double b = planck(nm, T) * 5e-9 * 683;
    for (int k = 0; k < 3; k++) X[k] += b * c[k];
  }
  rgb[0] = 3.2406 * X[0] - 1.5372 * X[1] - .4986 * X[2];
  rgb[1] = -.9689 * X[0] + 1.8758 * X[1] + .0415 * X[2];
  rgb[2] = .0557 * X[0] - .2040 * X[1] + 1.0570 * X[2];
}
inline double luminance(double T) {
  double y = 0, c[3];
  for (double nm = 380; nm <= 780; nm += 5) {
    cie(nm, c);
    y += planck(nm, T) * 5e-9 * 683 * c[1];
  }
  return y;
}
}  // namespace iron
