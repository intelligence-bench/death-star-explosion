// report.h - what one gets to see of it: the sums over the whole grid, and files with what is where.
#pragma once
#include "step.h"
#include <string>

constexpr float OUTSIDE = 84;  // km from the middle: well outside the station as it was
constexpr float GLOWING = .35f;  // MJ/kg: lumps with more than this are above 800 K
// ...; DISH, BACK: steel that never melted, on the dish's side and on the other, and its energy of motion
enum Sum { MASS, MOTION, HEAT, ALL, OUT, EVER_SOLID, EVER_MOLTEN, EVER_VAPOUR, GLOWS, GAS, PX, PY, PZ, DISH, DISH_MOVES, BACK, BACK_MOVES, SUMS };

// kg/m3 or MJ/m3 (P: kg/m3 km/s), summed over all cells
__global__ void kSums(Grid g, Steel steel, double* sum, unsigned* fastest) {
  const Line line = myLine(g.G, 2);
  double s[SUMS] = {};
  const float3 toDish = bp::dirLL(bp::DLAT, bp::DLON);
  float best = 0;
  for (int z = 0; z < g.G; z++) {
    const uint32_t i = cellOf(line, z);
    const float r = g.rho[i];
    if (r <= 0) continue;
    const float3 m = toStation(f3(g.mx[i], g.my[i], g.mz[i]));
    const float motion = .5f * dot(m, m) / r, heat = heatOf(r, g.all[i], motion, g.heat[i]), flows = unpack(g.tag[FLOWS][i]),
                hot = hotOf(flows, g.hot[i], g.heat[i], heat);
    s[MASS] += r, s[MOTION] += motion, s[HEAT] += heat, s[ALL] += g.all[i], s[PX] += m.x, s[PY] += m.y, s[PZ] += m.z;
    const float3 p = placeOf(g, line.a, line.b, z);
    if (length(p) > OUTSIDE) s[OUT] += r;
    if (flows < 1) {
      const float solid = (1 - flows) * r;
      s[EVER_SOLID] += solid, s[GLOWS] += heat - hot > GLOWING * solid ? solid : 0;
      const bool dish = dot(p, toDish) > 0;
      s[dish ? DISH : BACK] += solid, s[dish ? DISH_MOVES : BACK_MOVES] += solid * motion / r;
    }
    if (flows > 0) {
      const Flowing f = flowing(r, flows, hot / r);
      s[fmaxf(f.e, heatFrom(unpack(g.tag[HOTTEST][i]) / flows)) < LIQUID ? EVER_MOLTEN : EVER_VAPOUR] += flows * r;
      s[GAS] += (1 - patch(steel.liquid, Steel::NR, rowOf(f.rho), colOf(f.e)).v) * flows * r;
    }
    best = fmaxf(best, length(m) / r);
  }
  for (int k = 0; k < SUMS; k++)
    if (s[k] != 0) atomicAdd(sum + k, s[k]);
  atomicMax(fastest, floatBits(best));
}

// ---- files. A text of 1024 bytes that says what is in it, then one field after the other: x runs fastest, then y, then z
struct Field {
  const char* name;
  int bytes;     // of a number
  float lo, hi;  // 0, 1: a share, number / 255. Else 0 means nothing there, and n > 0 means lo (hi / lo)^((n - 1) / 65534)
};
const Field FIELDS[] = {{"density_kg_m3", 2, 1e-10f, 1e5f}, {"temperature_K", 2, 1e2f, 1e10f}, {"liquid", 1, 0, 1}, {"reactor", 1, 0, 1},
    {"armour", 1, 0, 1}, {"lumps", 1, 0, 1}, {"lumps_K", 2, 1e2f, 1e10f}};  // temperature and liquid: of what flows

template <class T> __global__ void kField(Grid g, Steel s, int what, float lo, float hi, int first, int layers, T* out) {
  const Line line = myLine(g.G, 2);
  for (int z = first; z < first + layers; z++) {
    const uint32_t i = cellOf(line, z);
    const float r = g.rho[i];
    float v = 0;
    if (r > 0) {
      const float3 m = f3(g.mx[i], g.my[i], g.mz[i]);
      const float e = heatOf(r, g.all[i], .5f * dot(m, m) / r, g.heat[i]) / r, flows = unpack(g.tag[FLOWS][i]),
                  hot = hotOf(flows, g.hot[i], g.heat[i], e * r) / r;
      const Flowing f = flows > 0 ? flowing(r, flows, hot) : Flowing{0, 0, 1};
      v = what == 0   ? r
          : what == 1 ? (flows > 0 ? patch(s.T, Steel::NR, rowOf(f.rho), colOf(f.e)).v : 0.f)
          : what == 2 ? (flows > 0 ? patch(s.liquid, Steel::NR, rowOf(f.rho), colOf(f.e)).v : 0.f)
          : what == 3 ? unpack(g.tag[REACTOR][i])
          : what == 4 ? unpack(g.tag[ARMOUR][i])
          : what == 5 ? 1 - flows
          : flows < 1 ? patch(s.T, Steel::NR, rowOf(r), colOf((e - hot) / (1 - flows))).v
                      : 0.f;
    }
    const float n = lo > 0 ? (v < lo ? 0.f : 1 + fminf(log2f(v / lo) / log2f(hi / lo), 1) * 65534) : v * 255;
    out[(size_t(z - first) * g.G + line.b) * g.G + line.a] = T(n + .5f);
  }
}
template <class T> void writeField(FILE* f, const Grid& g, const Steel& s, int what) {
  const size_t slab = size_t(g.G) * g.G * 16;
  T* out = reserve<T>(slab);
  std::vector<T> here(slab);
  for (int z = 0; z < g.G; z += 16) {
    RUN(size_t(g.G) * g.G, kField<T>, g, s, what, FIELDS[what].lo, FIELDS[what].hi, z, 16, out);
    fetch(here.data(), out, slab);
    fwrite(here.data(), sizeof(T), slab, f);
  }
  release(out);
}
inline void saveFields(const std::string& name, const Grid& g, const Steel& s, double t) {
  FILE* f = fopen(name.c_str(), "wb");
  if (!f) {
    fprintf(stderr, "cannot write %s\n", name.c_str());
    exit(2);
  }
  char text[1024];
  memset(text, ' ', sizeof(text));
  int n = snprintf(text, sizeof(text), "burst 1\ncells %d\ncell_km %.9g\ntime_s %.9g\n", g.G, g.cell, t);
  for (const Field& q : FIELDS) n += snprintf(text + n, sizeof(text) - n, "field %s %d %g %g\n", q.name, q.bytes, q.lo, q.hi);
  n += snprintf(text + n, sizeof(text) - n,
      "# fields follow each other from byte 1024 on, cells^3 numbers each, little endian, x fastest, then y, then z, as the grid stands (grid.h: toStation)\n"
      "# the station's middle is the middle of the grid. bytes 1: a share, n / 255. bytes 2: 0 = nothing there, else lo * (hi / lo)^((n - 1) / 65534)\n");
  text[n] = '\n', text[sizeof(text) - 1] = '\n';
  fwrite(text, 1, sizeof(text), f);
  for (int k = 0; k < 7; k++) FIELDS[k].bytes == 2 ? writeField<uint16_t>(f, g, s, k) : writeField<uint8_t>(f, g, s, k);
  fclose(f);
}
