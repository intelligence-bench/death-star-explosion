// step.h - one step in time along one axis: Godunov's method, second order in space and time (MUSCL-Hancock), with the flow through each
// face from the HLLC solver. Three such steps, one along each axis, make a step of the whole grid.
//   The heat of a cell is all its energy less that of its motion. Where nearly all energy is motion that is a small difference of large,
//   slightly wrong numbers, so there the heat has an equation of its own. It is worked out as the cell itself sees it, flying along with
//   it: so it does not matter how fast that is, and the heat of a shock is in it.
#pragma once
#include "steel.h"

constexpr float TRUST = .01f;  // share of all energy below which heat goes by its own equation
HD float heatOf(float rho, float all, float motion, float heat) {
  return fmaxf(all - motion > TRUST * all ? all - motion : heat, COLD * rho);
}  // MJ/m3
// Of heat that belongs to what flows, a little of it takes up no more than TAKES times its share: or it would get far hotter than being stopped can make anything
constexpr float TAKES = 50;
HD float taken(float flows) { return fminf(TAKES * flows, 1); }
// The heat of what flows, MJ/m3. own, heat: that of the whole cell by the heat equation, and as heatOf has it. What lies between the two is motion
// that coarse cells have blurred away: in truth eddies wear it down, and that heats what flows, not lumps
HD float hotOf(float flows, float hot, float own, float heat) { return flows >= 1 ? heat : clampf(hot + (heat - own) * taken(flows), 0, heat); }
// What is less than a trace of a cell has no heat of its own any more and counts as all the rest: what flows as lumps, lumps as what flows. least: share below
// which there is also less of it than of the thinnest gas that is followed at all (Grid::thin)
constexpr float TRACE = 1e-7f;
HD void follow(float& flows, float& hot, float heat, float least) {
  if (flows < fmaxf(TRACE, least)) flows = hot = 0;
  else if (flows > 1 - TRACE) flows = 1, hot = heat;
  else hot = clampf(hot, 0, heat);
}
constexpr float BROKEN = 1e-5f;  // a structure of which no more is left is only rubble

struct Cell {
  float r, u, v, w;     // density; speed along the line and across it (0 where there is nothing)
  float e, hot, p, c2, all, gas;  // MJ/kg, all of it and in what flows; MPa; km2/s2; MJ/m3; share of the pressure from what flows
  float fill;                     // see Grid
  float eL, eF;                   // MJ in every kg of lumps, and of what flows; -1: there are none
  float tag[TAGS];
  uint32_t shock;
};
struct Side {  // the matter on one side of a face in the middle of the step
  float r, u, v, w, e, hot, p, c, room;  // room: fill for every kg/m3
  float tag[TAGS];
};
struct Seen {  // what one cell sees coming through a face, in its own frame: momentum and energy; the energy of motion that comes in, and what of
               // that belongs to gas, spray or melt
  float u, v, w, all, rush, rushFlows;
};
struct Flow {  // what passes through a face for every km2 and s
  float r, u, v, w, all, heat, hot, fill, tag[TAGS];
  float speed, push;  // how fast matter moves at the face, and how hard it pushes there
  Seen left, right;   // as seen from the cells on both sides
};

DV float steepness(float a, float b, float c) {  // of a line through three cells; none at a peak, so that no new peaks grow
  const float l = b - a, r = c - b, m = 2 * fminf(fabsf(l), fabsf(r));
  return l * r <= 0 ? 0.f : copysignf(fminf(.5f * fabsf(l + r), m), l);
}
DV Cell steepnessOf(const Cell& a, const Cell& b, const Cell& c) {
  Cell d = {};
  if (a.r <= 0 || c.r <= 0) return d;
  d.r = steepness(a.r, b.r, c.r), d.u = steepness(a.u, b.u, c.u), d.v = steepness(a.v, b.v, c.v), d.w = steepness(a.w, b.w, c.w);
  d.e = steepness(a.e, b.e, c.e), d.hot = steepness(a.hot, b.hot, c.hot), d.p = steepness(a.p, b.p, c.p), d.fill = steepness(a.fill, b.fill, c.fill);
#pragma unroll
  for (int i = 0; i < TAGS; i++) d.tag[i] = steepness(a.tag[i], b.tag[i], c.tag[i]);
  d.eF = fminf(fminf(a.eF, b.eF), c.eF) >= 0 ? steepness(a.eF, b.eF, c.eF) : 0;
  return d;
}
// d: the steepness of everything in cell b; side: -1 for its left face, 1 for its right face, which moves with `face` km/s; k: time step /
// width of a cell
DV Side sideOf(const Cell& b, const Cell& d, float side, float k, float face) {
  const float o = 1 / b.r, h = .5f * side - .5f * k * (b.u - face), q = .5f * k;
  Side s;
  s.r = fmaxf(b.r + h * d.r - q * b.r * d.u, .1f * b.r), s.room = fmaxf(b.fill + h * d.fill - q * b.fill * d.u, 0) / s.r;
  s.u = b.u + h * d.u - q * o * d.p, s.v = b.v + h * d.v, s.w = b.w + h * d.w;
  s.e = fmaxf(b.e + h * d.e - q * b.p * o * d.u, COLD), s.hot = clampf(b.hot + h * d.hot - q * b.p * b.gas * o * d.u, 0, s.e);
  s.p = fmaxf(b.p + h * d.p - q * b.r * b.c2 * d.u, fminf(b.p, 0));
  s.c = sqrtf(fmaxf(b.c2, 1.1f * s.p / s.r));
#pragma unroll
  for (int i = 0; i < TAGS; i++) s.tag[i] = b.tag[i] + h * d.tag[i];
  // Heat goes to the face with what holds it. fair: density x share x heat, each a straight line, must hold no more in all than the cell does. Lumps bring along
  // their mean heat: if they could leave hotter than any lump in the cell is, those near the melting point would go on melting for as long as they fly
  const auto fair = [](float x, float y, float z) { return 1 / fmaxf(1 + (x * y + y * z + z * x) / 12, .5f); };
  const float now = clampf(s.tag[FLOWS], 0, 1), was = b.tag[FLOWS], df = d.tag[FLOWS], dr = d.r / b.r, work = -q * b.p * o * d.u;
  const float flow = b.eF > 0 ? now * (b.eF + h * d.eF) * fair(dr, df / was, d.eF / b.eF) : 0.f;
  const float lump = b.eL > 0 ? (1 - now) * b.eL : 0.f;
  s.hot = fmaxf(flow + work * b.gas, 0), s.e = fmaxf(s.hot + fmaxf(lump + work * (1 - b.gas), 0), COLD), s.hot = fminf(s.hot, s.e);
  return s;
}
// The flow through a face between the cells a and b, whose matter at the face is L and R. It comes as two streams, l from the left (>= 0)
// and r from the right (<= 0). Each brings along what its own side holds; to that comes what is handed over by pushing. spread: mix both
// sides more than needed
DV Flow through(const Cell& a, const Cell& b, const Side& L, const Side& R, float face, bool spread) {
  Flow f = {};
  if (L.r <= 0 && R.r <= 0) return f;
  const float ul = L.r > 0 ? L.u : R.u, ur = R.r > 0 ? R.u : L.u, du = ur - ul;  // empty space goes along with what is beside it
  // the outermost waves (Davis), as seen from the matter on each side, and how much matter they run over
  const float x = fminf(-L.c, du - R.c), y = fmaxf(R.c, L.c - du), X = L.r * x, Y = R.r * y;
  // where both sides meet: speed as seen from the left and from the right, and pressure
  const float sl = (R.p - L.p - Y * du) / (X - Y), sr = sl - du;
  const float first = ul + x - face, last = ur + y - face, meet = ul + sl - face;
  float l = 0, r = 0, push, more = 0;  // more: energy handed over beyond push x speed
  if (first >= 0) l = L.r * (ul - face), f.push = push = L.p, f.speed = ul;
  else if (last <= 0) r = R.r * (ur - face), f.push = push = R.p, f.speed = ur;
  else if (spread) {  // HLL
    const float o = 1 / (last - first);
    l = -X * last * o, r = Y * first * o, f.push = push = (last * L.p - first * R.p) * o, f.speed = ul + sl;
    more = (last * L.p * (ul - f.speed) - first * R.p * (ur - f.speed)) * o;
  } else {
    f.speed = ul + sl, f.push = fmaxf(L.r > 0 ? L.p + X * sl : R.p + Y * sr, fminf(fminf(L.p, R.p), 0)), push = f.push;
    if (meet >= 0 && L.r > 0) l = X / (x - sl) * meet, push += l * sl, more = l * sl * L.p / X;
    if (meet < 0 && R.r > 0) r = Y / (y - sr) * meet, push += r * sr, more = r * sr * R.p / Y;
  }
  f.r = l + r, f.u = l * L.u + r * R.u + push, f.v = l * L.v + r * R.v, f.w = l * L.w + r * R.w, f.heat = l * L.e + r * R.e;
  f.hot = l * L.hot + r * R.hot, f.fill = l * L.room + r * R.room;
  f.all = f.heat + .5f * (l * (L.u * L.u + L.v * L.v + L.w * L.w) + r * (R.u * R.u + R.v * R.v + R.w * R.w)) + push * f.speed + more;
#pragma unroll
  for (int i = 0; i < TAGS; i++) f.tag[i] = l * L.tag[i] + r * R.tag[i];
  auto seen = [&](const Cell& c) {
    const float lu = L.u - c.u, lv = L.v - c.v, lw = L.w - c.w, ru = R.u - c.u, rv = R.v - c.v, rw = R.w - c.w;
    const float el = .5f * l * (lu * lu + lv * lv + lw * lw), er = .5f * r * (ru * ru + rv * rv + rw * rw);
    return Seen{l * lu + r * ru + push, l * lv + r * rv, l * lw + r * rw, f.heat + el + er + push * (f.speed - c.u) + more, el - er,
        el * L.tag[FLOWS] - er * R.tag[FLOWS]};
  };
  f.left = seen(a), f.right = seen(b);
  return f;
}

DV Built builtIn(const Grid& g, uint32_t i) { return {g.fill[i], unpack(g.tag[WHOLE][i]), unpack(g.tag[STRAIN][i])}; }
struct Lane {  // where a thread finds the cells of its line: u along it, v and w across it
  Line line;
  float *u, *v, *w;
};
DV Cell load(const Grid& g, const Steel& s, const Lane& l, int j) {
  Cell c = {};
  if (j >= g.G) return c;  // outside the grid is empty space
  const uint32_t i = cellOf(l.line, j);
  c.r = g.rho[i], c.shock = g.shock[i];
  if (c.r <= 0) return c;
  const float o = 1 / c.r;
  c.u = l.u[i] * o, c.v = l.v[i] * o, c.w = l.w[i] * o, c.all = g.all[i];
  c.e = heatOf(c.r, c.all, .5f * c.r * (c.u * c.u + c.v * c.v + c.w * c.w), g.heat[i]) * o;
#pragma unroll
  for (int k = 0; k < TAGS; k++) c.tag[k] = unpack(g.tag[k][i]);
  c.hot = hotOf(c.tag[FLOWS], g.hot[i], g.heat[i], c.e * c.r) * o, c.fill = g.fill[i];
  const Push p = pushOf(s, c.r, c.e, c.tag[FLOWS], c.hot, {c.fill, c.tag[WHOLE], c.tag[STRAIN]});
  c.p = p.p, c.c2 = p.c2, c.gas = p.gas;
  c.eL = c.tag[FLOWS] < 1 ? fmaxf(c.e - c.hot, 0) / (1 - c.tag[FLOWS]) : -1, c.eF = c.tag[FLOWS] > 0 ? c.hot / c.tag[FLOWS] : -1;
  return c;
}
// Writes cell j - 1 (a) back after the flows `in` through its left face and `out` through its right face. squeezed: matter comes together
// there; hit: share that flows in what is hit, which is the cell with the lowest pressure of the three. lost: what was too thin to be followed
DV void store(const Grid& g, const Lane& l, uint32_t i, const Cell& a, const Flow& in, const Flow& out, float k, float shrink,
    bool squeezed, float hit, uint32_t shock, uint32_t luck, double* lost) {
  const float r = a.r - k * (out.r - in.r), all = a.all - k * (out.all - in.all), o = 1 / r;
  if (r < g.thin) {
    lost[0] += r, lost[1] += all;
    g.rho[i] = l.u[i] = l.v[i] = l.w[i] = g.all[i] = g.heat[i] = g.hot[i] = g.fill[i] = 0, g.shock[i] = 0;
    return;
  }
  // what streamed in, and the work of the pressure on both faces: without what is lost only because cells are coarse
  const float mid = a.u + k * (in.push - out.push) / (a.r + r), work = k * (in.push * (in.speed - mid) + out.push * (mid - out.speed));
  float heat = a.r * a.e + k * (in.heat - out.heat) + work, hot = a.r * a.hot + k * (in.hot - out.hot) + work * a.gas;
  if (squeezed) {  // all energy that came in and did not become motion of the cell as a whole
    const float u = k * (in.right.u - out.left.u), v = k * (in.right.v - out.left.v), w = k * (in.right.w - out.left.w);
    const float calm = heat;
    heat = a.r * a.e + k * (in.right.all - out.left.all) - .5f * (u * u + v * v + w * w) * o;
    // The heat of the crash, and the work that is done on the cell, go to what crashed: rooms that are pressed flat heat their own steel, whatever presses
    // them, and gas that is stopped heats itself. Lumps that have come apart again mostly miss each other: the gas between them takes that heat
    const float full = fminf(2 * a.fill, 1), flowing = fminf(1 - (1 - hit) * full, taken(a.tag[FLOWS]));  // full: they lie at most twice as wide as when pressed
    hot += (heat - calm) * flowing - work * a.gas * (1 - flowing);
  }
  heat = fmaxf(heat, COLD * r);
  const auto share = [&](int n) { return (a.r * a.tag[n] - k * (out.tag[n] - in.tag[n])) * o; };
  float flows = share(FLOWS), whole = share(WHOLE);
  follow(flows, hot, heat, g.thin * o), whole = whole < BROKEN ? 0 : whole;
  g.rho[i] = r * shrink, g.all[i] = all * shrink, g.heat[i] = heat * shrink, g.hot[i] = hot * shrink;
  g.fill[i] = fmaxf(a.fill - k * (out.fill - in.fill), 0) * shrink;
  l.u[i] = (a.r * a.u - k * (out.u - in.u)) * shrink;
  l.v[i] = (a.r * a.v - k * (out.v - in.v)) * shrink;
  l.w[i] = (a.r * a.w - k * (out.w - in.w)) * shrink;
  uint32_t h = hash1(i ^ luck);
  const float gives = a.r > 0 ? k * (out.speed - in.speed) / Steel::GIVE : 0;  // what is built there is stretched by this much of what it can bear
#pragma unroll
  for (int n = 0; n < TAGS; n++, h = h * 1664525u + 1013904223u)
    g.tag[n][i] = pack(n == FLOWS ? flows : n == WHOLE ? whole : n == STRAIN ? share(n) - .5f * gives : share(n), (h >> 8) * (1.f / 16777216));
  g.shock[i] = uint8_t(shock);
}

// k: time step / width of a cell; shrink: width of a cell before the step / after it; luck: a new number for every sweep. lost: kg and 1e15
// J that left the grid, then those that were too thin to be followed; volume: of a cell before the sweep, 1e9 m3
__global__ void kSweep(Grid g, Steel s, int axis, float k, float shrink, uint32_t luck, double volume, double* lost) {
  float* m[3] = {g.mx, g.my, g.mz};
  const Lane lane = {myLine(g.G, axis), m[axis], m[(axis + 1) % 3], m[(axis + 2) % 3]};
  Cell a = {}, b = load(g, s, lane, 0), c = load(g, s, lane, 1);  // the cells before and behind a face, and the next one
  Side left = {};                                                 // of the face: the right side of cell a
  Flow in = {};                                                   // through the left face of cell a
  bool squeezed = false, struck = false;                          // cell a: matter comes together there; so fast that it is a shock
  float hit = 0;                                                  // see store
  double gone[4] = {};
  for (int j = 0; j <= g.G; j++) {  // the face between cells j - 1 and j
    const float face = g.grow * (j - .5f * g.G);
    Side right = {}, next = {};
    bool squeeze = false, strike = false;
    float prey = 0;
    if (b.r > 0) {
      const Cell d = steepnessOf(a, b, c);
      right = sideOf(b, d, -1, k, face), next = sideOf(b, d, 1, k, face + g.grow);
      const float closing = (a.r > 0 ? a.u : b.u) - (c.r > 0 ? c.u : b.u);
      squeeze = closing > 0;
      const Cell& low = a.r > 0 && a.p < b.p ? a : b;
      prey = (c.r > 0 && c.p < low.p ? c : low).tag[FLOWS];
      strike = a.r > 0 && c.r > 0 && closing > .3f * sqrtf(fminf(a.c2, c.c2)) && fmaxf(a.p, c.p) > 2 * fminf(a.p, c.p);
    }
    // What leaves the grid flies on as if more of the same were outside: it must not burst into empty space there, as nothing does in truth
    const bool leaves = j == 0 ? b.r > 0 && b.u < face : j == g.G && a.r > 0 && a.u > face;
    const Flow out = leaves ? j == 0 ? through(b, b, right, right, face, false) : through(a, a, left, left, face, false)
                            : through(a, b, left, right, face, ((a.shock | b.shock) & ~(1u << axis)) != 0);
    if (j == 0) gone[0] -= out.r, gone[1] -= out.all;
    if (j == g.G) gone[0] += out.r, gone[1] += out.all;
    if (j > 0 && (in.r != 0 || out.r != 0 || in.push != out.push || (shrink != 1 && a.r > 0)))  // unless nothing happens to it
      store(g, lane, cellOf(lane.line, j - 1), a, in, out, k, shrink, squeezed, hit, (a.shock & ~(1u << axis)) | uint32_t(struck) << axis, luck,
          gone + 2);
    a = b, b = c, c = load(g, s, lane, j + 2), left = next, in = out, squeezed = squeeze, struck = strike, hit = prey;
  }
  for (int n = 0; n < 4; n++)
    if (gone[n] != 0) atomicAdd(lost + n, gone[n] * (n < 2 ? k : 1.f) * volume * (n & 1 ? 1. : 1e9));
}

// ---- the weight of it all, as if what is nearer to the middle than a cell were spread evenly to all sides
constexpr int SHELLS = 256;
// kg/m3 summed up in every shell `width` km thick around the middle
__global__ void kWeigh(Grid g, float width, double* shell) {
  const Line line = myLine(g.G, 2);
  double sum = 0;
  int at = 0;
  for (int z = 0; z < g.G; z++) {
    const float r = g.rho[cellOf(line, z)];
    if (r <= 0) continue;
    const int n = min(SHELLS - 1, int(length(f3(middleOf(g, line.a), middleOf(g, line.b), middleOf(g, z))) / width));
    if (n != at) {
      if (sum > 0) atomicAdd(shell + at, sum);
      at = n, sum = 0;
    }
    sum += r;
  }
  if (sum > 0) atomicAdd(shell + at, sum);
}
// dt s of falling, and of what holds the structure back as it is stretched sideways on its way out: the pressures of this grid push to all sides alike, so
// without that a hollow under pressure could never come to rest. pull: km/s2 at the outside of every shell; work: what falling does, MJ/m3 summed up
__global__ void kFall(Grid g, Steel s, float width, const float* pull, float dt, double* work) {
  const Line line = myLine(g.G, 2);
  double done = 0;
  for (int z = 0; z < g.G; z++) {
    const uint32_t i = cellOf(line, z);
    const float rho = g.rho[i];
    if (rho <= 0) continue;
    const float3 p = f3(middleOf(g, line.a), middleOf(g, line.b), middleOf(g, z));
    const float r = length(p), at = clampf(r / width - 1, 0, SHELLS - 1.001f);
    const int n = int(at);
    const float3 falls = p * (-dt / r * (pull[n] + (pull[n + 1] - pull[n]) * (at - n)) * fminf(r / width, 1)), old = f3(g.mx[i], g.my[i], g.mz[i]);
    const float more = dot(old + falls * (.5f * rho), falls);
    float3 m = old + falls * rho;
    g.all[i] += more, done += more;
    if (g.fill[i] > 0) {  // the motion that this takes becomes heat
      const float e = heatOf(rho, g.all[i], .5f * dot(m, m) / rho, g.heat[i]), flows = unpack(g.tag[FLOWS][i]), out = dot(m, p) / r,
                  shear = frameOf(s, rho, e / rho, flows, hotOf(flows, g.hot[i], g.heat[i], e) / rho, builtIn(g, i)).shear;
      m = m - p * (copysignf(fminf(fabsf(out), 3 * shear / fmaxf(r, 8) * dt), out) / r);
    }
    g.mx[i] = m.x, g.my[i] = m.y, g.mz[i] = m.z;
  }
  if (done != 0) atomicAdd(work, done);
}

// Where less than this share of all there is is lumps, their heat is a small difference between large numbers and says nothing: they keep what they can hold and
// stay lumps. To call them gas because there is so little of them would eat them up at every edge, step after step, the more so the finer the grid
constexpr float FEW = 1e-3f;
constexpr float STRETCHES = .01f;  // sideways, before it has torn: over 80 km there is always some long crack to start from
// Looks at every cell once a step: how fast can anything get from one cell to the next? Notes the highest heat and packing so far, tears what is pulled too
// hard, and lets flow what has melted
// Where sound would be faster than `quick` km/s, matter at rest is added until it is not; momentum and energy stay as they are. Such thin,
// hot gas would boil matter off the walls around it, and it alone would force tiny steps on the whole grid. added: kg; volume: of a cell,
// 1e9 m3. fastest: km/s from cell to cell, of sound; and of matter alone. What is slower than `still` km/s counts as at rest (Grid::stirred)
__global__ void kLook(Grid g, Steel s, float quick, float still, double volume, double* added, unsigned* fastest) {
  const Line line = myLine(g.G, 2);
  const float h = .5f - .5f * g.G;
  float best = 0, moves = 0;
  double more = 0;
  for (int z = 0; z < g.G; z++) {
    const uint32_t i = cellOf(line, z);
    const float r = g.rho[i];
    if (r <= 0) continue;
    const float o = 1 / r, u = g.mx[i] * o, v = g.my[i] * o, w = g.mz[i] * o, motion = .5f * r * (u * u + v * v + w * w),
                heat = heatOf(r, g.all[i], motion, g.heat[i]);
    float flows = unpack(g.tag[FLOWS][i]), hot = hotOf(flows, g.hot[i], g.heat[i], heat), fill = g.fill[i];
    const float lay = 1 - flows;
    g.heat[i] = heat;
    if (flows < 1) {
      if (lay < FEW) hot = fmaxf(hot, heat - .99f * SOLID * lay * r);
      const float warm = fmaxf(heat - hot, 0) / (lay * r);  // MJ in every kg of them
      const float melt = clampf((warm - SOLID) / MELTS, 0, 1);  // share of them that has its heat of melting
      if (melt >= 1) flows = 1, hot = heat;
      else if (melt > 0) hot += melt * (1 - flows) * r * (SOLID + MELTS), flows += melt * (1 - flows);
      g.tag[FLOWS][i] = pack(flows, .5f), g.hot[i] = hot = fminf(hot, heat), g.fill[i] = fill = fill * (1 - flows) / lay;
      const Built b = builtIn(g, i);
      const float away = g.cell * length(f3(line.a + h, line.b + h, z + h)), born = unpack(g.tag[BORN][i]) * bp::RK;  // km from the middle, now and at first
      if (fill > 1) g.tag[WHOLE][i] = pack(b.whole * fmaxf(1 - 10 * (fill - 1), 0), .5f), g.fill[i] = fill = 1;  // pressed tighter than ever: that breaks it, too
      else if (b.whole > 0 && (tears(s, b) || away > (1 + STRETCHES) * born + .5f * g.cell)) g.tag[WHOLE][i] = 0;
    }
    const uint16_t peak = pack(flows > 0 ? flows * heatShare(hot * o / flows) : 0.f, .5f);
    if (peak > g.tag[HOTTEST][i]) g.tag[HOTTEST][i] = peak;
    const float c = sqrtf(pushOf(s, r, heat * o, flows, hot * o, builtIn(g, i)).c2),
                old = fminf(1.f, quick * quick / (c * c));  // old: share of what will be there
    if (old < 1) {
      g.rho[i] = r / old, g.heat[i] = heat + motion * (1 - old), g.hot[i] = hot + motion * (1 - old), more += r / old - r;
      g.tag[FLOWS][i] = pack(1 - (1 - flows) * old, .5f), g.tag[HOTTEST][i] = pack(unpack(g.tag[HOTTEST][i]) * old + (1 - old) * heatShare(COLD), .5f);
      g.tag[REACTOR][i] = pack(unpack(g.tag[REACTOR][i]) * old + 1 - old, .5f),
      g.tag[ARMOUR][i] = pack(unpack(g.tag[ARMOUR][i]) * old, .5f), g.tag[BORN][i] = pack(unpack(g.tag[BORN][i]) * old, .5f),
      g.tag[WHOLE][i] = pack(unpack(g.tag[WHOLE][i]) * old, .5f);
    }
    const float speed = fmaxf(fabsf(u - g.grow * (line.a + h)), fmaxf(fabsf(v - g.grow * (line.b + h)), fabsf(w - g.grow * (z + h))));
    best = fmaxf(best, speed + .5f * fabsf(g.grow) + fminf(c, quick)), moves = fmaxf(moves, speed);
    if (g.stirred && (flows > 0 || fmaxf(fabsf(u), fmaxf(fabsf(v), fabsf(w))) > still)) g.stirred[areaAt(g.G, line.a, line.b, z)] = 1;
  }
  atomicMax(fastest, floatBits(best)), atomicMax(fastest + 1, floatBits(moves));
  if (more > 0) atomicAdd(added, more * volume * 1e9);
}
