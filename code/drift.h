// drift.h - gas between the pieces of the wreck. The grid moves everything in a cell at one speed; this moves what flows on from there, as fast as its pressure
// drives it through the gaps, and lets it eat at the pieces (both: scorch.h). One axis at a time and in place, like kSweep; but which way it streams is
// known beforehand from the slope of the pressure (kPush), so that it is as fast in a slanting direction as along an axis.
#pragma once
#include "step.h"

constexpr float SOME = .002f;  // less than this share of a cell that flows eats at nothing, and nobody asks how far it has got ahead
struct Pieces {
  float size;  // m: how large they are
  float wear;  // how much of them hot gas eats, times what scorch.h says
  bool drift;  // false: gas moves as they do
};
struct Gaps {  // a cell as gas finds it that wants to get through
  float r, u, v, w;       // kg/m3 of everything; km/s along the line and across it
  float flows, lumps;     // kg/m3
  float fill, heat, hot;  // see Grid
  float p, rho, e, T;     // of what flows: MPa; kg/m3 in the room that it has; MJ/kg; K
  float open, holds;      // share of the cross-section that is open; how much the pieces hold it up, as a multiple of half rho w2
  float tag[TAGS];
};
struct Stream {      // what passes a face
  float r;           // kg/m3 of a cell; > 0: to the right
  float u, v, w, h;  // km/s that it brings along; MJ/kg, with the work of its pressure
  float tag[TAGS];
  float fast;        // km/s: how fast it streams, spread over the whole cross-section
};
DV Gaps gapsAt(const Grid& g, const Steel& s, const Lane& l, int j, float size) {
  Gaps c = {};
  c.open = 1;
  if (j >= g.G) return c;
  const uint32_t i = cellOf(l.line, j);
  c.r = g.rho[i];
  if (c.r <= 0) return c;
  const float o = 1 / c.r;
  c.u = l.u[i] * o, c.v = l.v[i] * o, c.w = l.w[i] * o, c.fill = g.fill[i];
#pragma unroll
  for (int k = 0; k < TAGS; k++) c.tag[k] = unpack(g.tag[k][i]);
  c.flows = c.tag[FLOWS] * c.r, c.lumps = c.r - c.flows;
  c.heat = heatOf(c.r, g.all[i], .5f * c.r * (c.u * c.u + c.v * c.v + c.w * c.w), g.heat[i]), c.hot = hotOf(c.tag[FLOWS], g.hot[i], g.heat[i], c.heat);
  if (c.flows > 0 && c.hot > 0) {
    const Flowing f = flowing(c.r, c.tag[FLOWS], c.hot * o);
    c.rho = f.rho, c.e = f.e, c.p = exp2f(patch(s.push, Steel::NR, rowOf(f.rho), colOf(f.e)).v) * f.rho * f.e, c.T = patch(s.T, Steel::NR, rowOf(f.rho), colOf(f.e)).v;
  }
  if (c.lumps > 0) {
    c.open = c.tag[WHOLE] > 0 ? 0.f : (1 - fminf(c.fill, 1)) * scorch::parts(1e6f * c.p, patch(s.T, Steel::NR, rowOf(c.r), colOf(fmaxf(c.heat - c.hot, 0) / c.lumps)).v);
    c.holds = c.open > 0 ? scorch::hinders(c.open) * c.lumps * 1e3f * g.cell / (7850 * size) : 1e9f;
  }
  return c;
}
// MPa: how hard what flows in a cell pushes
__global__ void kPush(Grid g, Steel s, float* push) {
  const Lane l = {myLine(g.G, 2), g.mz, g.mx, g.my};
  for (int j = 0; j < g.G; j++) push[cellOf(l.line, j)] = gapsAt(g, s, l, j, 1).p;
}
// Which share of that falls off along this line: 1 if it is steepest that way, 0 if it is even. In cell j, or at the face between it and the next one
DV float alongAt(const Line& l, const float* push, int j, bool face) {
  const auto at = [&](int j, int a, int b) { return j < 0 || a < 0 || b < 0 || j >= l.G || a >= l.G || b >= l.G ? 0.f : push[cellOf(Line{l.G, l.axis, a, b}, j)]; };
  const auto across = [&](int j) { return make_float2(at(j, l.a + 1, l.b) - at(j, l.a - 1, l.b), at(j, l.a, l.b + 1) - at(j, l.a, l.b - 1)) * .5f; };
  const float x = face ? at(j + 1, l.a, l.b) - at(j, l.a, l.b) : .5f * (at(j + 1, l.a, l.b) - at(j - 1, l.a, l.b));
  const float2 yz = face ? (across(j) + across(j + 1)) * .5f : across(j);
  const float all = sqrtf(x * x + yz.x * yz.x + yz.y * yz.y);
  return all > 0 ? fabsf(x) / all : .577f;
}
DV Stream between(const Gaps& a, const Gaps& b, float k, float along) {  // k: time step / width of a cell; along: see alongAt
  Stream f = {};
  const float holds = a.holds + b.holds;
  if (holds <= 0 || a.open <= 0 || b.open <= 0) return f;
  const Gaps& from = a.p > b.p ? a : b;
  // Lumps that weigh little go along with the gas, and the sweeps see to that
  const float push = fabsf(a.p - b.p) * ((a.r > 0 ? a.holds * a.lumps / a.r : 0) + (b.r > 0 ? b.holds * b.lumps / b.r : 0)) / holds;
  if (push <= 0 || from.flows <= 0) return f;
  // As fast as the pieces let it; but no faster than sound in the gaps, nor than the pressure can make it before everything has flown further apart
  const float sound = fminf(a.open, b.open) * sqrtf(1.3f * from.p / from.rho), apart = a.r > 0 && b.r > 0 ? fmaxf(b.u - a.u, 0) : 0;
  f.fast = fminf(sqrtf(2 * push * along / (from.rho * (.5f * holds + .02f))), fminf(sound * along, push / (from.rho * fmaxf(apart, 1e-6f))));
  f.r = copysignf(fminf(from.rho * f.fast * k, .15f * fminf(push / from.p, along) * from.flows), a.p - b.p);  // no more than evens out the pressure
  f.u = from.u, f.v = from.v, f.w = from.w, f.h = from.e + from.p / from.rho;
#pragma unroll
  for (int n = 0; n < TAGS; n++) f.tag[n] = from.tag[n];
  const float each = 1 / from.tag[FLOWS];
  f.tag[FLOWS] = 1, f.tag[WHOLE] = 0, f.tag[HOTTEST] = fminf(f.tag[HOTTEST] * each, 1), f.tag[REACTOR] = fminf(f.tag[REACTOR] * each, 1);
  return f;
}
// Share of the pieces in a cell that hot gas eats within a third of dt s, for there are three axes. rush: km/s with which it streams past them along this one
DV float eaten(const Gaps& a, const Pieces& q, float rush, float along, float dt) {
  if (a.lumps <= 0 || a.flows < SOME * a.r || a.T < scorch::MELTING || a.open <= 0) return 0;
  const scorch::Gas gas = {a.T, 1e6f * a.p, 1e6f * a.rho * a.e, a.rho};
  const float warm = 1e6f * fmaxf(a.heat - a.hot, 0) / a.lumps;
  return fminf(q.wear * a.open * dt / 3 * scorch::outsides(q.size) * (scorch::glares(gas, warm) + 3 * along * scorch::sweeps(gas, warm, 1e3f * rush)), .1f);
}
__global__ void kDrift(Grid g, Steel s, int axis, float dt, Pieces q, uint32_t luck, const float* push) {  // push: see kPush; none: all lies along one line
  float* m[3] = {g.mx, g.my, g.mz};
  const Lane l = {myLine(g.G, axis), m[axis], m[(axis + 1) % 3], m[(axis + 2) % 3]};
  Gaps a = gapsAt(g, s, l, 0, q.size);
  Stream in = {};
  for (int j = 0; j < g.G; j++) {
    const Gaps b = gapsAt(g, s, l, j + 1, q.size);
    Stream out = q.drift && j + 1 < g.G ? between(a, b, dt / g.cell, push ? alongAt(l.line, push, j, true) : 1) : Stream{};
    const float part = eaten(a, q, .5f * (in.fast + out.fast) / fmaxf(a.open, .01f), push ? alongAt(l.line, push, j, false) : 1, dt);
    if (in.r != 0 || out.r != 0 || part > 0) {
      const uint32_t i = cellOf(l.line, j);
      const float r = a.r + in.r - out.r, o = 1 / r;
      float heat = a.heat + in.r * in.h - out.r * out.h, hot = a.hot + in.r * in.h - out.r * out.h, u = a.r * a.u, v = a.r * a.v, w = a.r * a.w, all = g.all[i];
      float tag[TAGS];
#pragma unroll
      for (int n = 0; n < TAGS; n++) tag[n] = a.r * a.tag[n];
      const auto comes = [&](const Stream& f, float more) {
        u += more * f.u, v += more * f.v, w += more * f.w, all += more * (f.h + .5f * (f.u * f.u + f.v * f.v + f.w * f.w));
#pragma unroll
        for (int n = 0; n < TAGS; n++) tag[n] += more * f.tag[n];
        if (more > 0) {  // what comes in is stopped by what is there
          const float x = f.u - a.u, y = f.v - a.v, z = f.w - a.w, stops = .5f * a.r * more / (a.r + more) * (x * x + y * y + z * z);
          heat += stops, hot += stops;
        }
      };
      comes(in, in.r), comes(out, -out.r);
      float flows = fminf((tag[FLOWS] + part * a.lumps) * o, 1);
      hot += part * fmaxf(a.heat - a.hot, 0), follow(flows, hot, heat, g.thin * o), tag[FLOWS] = flows * r;
      g.rho[i] = r, l.u[i] = u, l.v[i] = v, l.w[i] = w, g.all[i] = all, g.heat[i] = heat, g.hot[i] = hot, g.fill[i] = a.fill * (1 - part);
      uint32_t h = hash1(i ^ luck);
#pragma unroll
      for (int n = 0; n < TAGS; n++, h = h * 1664525u + 1013904223u) g.tag[n][i] = pack(tag[n] * o, (h >> 8) * (1.f / 16777216));
      if (g.ahead[axis] && a.flows > SOME * a.r) {
        const float far = g.ahead[axis][i] + clampf(.5f * (in.r + out.r) / a.flows, -.5f, .5f) * STEPS_IN + (h >> 8) * (1.f / 16777216);
        g.ahead[axis][i] = int16_t(floorf(clampf(far, -32000, 32000)));
      }
    }
    a = b, in = out;
  }
}
