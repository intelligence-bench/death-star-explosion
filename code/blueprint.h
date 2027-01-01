// blueprint.h - the shape of the station's hull, and the joints between its sections. Places are in kilometres from the middle of the station, z = north pole.
#pragma once
#include "dmath.h"

namespace bp {
// RK: how large it is; EQH, EQD: half the height and the depth of the trench; DLON, DLAT, DANG, DDEP: where the dish is, how wide, how deep
const float RK = 80.f, EQH = 1.25f, EQD = 1.9f, DLON = -24.f, DLAT = 25.f, DANG = 17.f, DDEP = 9.4f;
HD float3 dirLL(float lat, float lon) {
  const float d = 0.01745329252f;
  return f3(cosf(lat * d) * cosf(lon * d), cosf(lat * d) * sinf(lon * d), sinf(lat * d));
}
// how far p is from where the blast starts
HD float srcDist(float3 p, float3 from) { return length(p - from); }

// distance (km) to the nearest outside surface and the direction pointing away from it, into the station
HD float inside(float3 p, float3& n) {
  float r = length(p), rxy = sqrtf(p.x * p.x + p.y * p.y);
  n = p * (-1.f / fmaxf(r, 1e-3f));
  float d = RK - r;
  float3 da = dirLL(DLAT, DLON);
  float ca = cosf(DANG * .01745329f), sa = sinf(DANG * .01745329f);
  float ar = RK * sa, rc = (ar * ar + DDEP * DDEP) / (2 * DDEP);
  float3 dc = da * (RK * ca - DDEP + rc);
  float3 e = p - dc;
  float l = length(e), dd = l - rc;
  if (dot(p, da) > RK * ca - DDEP - 3.f && dd < d) {
    d = dd;
    n = e / l;
  }
  float dx = (RK - EQD) - rxy, dz = fabsf(p.z) - EQH;
  if (dz < dx) {
    if (dx < d) {
      d = dx;
      n = f3(-p.x / rxy, -p.y / rxy, 0);
    }
  } else if (dx < 0 && dz < d) {
    d = dz;
    n = f3(0, 0, p.z > 0 ? 1.f : -1.f);
  } else if (dx >= 0) {
    float q = sqrtf(dx * dx + fmaxf(dz, 0.f) * fmaxf(dz, 0.f));
    if (q < d) {
      d = q;
      n = normalize(f3(-p.x / rxy * dx, -p.y / rxy * dx, (p.z > 0 ? 1.f : -1.f) * fmaxf(dz, 0.f)));
    }
  }
  return d;
}

// The skin is put together from sections, the main ones 15 to 50 km across and those again made of smaller ones, down to a few kilometres.
// Their outlines are straight but jump sideways every few kilometres. The hull gives way along
// these lines. lat, lon in radians
struct Sect {
  float top, leaf, well;
  uint32_t id;
};  // km to the nearest joint between main sections; to the nearest joint of any kind; how well made the main joint is here, 0..1; number
    // of the smallest section
HD float stepAt(int s, uint32_t sd) {
  const float v = u01(hash3(uint32_t(s + 7000), sd, 91));
  return (v < .36f ? -1.f : v > .64f ? 1.f : 0.f) * (.45f + .55f * u01(hash3(uint32_t(s + 7000), sd, 92)));
}
// A line at x0 that jumps sideways as one follows it: returns where it runs here; d: distance from x to it, the steps included
HD float stepLine(float x, float x0, float along, float per, float amp, uint32_t sd, float& d) {
  auto ed = [&](int q) { return q + .5f + .7f * (u01(hash3(uint32_t(q + 5000), sd, 93)) - .5f); };
  const float v = along / per;
  const int k = int(floorf(v)), s = v >= ed(k) ? k + 1 : k;
  const float lo = ed(s - 1), hi = ed(s);
  const bool nl = v - lo < hi - v;
  const float here = x0 + amp * stepAt(s, sd), next = x0 + amp * stepAt(nl ? s - 1 : s + 1, sd);
  d = fabsf(x - here);
  if ((x - here) * (x - next) <= 0) d = fminf(d, (nl ? v - lo : hi - v) * per);
  return here;
}
HD Sect section(
    float lat, float lon) {  // districts about 70 by 40 km, cut in two again and again, so that nothing lies in even rows; which cuts are
                             // joints between main sections (15 to 50 km) and which lighter ones differs from place to place
  const float PI2 = 6.2831853f, a = fabsf(lat) * RK;
  const uint32_t hs = lat > 0 ? 5u : 6u;
  float phi = lon / PI2 + .5f;
  phi -= floorf(phi);
  Sect q;
  q.top = q.leaf = 1e3f;
  q.well = .5f;
  q.id = 0;
  auto E = [&](int k) { return k <= 0 ? 0.f : k >= 3 ? 113.4f : 39.f * k + 9.f * (u01(hash3(uint32_t(k), hs, 81)) - .5f); };
  int row = 0;
  for (int k = 1; k <= 3; k++) {
    const float e = E(k);
    float d;
    const float at = stepLine(a, e, phi * PI2 * cosf(e / RK) * RK, 8.3f, 2.4f, hash3(uint32_t(k), hs, 82), d);
    if (a >= at) row = k;
    if (d < q.top) {
      q.top = d;
      q.well = .22f + .9f * u01(hash3(uint32_t(phi * PI2 * cosf(e / RK) * RK / 31.f), uint32_t(k) + 10u * hs, 83));
    }
  } /* these run all the way round, so most of their length is well made */
  if (row >= 3) {
    q.id = hash3(uint32_t(row), hs, 84);
    q.leaf = q.top;
    return q;
  }  // the poles are closed by one round section
  const float y0 = E(row), y1 = E(row + 1), C = PI2 * RK * cosf(.5f * (y0 + y1) / RK);
  const uint32_t hr = hash3(uint32_t(row), hs, 85);
  const int n = int(fmaxf(3.f, floorf(C / 68.f + .5f)));
  const float W = C / n;
  float t = phi + u01(hr * 3u);
  t -= floorf(t);
  const float X = t * C;
  auto Ec = [&](int k) { return (k + .5f * (u01(hash3(uint32_t((k % n + n) % n), hr, 86)) - .5f)) * W; };
  const int k0 = int(floorf(t * n));
  int col = k0 - 1;
  for (int k = k0 - 1; k <= k0 + 2; k++) {
    const uint32_t kk = uint32_t((k % n + n) % n);
    float d;
    const float at = stepLine(X, Ec(k), a, 7.1f, 2.1f, hash3(kk, hr, 87), d);
    if (X >= at) col = k;
    if (d < q.top) {
      q.top = d;
      q.well = u01(hash3(kk, hr, 88));
    }
  }
  uint32_t h = hash3(uint32_t((col % n + n) % n), hr, 89);
  float X0 = Ec(col), X1 = Ec(col + 1), Y0 = y0, Y1 = y1, stop = 180.f;
  bool fine = false;
  q.leaf = q.top;
  for (int d = 0; d < 11; d++) {
    const float w = X1 - X0, b = Y1 - Y0, A = w * b;
    if (!fine && A < 800.f) {
      stop = 9.f * expf(3.1f * u01(h * 5u));
      fine = true;
    }
    if (A < stop) break;
    const float f = .28f + .44f * u01(h * 11u);
    const bool main = A > 430.f * expf(1.6f * u01(h * 31u));
    float dd;
    if (w > b * (.6f + 1.1f * u01(h * 7u))) {
      const float m0 = X0 + w * f, m = stepLine(X, m0, a, fmaxf(1.3f, fminf(7.f, .35f * b)), fminf(1.9f, .09f * w), h * 23u, dd);
      if (main && dd < q.top) {
        q.top = dd;
        q.well = u01(h * 37u);
      }
      if (X < m) {
        X1 = m0;
        h = hash3(h, 1, 84);
      } else {
        X0 = m0;
        h = hash3(h, 2, 84);
      }
    } else {
      const float m0 = Y0 + b * f, m = stepLine(a, m0, X, fmaxf(1.3f, fminf(7.f, .35f * w)), fminf(1.9f, .09f * b), h * 29u, dd);
      if (main && dd < q.top) {
        q.top = dd;
        q.well = u01(h * 37u);
      }
      if (a < m) {
        Y1 = m0;
        h = hash3(h, 3, 84);
      } else {
        Y0 = m0;
        h = hash3(h, 4, 84);
      }
    }
    q.leaf = fminf(q.leaf, dd);
  }
  q.id = h;
  return q;
}
}  // namespace bp
