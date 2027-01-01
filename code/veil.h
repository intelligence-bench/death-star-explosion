// veil.h - gas, smoke and small wreck as coarsely as the calculation's cells have them: how much light every cell stops and sends out. Not to be looked at, but for what
// that light does to everything else: shadows, the glow of the fire on smoke, wreck and hull, and the heat in which frozen air boils away. What the camera sees of
// them is in wedge.h.
#pragma once
#include "shell.h"

constexpr float FILM_LIGHT = 133000 / 3.f;  // cd/m2 (or lux) that are 1 in the film's own pictures, where the sun is 3

// ---- gas, smoke and small wreck: for every cell the light that it sends out and how much it stops; smooth in between
constexpr int LEVELS = 6;  // of the grid: in each the cells are twice as wide as in the one before
constexpr float DEEPEST = 20;  // so thick a cell is at most, as optical depth
struct Veil {
  // Light that 1 km of it sends out (cd/m2, as red, green, blue, times `unit`); 1/km that it stops. Before there is light in it: heat in place of green, that 1 km
  // of it sends out (W/m2 to every side, as far as ice takes it up)
  cudaTextureObject_t grid[LEVELS], away;
  cudaTextureObject_t glow, glowAway;  // see `gathered`; times how clear it is there, and that
  cudaTextureObject_t grain, whirl;    // see grainAt and whirlAt
  Cube fine;
  Box far;
  float unit, unitGlow, seam, t, pace;  // unitGlow: of glow and glowAway; pace: see Skin
  cudaTextureObject_t last;  // grid[LAST] as it was in the last picture; and its `unit`
  cudaTextureObject_t beside;  // and grid[LAST] in this picture, before anything shone on it: see `stays`
  Cube then;                 // and where its cells were
  float lastUnit, grows;     // grows: so many times brighter than in there can it have become since then
  float shrinks;             // so many times as far from the middle as now what flies freely was then
  float frees;               // 1/km: and e^frees times more for every km above the hull (see `calm`)
  float ends;                // km from the middle of the station: further out nothing shines
};
constexpr int LAST = 2;
DV float4 gridAt(const Veil& v, float3 p, int level) {
  const float3 q = (toGrid(p) + f3(v.fine.half)) / (v.fine.cell * float(1 << level));
  return tex3D<float4>(v.grid[level], q.x, q.y, q.z);
}
DV float4 awayAt(const Veil& v, float3 p) {
  const float3 q = cellOf(v.far, p);
  return tex3D<float4>(v.away, q.x, q.y, q.z);
}
DV float depthIn(const Veil& v, float3 p) { return v.fine.half - 1.5f * v.fine.cell - length(p); }  // km inside of that part of the grid that is used
DV float4 veilAt(const Veil& v, float3 p) {
  const float in = depthIn(v, p);
  if (in <= 0) return awayAt(v, p);
  const float4 q = gridAt(v, p, 0);
  return in < v.seam ? q * (in / v.seam) + awayAt(v, p) * (1 - in / v.seam) : q;
}
DV float stopsAround(const Veil& v, float3 p) {  // 1/km that is stopped there, as the mean of many cells
  if (depthIn(v, p) > 0) return gridAt(v, p, 3).w;
  const float wide = 1.5f * widthAt(v.far, p);
  float sum = 0;
  for (int n = 0; n < 6; n++) sum += awayAt(v, p + f3(n / 2 == 0, n / 2 == 1, n / 2 == 2) * (n & 1 ? wide : -wide)).w;
  return sum / 6;
}
// How much of the sun's light gets through the gas to p; wide: km, of the cells there; spread: how much wider the cells looked at get with every km
DV float sunThrough(const Veil& veil, float3 p, float3 sun, float wide, float spread) {
  float dim = 0;
  for (float s = .8f * wide; s < 200 && dim < 8;) {
    const float step = fmaxf(wide, spread * s);
    const float3 x = p + sun * (s + .5f * step);
    const float high = length(x) - bp::RK, cells = (high > 0 ? fminf(step, .7f * high) : step) / veil.fine.cell;  // not so coarse that they reach down below the hull
    dim += step * (depthIn(veil, x) > 0 ? gridAt(veil, x, min(max(int(log2f(fmaxf(cells, 1.f))), 0), LEVELS - 1)) : awayAt(veil, x)).w, s += step;
  }
  return dim < 8 ? expf(-.8f * dim) : 0.f;
}
DV void put(cudaSurfaceObject_t s, int x, int y, int z, float4 q) {
  surf3Dwrite(make_ushort4(hull::toHalf(q.x), hull::toHalf(q.y), hull::toHalf(q.z), hull::toHalf(q.w)), s, x * 8, y, z);
}
// Light that comes down a cone from the direction d, cd/m2; wide: its radius 1 km ahead; gap: p lies between or below loose pieces of the hull, and so sees what is below it. As long as
// there is no light in the grid it is the heat (Veil). way: gets how bright it is, times how many km it has come
constexpr float CLOSE_BY = 25;  // km above the hull as it was built: further out it is no longer in the way
DV float3 through(const Views& views, const Veil& v, const Skin& skin, float3 p, float3 d, float wide, bool gap = false, float* way = nullptr) {
  constexpr float DEEP = 2;  // km: it comes up again from no deeper than that
  float3 L = f3(0);
  float clear = 1, far = 0;
  bool below = gap && dot(d, p) < 0;
  for (float s = .6f * v.fine.cell; s < 900 && clear > .01f;) {
    const float radius = wide * s, step = fmaxf(1.1f * radius, .7f * v.fine.cell);
    const float3 x = p + d * (s + .5f * step);
    const float r = length(x);
    if (r > v.ends && dot(d, x) > 0) break;
    float size = 2 * radius;  // km: of the cells to look at
    if (!below) {  // the hull itself is not in the textures: what shines below it comes out through the gaps between its pieces only
      const float3 way = x / r;
      const float4 hull = hullAt(views, way);
      const bool close = r < bp::RK + CLOSE_BY;
      float3 n = way;
      const float high = r - hull.x - (close ? hullShape(way, n) : bp::RK);
      if (close && high < 0 && (!gap || s > DEEP)) {
        const float4 torn = tornAt(skin, way);
        if (torn.x > v.t) break;
        below = true, clear *= opens(torn.y, hull.x, torn.z);
      } else {
        // and no cell may be so large that it reaches down there, where it is a million times brighter: one is looked up as far as 1.5 times its width away, and
        // right below a closed hull there are some empty ones (cooked)
        size = fminf(size, .6f * (fmaxf(high, 0) * fmaxf(dot(n, way), 0) + 2 * v.fine.cell));
      }
    }
    const float4 q = depthIn(v, x) > 0 ? gridAt(v, x, min(int(log2f(fmaxf(size / v.fine.cell, 1.f))), LEVELS - 1)) : awayAt(v, x);
    if (q.w > 0) {
      const float left = expf(-q.w * step);
      const float3 light = f3(q.x, q.y, q.z) / q.w * ((1 - left) * clear);
      L += light, far += lum(light) * s, clear *= left;
    }
    s += step;
  }
  if (way) *way = far / v.unit;
  return L / v.unit;
}
// The light that comes to a place from all sides, lux on something that turns towards it. It is gathered by cones at places that lie APART cells of the grid from
// each other (further out: at the calculation's coarse cells), but only where the way is clear; so none of it gets through a bank of smoke. The calculation
// itself knows that light only for cells that are some 5 km wide: what is white hot in one of them would shine out of it through any amount of smoke
constexpr int APART = 4;
constexpr float SEEPS = .25f;  // where less than this share of a place is clear, the light on the smoke there fades out: if it just ended, that would show as a hard edge
DV float3 gathered(const Views& v, const Veil& veil, float3 p) {
  const float in = depthIn(veil, p), close = clampf(in / veil.seam, 0, 1);
  const float3 a = (toGrid(p) + f3(veil.fine.half)) / (veil.fine.cell * APART), b = cellOf(v.rough, p);
  float4 q = make_float4(0, 0, 0, 0);
  if (close > 0) q = tex3D<float4>(veil.glow, a.x, a.y, a.z) * close;
  if (close < 1) q = q + tex3D<float4>(veil.glowAway, b.x, b.y, b.z) * (1 - close);
  return f3(q.x, q.y, q.z) / (fmaxf(q.w, SEEPS) * veil.unitGlow);
}
__global__ void kGather(Views v, Veil veil, Skin skin, bool away, int n, cudaSurfaceObject_t out) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x, x = i % n, y = i / n % n, z = i / n / n;
  if (z >= n) return;
  const float apart = veil.fine.cell * APART;
  const float3 p = away ? middleOf(v.rough, i) : toStation(f3(x + .5f, y + .5f, z + .5f) * apart - f3(veil.fine.half));
  const float r = length(p);
  const float3 way = p / fmaxf(r, 1e-3f);
  float3 up;
  const bool shut = r < bp::RK + CLOSE_BY && r < hullShape(way, up) + hullAt(v, way).x && tornAt(skin, way).x > veil.t;  // what lies below a closed hull has no part in it
  const float clear = shut ? 0 : expf(-(away ? veilAt(veil, p) : gridAt(veil, p, 2)).w * .5f * (away ? widthAt(v.rough, p) : apart));
  float3 sum = f3(0);
  constexpr int CONES = 26;
  if (clear > .02f) {
    for (int c = 0; c < CONES; c++) {
      const float up = 1 - (c + .5f) * 2 / CONES, side = sqrtf(1 - up * up), turn = 2.3999632f * c;
      const float3 d = f3(side * cosf(turn), side * sinf(turn), up);
      sum += through(v, veil, skin, p, d, .4f) * (.5f * 4 * M_PIf / CONES);
    }
  } else return put(out, x, y, z, make_float4(0, 0, 0, 0));
  sum = sum * (clear * veil.unitGlow);
  put(out, x, y, z, make_float4(sum.x, sum.y, sum.z, clear));
}
// In the calculation a whole cell of gas gets white hot at once, pays for its light, and is dark again in the next picture; and where a piece of the hull tears, all
// that lies below it can be seen at once. In reality gas keeps streaming through, so that it glows steadily. So nothing gets brighter by more than e times while the
// wreck flies SUDDEN metres (from what one would not see in the sun to white heat takes ten times that: a cell), compared with what was next to it, some 3 km
// around the place that it came from, in the last picture: a front may move on, but nothing flashes. If the wreck is so fast that this would be over within a picture, then by no more than
// e^STEEPEST times from one to the next: as long as it flies less than FOLLOWED metres in the meantime, for beyond that no eye could follow it, and all is one flash
constexpr float SUDDEN = 70, UNSEEN = 2e4f, STEEPEST = 2.2f, FOLLOWED = 5000;  // m; cd/m2; -; m
constexpr float FINEST = 1.2e-7f;  // two steps of the smallest numbers that the textures hold: the light of what is very thin may be too little for them, and that does not mean that it was dark
// Plasma that has had no time to cool (youngIn) cannot flash either: what is new there is its front, which flies further from one picture to the next than what is looked
// up here. If the rule held for it, too, all that is new would be black. So for that it ends at the hull
constexpr float FREES = 4;  // 1/km
DV float3 calm(const Veil& v, float3 p, float3 light) {
  const float r = length(p), free = v.frees * fmaxf(r - bp::RK, 0);
  if (depthIn(v, p) <= 0 || v.grows > 1e6f || free > 40) return light;
  const float wide = v.then.cell * float(1 << LAST);
  const float3 from = p * fmaxf(v.shrinks, fminf((bp::RK + wide) / fmaxf(r, 1), 1));  // what is there now was further in then, or its front would be dark: but not below the hull
  const float3 q = (toGrid(from) + f3(v.then.half)) / wide;
  const float4 was = tex3D<float4>(v.last, q.x, q.y, q.z);
  const float most = (UNSEEN + (was.w > 0 ? v.grows * (lum(f3(was.x, was.y, was.z)) + FINEST) / (was.w * v.lastUnit) : 0.f)) * expf(free), now = lum(light);
  return now > most ? light * (most / now) : light;
}
// White hot gas gives some of its heat to what is cold and dark beside it, some 3 km around: so it does not end there all at once, but gets darker and redder on the
// way. Which share of its light (cd/m2) is left at p
DV float stays(const Veil& v, const White& hot, float3 p, float light) {
  const float in = depthIn(v, p);
  if (in <= 0 || light <= 0) return 1;
  const float3 q = (toGrid(p) + f3(v.fine.half)) / (v.fine.cell * float(1 << LAST));
  const float4 all = tex3D<float4>(v.beside, q.x, q.y, q.z);
  if (all.w <= 0) return 1;
  return 1 + (powf(clampf(lum(f3(all.x, all.y, all.z)) / (all.w * v.unit * light), 1e-3f, 1), hot.gives) - 1) * fminf(in / v.seam, 1);
}
// What a cell holds, as light. wide: km, of the cell; the hull itself is not in here, for it is drawn piece by piece. It takes three rounds. 0: what stops light,
// and its heat (Veil); 1: with what shines by itself; 2: and with what the sun and all that shine on
DV float4 cooked(const Views& v, const Looks& k, const Veil& veil, const Skin& skin, Spot q, float3 p, float wide, int round) {
  if (q.white + q.spray + q.haze + q.lumps <= 0) return make_float4(0, 0, 0, 0);
  const float r = length(p);
  const float3 way = p / fmaxf(r, 1e-3f);
  if (r < bp::RK + 60) {
    const float4 hull = hullAt(v, way);
    float3 n;
    const float deep = hullShape(way, n) + hull.x - r;
    // nobody sees through a closed hull, but between coarse cells its light would leak out
    if (deep > -wide && deep < 4 * wide && tornAt(skin, way).x > k.t) return make_float4(0, 0, 0, 0);
    if (deep < 2.5f * v.fine.cell && hull.y > .1f) q.lumps = 0;
  }
  const float tight = q.lumps > 0 ? q.tight / q.lumps : 1000, warm = q.lumps > 0 ? q.warm / q.lumps : 300;
  const Clear clear = clearing(k, whiteStops(k, q), q.white, r);
  const float white = clear.hot, smoke = smokeStops(k, q.haze, q.smoke, lum(givenAt(v, p).lux), widthAt(v.rough, p)), wreck = wreckStops(k, q.lumps, tight),
              all = white + clear.lines + q.spray + smoke + wreck;
  if (all <= 1e-8f) return make_float4(0, 0, 0, 0);
  const float few = fminf(1, DEEPEST / (wide * all));  // nobody sees deeper into a cell than this, and the textures hold no larger numbers
  if (round == 0) {
    const auto heat = [](float T, float skin) { return 5.67e-8f * powf(T * skin, 4) * iceTakes(T * skin) / 3.1415927f; };
    const float sends = (white > 0 ? heat(hotOf(q), 1) * white : 0) + heat(dullOf(q), SKIN) * (smoke + q.spray) + heat(warm, 1) * wreck;
    return make_float4(0, sends * few * veil.unit, 0, all * few);
  }
  float3 light = f3(0), glow = f3(0);
  float burns = 0;  // see ablaze
  if (round > 1) {
    glow = gathered(v, veil, p), burns = ablaze(k, lum(glow));
    if (white > .5f * all) glow = f3(0);
    const float3 sun = k.lux * (sunThrough(veil, p, k.sun, wide, .35f) * pastBall(v, p, k.sun, 1e6f, k.t));
    light = (sun + glow) * ((.15f * q.spray + .4f * smoke + .13f * wreck) * (.4f / 3.1415927f));
  }
  if (white > 0) {
    const float3 own = shine(k, fmaxf(hotOf(q), burns));
    light += own * (white * (round > 1 ? stays(veil, k.white, p, lum(own)) : 1.f));
  }
  if (clear.lines > 0) light += shine(k, afterglow(q.white)) * clear.lines;
  light += shine(k, fmaxf(dullOf(q) * SKIN_SHOWS, heated(k, lum(glow)))) * (smoke + q.spray);
  if (wreck > 0) light += shine(k, fmaxf(fminf(fmaxf(warm, heated(k, lum(glow))), 2300.f), burns)) * (.7f * wreck);
  light = calm(veil, p, light / all) * all;
  const auto fits = [&](float x) { return fminf(x * few * veil.unit, 6e4f); };
  return make_float4(fits(light.x), fits(light.y), fits(light.z), all * few);
}
__global__ void kCook(Views v, Looks k, Veil veil, Skin skin, int round, cudaSurfaceObject_t out) {
  const Line line = myLine(v.fine.n, 2);
  const auto at = [&](int i) { return (i + .5f) * v.fine.cell - v.fine.half; };  // as the grid counts it
  for (int z = 0; z < v.fine.n; z++)
    put(out, line.a, line.b, z, cooked(v, k, veil, skin, v.spot[cellOf(line, z)], toStation(f3(at(line.a), at(line.b), at(z))), v.fine.cell, round));
}
__global__ void kCookAway(Views v, Looks k, Veil veil, Skin skin, int round, cudaSurfaceObject_t out) {
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x, n = v.far.n;
  if (i >= n * n * n) return;
  const int x = int(i % n), y = int(i / n % n), z = int(i / n / n);
  const float3 p = sideOf(v.far, x + .5f, y + .5f, z + .5f);
  put(out, x, y, z, cooked(v, k, veil, skin, v.away[i], p, widthAt(v.far, p), round));
}
// Every cell and its neighbours in one, 1 2 1 to each side: or thick smoke, which is there or is not, would show the steps of the cells
__global__ void kSoften(cudaTextureObject_t from, cudaSurfaceObject_t to, int n) {
  const Line line = myLine(n, 2);
  for (int z = 0; z < n; z++) {
    float4 q = make_float4(0, 0, 0, 0);
    for (int i = 0; i < 8; i++) q = q + tex3D<float4>(from, line.a + (i & 1), line.b + (i >> 1 & 1), z + (i >> 2)) * .125f;
    put(to, line.a, line.b, z, q);
  }
}
__global__ void kCoarser(cudaTextureObject_t from, cudaSurfaceObject_t to, int n) {  // n: cells a side of `to`
  const int i = blockIdx.x * blockDim.x + threadIdx.x, x = i % n, y = i / n % n, z = i / n / n;
  if (z >= n) return;
  put(to, x, y, z, tex3D<float4>(from, 2 * x + 1.f, 2 * y + 1.f, 2 * z + 1.f));
}

// ---- the light of the gas on the hull, for every direction: gathered by cones that get wider with the way
constexpr int SHED_U = 1024, SHED_V = 512;
struct Shed {
  float4 *lux, *from;  // as Given, but `from` still times the light: or between a lit place and a dark one the light would seem to come from all sides, and draw a bright line there.
                       // Last in `from`: how many km the light has come, times the light
};
DV Given shedAt(const Shed& s, float3 d) {
  const float2 w = wayOf(d);
  const float x = w.x * SHED_U - .5f, y = clampf(w.y * SHED_V - .5f, 0, SHED_V - 1.001f);
  const int a = int(floorf(x)), b = int(y);
  const float f = x - a, h = y - b;
  const auto at = [&](const float4* m, int p, int q) { return m[q * SHED_U + ((p % SHED_U) + SHED_U) % SHED_U]; };
  const auto mix = [&](const float4* m) { return (at(m, a, b) * (1 - f) + at(m, a + 1, b) * f) * (1 - h) + (at(m, a, b + 1) * (1 - f) + at(m, a + 1, b + 1) * f) * h; };
  const float4 lux = mix(s.lux), from = mix(s.from);
  const float3 light = f3(lux.x, lux.y, lux.z);
  return {light, f3(from.x, from.y, from.z) / fmaxf(lum(light), 1e-9f)};
}
// What has just got out through a hole lies low over the horizon for most of the hull around it. So the cones are the closer together, and the narrower, the lower they look: half of
// them no higher than 15 degrees. So few would show as rays nevertheless: so the places in every square of EACH x EACH look along different ones, and then share what they have
// found (kShare)
constexpr int EACH = 4;
__global__ void kShed(Views v, Veil veil, Skin skin, Shed out) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= SHED_U * SHED_V) return;
  constexpr int CONES = 160;
  const int x = i % SHED_U, y = i / SHED_U;
  const float3 way = wayAt((x + .5f) / SHED_U, (y + .5f) / SHED_V);
  float3 n, a, b, sum = f3(0), from = f3(0);
  float far = 0;
  const float3 p = way * (hullShape(way, n) + hullAt(v, way).x) + n * (1.3f * v.fine.cell);
  onb(n, a, b);
  const int mine = ((x % EACH) * 5 + (y % EACH) * 7 + (x / 2 % 2) * 3) % (EACH * EACH);
  for (int c = 0; c < CONES; c++) {  // over the half of the sky that it sees
    const float u = (c + (mine + .5f) / (EACH * EACH)) / CONES, up = u * u, side = sqrtf(1 - up * up), turn = 2.3999632f * c + 6.2831853f * (x % EACH + EACH * (y % EACH) + .5f) / (EACH * EACH),
                part = 4 * M_PIf * u / CONES;  // of the sky: 2 pi for all of them
    const float3 d = a * (side * cosf(turn)) + b * (side * sinf(turn)) + n * up;
    float come;
    const float3 L = through(v, veil, skin, p, d, fmaxf(.21f * sqrtf(u), .03f), false, &come) * part;
    sum += L, from += d * lum(L), far += come * part;
  }
  out.lux[i] = make_float4(sum.x, sum.y, sum.z, 0), out.from[i] = make_float4(from.x, from.y, from.z, far);
}
__global__ void kShare(Shed in, Shed out) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= SHED_U * SHED_V) return;
  float4 lux = make_float4(0, 0, 0, 0), from = lux;
  float n = 0;
  for (int b = -EACH / 2; b <= EACH / 2; b++)
    for (int a = -EACH / 2; a <= EACH / 2; a++) {
      const float w = (abs(a) == EACH / 2 ? .5f : 1.f) * (abs(b) == EACH / 2 ? .5f : 1.f);  // every one of the EACH x EACH once
      const int k = min(max(i / SHED_U + b, 0), SHED_V - 1) * SHED_U + (i % SHED_U + a + SHED_U) % SHED_U;
      lux = lux + in.lux[k] * w, from = from + in.from[k] * w, n += w;
    }
  out.lux[i] = lux * (1 / n), out.from[i] = from * (1 / n);
}
// Light takes its time: what falls on a hull 100 km away left the gas .3 ms before. In a film that runs ten thousand times slower than the world one sees it get there
constexpr double LIGHT = 299792.458;  // km/s
struct Past {  // the light on the hull in the last pictures, the oldest first
  static constexpr int MOST = 96;
  Shed shed[MOST];
  float ago[MOST];  // s
  int many;
};
__global__ void kArrives(const Past past, Shed out) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= SHED_U * SHED_V) return;
  int k = past.many - 1;  // the last of them that is too young for the light of it to have got there
  // How far the light has to come differs little from one place to the next. So the mean of all around counts, some 5 km each way: or the light would not come up in one line but in lumps,
  // like the edge of a cloud, for each place has met something else with its few cones
  constexpr int WIDE = 8, APART = 3;  // so many places each way, so far apart in the map
  float light = 0, far = 0;
  for (int b = -WIDE; b <= WIDE; b++)
    for (int a = -WIDE; a <= WIDE; a++) {
      const int j = min(max(i / SHED_U + APART * b, 0), SHED_V - 1) * SHED_U + (i % SHED_U + APART * a + SHED_U) % SHED_U;
      const float w = expf(-(a * a + b * b) * (4.5f / (WIDE * WIDE)));
      light += lum(f3(past.shed[k].lux[j].x, past.shed[k].lux[j].y, past.shed[k].lux[j].z)) * w, far += past.shed[k].from[j].w * w;
    }
  const float late = light > 0 ? far / light / float(LIGHT) : 0;
  while (k > 1 && past.ago[k - 1] < late) k--;
  const float part = k > 0 ? clampf((late - past.ago[k]) / (past.ago[k - 1] - past.ago[k]), 0, 1) : 0;
  const Shed &a = past.shed[k], &b = past.shed[max(k - 1, 0)];
  const auto at = [&](int j, float4& lux, float4& from) { lux = a.lux[j] * (1 - part) + b.lux[j] * part, from = a.from[j] * (1 - part) + b.from[j] * part; };
  float4 lux, from, softLux = make_float4(0, 0, 0, 0), softFrom = softLux;
  at(i, lux, from);
  // Where the light only grazes the hull, every step of the grid in what shines throws an edge five times as wide as itself: lumps again. So there it is shared out over some 2 km
  constexpr int NEAR = 8;
  constexpr float SPREAD = 4;  // of the places in the map
  const float3 way = wayAt((i % SHED_U + .5f) / SHED_U, (i / SHED_U + .5f) / SHED_V);
  const float up = dot(f3(from.x, from.y, from.z), way) / fmaxf(lum(f3(lux.x, lux.y, lux.z)), 1e-9f), low = 1 - smooth(.12f, .4f, up);
  if (low > 0) {
    float all = 0;
    for (int y = -NEAR; y <= NEAR; y++)
      for (int x = -NEAR; x <= NEAR; x++) {
        const float w = expf(-(x * x + y * y) / (2 * SPREAD * SPREAD));
        float4 l, f;
        at(min(max(i / SHED_U + y, 0), SHED_V - 1) * SHED_U + (i % SHED_U + x + SHED_U) % SHED_U, l, f);
        softLux = softLux + l * w, softFrom = softFrom + f * w, all += w;
      }
    lux = lux * (1 - low) + softLux * (low / all), from = from * (1 - low) + softFrom * (low / all);
  }
  out.lux[i] = lux, out.from[i] = from;
}

// Where the light only grazes the hull, every step of the grid in what shines throws an edge five times as wide as itself, and the hull gets blotches. So there it is shared out over some 3 km
// (kArrives does that as well, for the light in slow motion)
__global__ void kGraze(Shed in, Shed out) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= SHED_U * SHED_V) return;
  constexpr int NEAR = 14, EVERY = 2;
  constexpr float SPREAD = 7;  // of the places in the map
  const float3 way = wayAt((i % SHED_U + .5f) / SHED_U, (i / SHED_U + .5f) / SHED_V);
  float4 lux = make_float4(0, 0, 0, 0), from = lux;
  float all = 0;
  for (int y = -NEAR; y <= NEAR; y += EVERY)
    for (int x = -NEAR; x <= NEAR; x += EVERY) {
      const float w = expf(-(x * x + y * y) / (2 * SPREAD * SPREAD));
      const int k = min(max(i / SHED_U + y, 0), SHED_V - 1) * SHED_U + (i % SHED_U + x + SHED_U) % SHED_U;
      lux = lux + in.lux[k] * w, from = from + in.from[k] * w, all += w;
    }
  // how high the light stands goes by the mean, too, or the blotches would decide where they are evened out
  const float up = dot(f3(from.x, from.y, from.z), way) / fmaxf(lum(f3(lux.x, lux.y, lux.z)), 1e-9f), low = 1 - smooth(.15f, .45f, up);
  out.lux[i] = in.lux[i] * (1 - low) + lux * (low / all), out.from[i] = in.from[i] * (1 - low) + from * (low / all);
}

struct Scenery {  // all that a ray can meet
  Views v;
  Looks k;
  Veil veil;
  Shed shed, warm;  // warm: in place of green, the heat that ice up there would take up, W/m2
  HullAtlas atlas;
  Skin skin;
  Relief relief;
  Air air;
  float lamps;  // s since the power began to fail; < 0: all lamps burn
  float gentle = 0;  // see Show
};
