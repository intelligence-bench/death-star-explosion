// wedge.h - gas, smoke and small wreck as finely as the camera sees them: the space in front of it, cut into small cells, one for every pixel and many behind each
// other. Along every pixel they begin where the first matter lies, and where it gets so dense that one sees its outside they are about as deep as wide; from there on they
// get deeper and deeper, to both sides. Every bit (bits.h) that can be seen is split into smaller ones, and they fill the cells with what they stop, hand on and shine. Then
// the light of every cell is worked out, and all of it is added up from front to back.
//   How hot the bits are, how much of everything there is and how much light falls on it comes from the calculation's own cells (Spot, Veil).
//   What is drawn by chance here, in what is too small for those cells: which part of the station was light and which was heavy, and the eddies that stir it (Stray).
#pragma once
#include "mist.h"
#include "relief.h"

constexpr int SIZES = 4;  // of its cells, each twice as wide as the one before. A bit goes into cells so wide that a good many of them share one, or one would see single bits
struct Reach {         // of the cells of a pixel, km ahead of the eye
  float dense, ends;   // where one comes to the outside of something dense; and what lies further than this nobody can see any more
  float grows;         // on the way there every cell is e^grows times as deep as the one behind it
};
struct Wedge {
  int w, h, d;         // cells across, down, and behind each other ...
  int front;           // ... and so many of these lie in front of what is dense
  float first, grows;  // km that a cell is deep there; and every one behind it is e^grows times as deep as the one before
  CamPose from, to;    // the camera as the shutter opens and closes; km
  float lasts;         // s that it is open
  Reach* reach;        // for every pixel
  // What the bits in a cell add up to: 1/km that they stop; which part of that they hand on of the light that falls on them, or for plasma, which hands on none, as a
  // number below 0 which part of it was not steel (colourOfLines); what they shine, cd/m2 times 1/km; and the share of the cell that they fill. Then (kShine), of the smallest cells: what they stop, and their light, cd/m2, if one could not see through them. At last
  // (kThrough): the light of all that lies in front of the far side of a cell, and how clear the way up to there is
  float4* cell[SIZES];
  float *nooks, *folds, *creases;  // for every cell[NOOKS]: how deep it lies in a fold of white hot gas, a small one or a large one, and in one of smoke (kFolds)
  float2* wanders[2];              // and the mean of the light around it (kWanders)
  unsigned* odd;                   // so many of them came out as no number at all, or an endless one (kShine)
  size_t cells(int l) const { return size_t((w + (1 << l) - 1) >> l) * ((h + (1 << l) - 1) >> l) * ((d + (1 << l) - 1) >> l); }
};
HD int sideAt(int n, int l) { return (n + (1 << l) - 1) >> l; }
HD size_t cellIn(const Wedge& w, int l, int x, int y, int k) { return (size_t(y) * sideAt(w.w, l) + x) * sideAt(w.d, l) + k; }
struct Place {  // of a thread's cell
  int x, y, k;
};
DV Place myCell(const Wedge& w, int l, size_t i) {
  const int W = sideAt(w.w, l), D = sideAt(w.d, l);
  return {int(i / D % W), int(i / D / W), int(i % D)};
}
DV const Reach& reachAt(const Wedge& w, int l, int x, int y) {  // in the middle of a cell
  const int half = (1 << l) >> 1;
  return w.reach[size_t(min((y << l) + half, w.h - 1)) * w.w + min((x << l) + half, w.w - 1)];
}
DV const Reach& reachOf(const Wedge& w, float x, float y) { return w.reach[size_t(clampf(y, 0, w.h - 1.f)) * w.w + int(clampf(x, 0, w.w - 1.f))]; }  // x, y: in pixels
HD float grown(float grows, float k) { return expm1f(grows * k) / grows; }  // so many times as deep as the first of them are k cells that get deeper and deeper
HD float aheadOf(const Wedge& w, const Reach& r, float k) {                  // km from the eye to number k
  return k < w.front ? r.dense - w.first * grown(r.grows, w.front - k) : r.dense + w.first * grown(w.grows, k - w.front);
}
HD float deepIn(const Wedge& w, const Reach& r, float k) { return w.first * expf(k < w.front ? r.grows * (w.front - k) : w.grows * (k - w.front)); }  // km that a cell there is deep
HD float cellFrom(const Wedge& w, const Reach& r, float ahead) {  // the number of the cell so far ahead
  const float in = ahead - r.dense, grows = in < 0 ? r.grows : w.grows, k = log1pf(fmaxf(fabsf(in) * grows / w.first, -.9999f)) / grows;
  return in < 0 ? w.front - k : w.front + k;
}
HD CamPose poseIn(const Wedge& w, float f) {  // f: which part of the time that the shutter is open has gone by
  return {lerp3(w.from.p, w.to.p, f), normalize(lerp3(w.from.r, w.to.r, f)), normalize(lerp3(w.from.u, w.to.u, f)), normalize(lerp3(w.from.f, w.to.f, f)), w.from.tanv + (w.to.tanv - w.from.tanv) * f};
}
HD float pixelIn(const Wedge& w, float ahead) { return 2 * ahead * w.from.tanv / w.h; }  // km that a pixel is wide there
HD float3 onPicture(const Wedge& w, const CamPose& c, float3 p) {                         // where p is seen, in pixels; and how far ahead it is, km
  const float3 q = p - c.p;
  const float ahead = dot(q, c.f), s = .5f * w.h / (fmaxf(ahead, 1e-3f) * c.tanv);
  return f3(.5f * w.w + dot(q, c.r) * s, .5f * w.h - dot(q, c.u) * s, ahead);
}
// From the eye to a place in the picture, up to where that is 1 km ahead. Not by way of placeIn: an eye far away stands at large numbers, and so small a step from there gets rounded
HD float3 wayTo(const Wedge& w, const CamPose& c, float x, float y) {
  const float s = pixelIn(w, 1);
  return c.f + c.r * ((x - .5f * w.w) * s) + c.u * ((.5f * w.h - y) * s);
}
HD float3 placeIn(const Wedge& w, const CamPose& c, float x, float y, float ahead) { return c.p + wayTo(w, c, x, y) * ahead; }
// The larger cells around a place, two behind each other in each of four columns, and how much each of them counts: evenly from one to the next. They are found by how far
// ahead they are, not by their number: where one cloud ends in front of another the cells of a column begin kilometres further away than those beside them, and by number
// one would get to see their rows and columns as fine lines
struct Nearby {
  size_t cell[8];
  float part[8];
};
template <class T>
DV T meanOf(const T* what, const Nearby& q) {
  T sum = {};
  for (int n = 0; n < 8; n++) sum = sum + what[q.cell[n]] * q.part[n];
  return sum;
}
DV float numberOf(const Wedge& w, int l, int x, int y, float ahead) {  // of the cell so far ahead in a column: 0 in the middle of the first, 1 in the middle of the next
  return clampf(cellFrom(w, reachAt(w, l, x, y), ahead) / float(1 << l) - .5f, 0, sideAt(w.d, l) - 1.001f);
}
DV Nearby nearbyAt(const Wedge& w, int l, float x, float y, float ahead) {  // x, y: in pixels; ahead: km
  const float s = 1 / float(1 << l), u = x * s - .5f, v = y * s - .5f, a = floorf(u), b = floorf(v);
  Nearby o;
  for (int n = 0; n < 4; n++) {
    const int i = min(max(int(a) + (n & 1), 0), sideAt(w.w, l) - 1), j = min(max(int(b) + (n >> 1), 0), sideAt(w.h, l) - 1);
    const float part = (n & 1 ? u - a : 1 - u + a) * (n >> 1 ? v - b : 1 - v + b), z = numberOf(w, l, i, j, ahead);
    const int k = int(z);
    o.cell[2 * n] = cellIn(w, l, i, j, k), o.cell[2 * n + 1] = o.cell[2 * n] + 1;
    o.part[2 * n] = part * (1 - z + k), o.part[2 * n + 1] = part * (z - k);
  }
  return o;
}

// ---- where the cells of a pixel begin, and what is hidden: for every COARSE x COARSE pixels, by the calculation's cells
constexpr int COARSE = 8;
constexpr float HIDES = 16, SHOWS = .4f;                         // optical depth that nobody sees anything through; and that shows where something dense begins
constexpr float FAINT = 1e-5f;                                   // optical depth of a cell of the calculation that nobody sees
constexpr float ASIDE = .05f;                                    // so much of its way matter has been pushed aside (Stray)
HD float faster(bool flows) { return flows ? .3f : .09f; }  // and by such a share gas, or wreck, is faster than the mean if it is very light
__global__ void kReach(Scenery e, Wedge w, float far, float3* out) {  // where matter begins, where it gets dense, and where nobody sees
  // any further. far: km from the middle: there is nothing further out
  const int i = blockIdx.x * blockDim.x + threadIdx.x, W = sideAt(w.w, 3), x = i % W, y = i / W;
  if (y >= sideAt(w.h, 3)) return;
  const Views& v = e.v;
  const CamPose c = poseIn(w, .5f);
  const float3 way = wayTo(w, c, (x + .5f) * COARSE, (y + .5f) * COARSE), d = normalize(way);
  const float a = 1 / length(way), close = -dot(c.p, d), miss = length(c.p + d * close), half = sqrtf(fmaxf(far * far - miss * miss, 0));
  const float misty = e.air.fast > 0 ? e.skin.highest : 0;
  float begins = -1, dense = -1, ends = -1, dim = 0;
  for (float s = fmaxf(close - half, .02f * close); s < close + half && ends < 0;) {
    const float3 p = c.p + d * s;
    const float r = length(p), in = depthIn(e.veil, p), wide = in > 0 ? v.fine.cell : widthAt(v.far, p);
    const float step = fminf(.7f * wide, fmaxf(.7f * v.fine.cell, .3f * r)), stops = (in > 0 ? gridAt(e.veil, p, 1) : awayAt(e.veil, p)).w;
    const bool foggy = misty > 0 && r > 60 && r < bp::RK + 15 + misty && fogAt(e, p).stops > 1e-5f;
    float3 n;
    const float3 up = p / fmaxf(r, 1e-3f);
    const bool hull = r < bp::RK + 60 && r < hullShape(up, n) + hullAt(v, up).x + wide, shut = hull && tornAt(e.skin, up).x > e.skin.closes;
    if (begins < 0 && (stops * wide > FAINT || foggy || hull)) begins = s - 3 * wide - .5f * fmaxf(faster(true), ASIDE) * fmaxf(r - bp::RK, 0);  // what is light runs ahead
    dim += stops * step;
    if (dense < 0 && (shut || dim > SHOWS)) dense = s - 3 * wide;
    if (shut || dim > HIDES) ends = s + 3 * wide + (shut ? 0 : faster(true) * fmaxf(r - 60, 0));
    s += step;
  }
  if (begins < 0) begins = close - 5, ends = 0;  // nothing there: at the rim of the cloud its outside is about that far away
  if (dense < 0) dense = close;
  if (ends < 0) ends = close + half;
  begins = fmaxf(begins, .02f * close);
  out[i] = f3(begins, fmaxf(dense, begins), ends) * a;
}
__global__ void kReachMost(const float3* in, float3* out, int W, int H) {  // the nearest and the furthest of all around ...
  const int i = blockIdx.x * blockDim.x + threadIdx.x, x = i % W, y = i / W;
  if (y >= H) return;
  float3 o = f3(1e9f, 1e9f, 0);
  for (int n = -2; n <= 2; n++)
    for (int m = -2; m <= 2; m++) {
      const float3 q = in[min(max(y + n, 0), H - 1) * W + min(max(x + m, 0), W - 1)];
      o = f3(fminf(o.x, q.x), fminf(o.y, q.y), fmaxf(o.z, q.z));
    }
  out[i] = o;
}
__global__ void kReachSoft(const float3* in, float3* out, int W, int H) {  // ... and the mean of that
  const int i = blockIdx.x * blockDim.x + threadIdx.x, x = i % W, y = i / W;
  if (y >= H) return;
  float3 o = f3(0);
  for (int n = -2; n <= 2; n++)
    for (int m = -2; m <= 2; m++) o += in[min(max(y + n, 0), H - 1) * W + min(max(x + m, 0), W - 1)] * .04f;
  out[i] = o;
}
__global__ void kReachAll(Wedge w, const float3* in, int W, int H) {  // for every pixel
  const int i = blockIdx.x * blockDim.x + threadIdx.x, x = i % w.w, y = i / w.w;
  if (y >= w.h) return;
  const float u = clampf((x + .5f) / COARSE - .5f, 0, W - 1.001f), v = clampf((y + .5f) / COARSE - .5f, 0, H - 1.001f);
  const int a = int(u), b = int(v);
  const float3* q = in + b * W + a;
  const float3 r = (q[0] * (1 - u + a) + q[1] * (u - a)) * (1 - v + b) + (q[W] * (1 - u + a) + q[W + 1] * (u - a)) * (v - b);
  // the cells in front of what is dense have to reach just as far as to where matter begins
  const float much = fmaxf((r.y - r.x) / w.first, .4f * w.front);
  float low = -.1f, high = .2f;
  for (int n = 0; n < 24; n++) {
    const float g = .5f * (low + high);
    (grown(g, float(w.front)) < much ? low : high) = g;
  }
  const float g = .5f * (low + high);
  w.reach[i] = {r.y, r.z, copysignf(fmaxf(fabsf(g), 1e-5f), g)};
}

// ---- what is too small for the calculation's cells
// The station was not the same everywhere: halls and tanks lie beside armour and machines, of all sizes. What was light there has been thrown out faster and has become hotter,
// what was heavy lags behind. Where the one rushes past the other eddies roll up, and in each of them smaller ones: so what is dark and what is bright gets drawn out to
// threads and rolled in, and it billows. Nothing out there evens that out again
struct Stray {
  float light;  // about -1 to 1: from heavy to light
  float3 by;    // km that it has strayed from where the calculation has it
};
// wider: so many times as wide it has become since it was built; flown: km; from: way from the middle of the station, km; white: share of it that is white hot;
// pixel: km that a point of the picture is wide there
DV Stray strayAt(const Veil& veil, const White& hot, const Stirs& stirs, float3 built, float wider, float3 from, float flown, float faster, float white, float pixel) {
  constexpr float LARGEST = 23.2f, NEXT = .42f;  // km in the station; and so much smaller each next kind is
  const float widest = 40 + .15f * flown;       // km as it is now: what is larger the calculation has itself ...
  const float finest = fmaxf(.35f + (hot.finest - .35f) * white, stirs.fine * pixel);  // ... and what is smaller would only be noise
  constexpr int KINDS = 8, BROAD = 2;  // the first of them only in white hot gas: it breaks out in fingers, through what was light and past what was heavy
  Stray s = {0, f3(0)};
  float3 rolled = f3(0);  // km in the station that eddies have carried it, the largest first: the smaller ones ride on them
  const float r = length(from), out = smooth(bp::RK, 1.4f * bp::RK, r);  // ... and moves it only once it is out: nothing gets through a closed hull. Until then it is just brighter here and darker there
  const float3 way = from / fmaxf(r, 1e-3f);
  const float begins = fmaxf(logf(LARGEST * wider / widest) / -logf(NEXT), 0);
  float wide = LARGEST * powf(NEXT, floorf(begins)), counts = .62f;
#pragma unroll
  for (int n = 0; n < KINDS; n++, wide *= NEXT) {
    const float now = wide * wider, k = floorf(begins) + n;
    float part = (n ? 1 : 1 - begins + floorf(begins)) * smooth(.5f * finest, finest, now);
    if (part > 0) {
      const float3 shift = f3(3.1f * k, 7.7f * k, 1.3f * k);
      const float light = grainAt(veil.grain, built / wide + shift).w;
      part *= k < BROAD ? hot.broad * white : 1 - (1 - hot.calmer) * white * (1 - smooth(hot.small, hot.large, now));
      s.light += light * counts * part;
      if (k < BROAD) part *= out;
      s.by += way * (light * part * fminf(faster * counts * flown, (k < BROAD ? .35f : stirs.runs) * now));
      rolled += carried(veil.whirl, (built + rolled) / wide + shift, part * fminf(ASIDE * counts * flown / now, stirs.rolls)) * wide;
    }
    if (k >= BROAD) counts *= .8f;
  }
  return s.by += rolled * wider, s;
}
constexpr float HOTTER = .1f;  // so much hotter what is very light has become
// White hot gas has widened so much since it was built, 30 times and more along every axis, that what lies side by side in it comes from places far apart in the station: which of them were
// light would only be noise. What makes it uneven are the gaps in the wreck that it had to get through: behind each a jet, and where these rub against each other eddies and smaller
// eddies. From then on nothing holds it together, and all of that grows as the cloud does. Heads that have been out for long are cooler; between them one sees into what is
// still hot: threads. All of it flies straight on, so that seen from the middle nothing in it ever turns or moves aside: what there is belongs to a direction, and grows. But one sees
// deeper and deeper into it; `deeper`: so much of that counts, or it would seem to boil. p: km from the middle; finest: km. Returns about -1 to 1: how bright it is there.
// from, to: only so many of its kinds, the largest first. What is smaller than the bits every cell of the picture looks up for itself (kShine): as the cloud grows ever finer things come in sight
constexpr int CARRIED = 5, KINDS_LONE = 7, KINDS_ALL = 11;  // kinds that the bits carry; where all was plasma; and all there are
DV float boilsAt(const Veil& veil, const White& hot, float3 p, float swollen, float finest, float veins, float deeper, int from, int to) {  // veins: see White
  constexpr float NEXT = .5f, MEAN = .29f, EVENS = 1.65f;  // MEAN: of how large grainAt is, either way; EVENS: so that threads vary as much as clouds do
  const float largest = hot.eddy * swollen, out = fmaxf(length(p) / (bp::RK * swollen), .05f);
  float3 x = p * ((1 - deeper + deeper * out) / (out * largest)) + f3(5.3f, 9.1f, 2.7f) * hot.chance;
  float sum = 0, counts = .5f, now = largest;
  for (int n = 0; n < to; n++, now *= NEXT, counts *= hot.smaller, x = x * (1 / NEXT) + f3(3.7f, 1.9f, 8.3f)) {
    const float part = smooth(.5f * finest, finest, now);
    if (part <= 0) break;
    x += whirlAt(veil.whirl, x * .7f) * hot.bends;  // the larger ones carry the smaller ones along
    if (n < from) continue;
    const float q = grainAt(veil.grain, x).w, thread = (MEAN - fabsf(q)) * EVENS;
    sum += counts * part * (q + (thread - q) * veins);
  }
  return sum * hot.boils;
}

// Gas that one sees into has come out in bubbles: what was light and hot has broken through the heavy wreck that it pushed ahead of itself, and what was heavy is left between them as a net
// of threads, drawn out to the outside as all of it flew apart. What is left of a supernova looks like that. Such gas shines with the square of how dense it is, so most of its light
// comes from the threads. Returns how many times as bright as on average it is at p
DV float threadsAt(const Veil& veil, const White& hot, float3 p, float swollen, float pixel) {
  constexpr int KINDS = 3;  // of meshes, each with smaller ones in it
  constexpr float NEXT = .4f, PART[KINDS] = {.5f, .33f, .17f}, BENDS = .4f, FRAYS = .04f, SPREAD = .36f, STEEP = 2.5f;  // SPREAD, STEEP: how large grainAt is, and how fast it changes
  constexpr float LEAST = 1.4f;  // so many pixels a thread is thick at least, from its middle: thinner, too few bits would lie in it, and it would be a row of dots
  const float big = bp::RK * swollen;
  float3 x = p * (powf(dot(p, p) / (big * big) + .05f, -.33f) / (hot.net * swollen));  // that makes them three times as long as wide
  float sum = 1, wide = hot.net * swollen;
#pragma unroll
  for (int n = 0; n < KINDS; n++, wide *= NEXT, x = x * (1 / NEXT) + f3(3.7f, 1.9f, 8.3f)) {
    x += whirlAt(veil.whirl, x * .6f) * BENDS + whirlAt(veil.whirl, x * 2.6f) * FRAYS + whirlAt(veil.whirl, x * 9.f) * (.3f * FRAYS);
    // A thread runs where two of these numbers are 0. Every one of them is 0 at all corners of its lattice, so that threads would run from one to the next, round right angles: so each is
    // the sum of two, from lattices that are turned against each other
    const float4 q = grainAt(veil.grain, x), o = grainAt(veil.grain, f3(.36f * x.x + .48f * x.y - .8f * x.z, .6f * x.y - .8f * x.x, .48f * x.x + .64f * x.y + .6f * x.z) + f3(2.4f, 6.6f, 5.1f));
    const float a = (q.x + o.y) * .7071f, b = (q.w + o.z) * .7071f, thin = fmaxf(hot.thin, STEEP * LEAST * pixel / wide), off = 1 + (a * a + b * b) / (thin * thin);
    sum += hot.knit * PART[n] * smooth(8, 20, wide / pixel) * (fmaxf(1 + 2 * q.y, 0) * SPREAD * SPREAD / (thin * thin * off * sqrtf(off)) - 1);
  }
  return sum;
}

struct Shows {
  float light;  // about -1 to 1: how bright it is there compared with what lies around it
  float net;    // see threadsAt; 1 where one sees nothing but the outside
};
// The same for all that flows; strays: km from there it is drawn (Stray), and there all of this has to be, or it would be as blurred as that is far; other: `light` of what is not
// white hot; sees: see Matter; pixel: km that one is wide there
DV Shows lightAt(const Scenery& e, float3 p, float3 strays, float white, float sees, float pixel, float other) {
  const White& hot = e.k.white;
  const float own = white + (sees - white) * e.k.lone, deeper = hot.deeper + (1 - hot.deeper) * e.k.lone;  // where all is plasma, as long as one only sees its outside, that still shows what was built where
  return {own > 0 ? other + (boilsAt(e.veil, hot, p + strays, e.k.swollen, fmaxf(hot.finest, e.k.stirs.fine * pixel), hot.veins + (1 - hot.veins) * sees * e.k.lone, deeper, 0, e.k.lone > 0 ? KINDS_LONE : CARRIED) - other) * own : other,
          sees > 0 ? 1 + (threadsAt(e.veil, hot, p + strays, e.k.swollen, pixel) - 1) * sees : 1.f};
}

// ---- what a bit adds: 1/km that a place full of its kind stops; which part of that it hands on; its light, cd/m2
struct Adds {
  float stops, hands, light;
};
HD float heatOfLight(float light) { return 24800 / logf(1 + 1.3e11f / fmaxf(light, 1e-3f)); }  // K: of something that glows so brightly, cd/m2
DV float3 colourAt(const Looks& k, float light) {                                                // and the colour of that, of brightness 1
  const float3 c = shine(k, clampf(heatOfLight(light), GLOW0 * 1.01f, GLOW1));
  return c / fmaxf(lum(c), 1e-20f);
}
// Of gas that one can see through (looks.h: afterglow), of brightness 1. Steel: its lines, most of them violet, blue and green, and a third of it in all colours. All the
// rest, water and air and food and plastics: hydrogen, red and some blue, and sodium, yellow. They shine as they catch their electrons again, so that how hot they
// are hardly changes the colour. other: which part of the light is theirs
DV float3 colourOfLines(float other) {
  const float3 steel = f3(.58f, 1.08f, 1.44f), rest = f3(2.1f, .62f, .6f);
  return lerp3(steel / lum(steel), rest / lum(rest), other);
}
// Which part of the light of what was built there, km from the middle of the station, is not that of steel. Drawn by chance: here a deck of stores, there one of machines
DV float otherThanSteel(cudaTextureObject_t grain, float3 built) {
  constexpr float ARMOUR = 72, SHELL = 77, WIDE = 12;  // km from the middle: further out than that it is all steel; and how wide such a part of the station is
  return (1 - smooth(ARMOUR, SHELL, length(built))) * clampf(.55f + 1.8f * grainAt(grain, built / WIDE).x, 0, 1);
}
// At some 5,000 to 15,000 K iron has a hundred thousand lines and more in the violet and the blue. They swallow much of that light, as one sees in supernovae: so gas of steel is
// more orange than all the rest that is just as bright. of: which part of the light is not that of steel
HD float3 swallowed(float of, float T) {
  const float iron = (1 - of) * (1 - smooth(12000, 24000, T));
  const float3 left = f3(1, 1 - .12f * iron, 1 - .5f * iron);
  return left / lum(left);
}
constexpr float HANDS = .4f;                   // which part of the light that fine smoke stops it hands on
constexpr float SMOKES = 3000, BLAZES = 4500;  // K: smoke is never hotter than the one, and what is hotter than the other is white, and has no skin
struct Matter {  // what flows, or the wreck, around a bit: the same for all that it is split into
  Spot q;
  float white, all;            // 1e-3 kg/m3: that is white hot; and of all that flows
  float shines, stopsHot;      // cd/m2; 1/km
  float dull, stops, hands;    // K, inside, of what has gone dark; ...
  float heats, burns, most;    // K: at least that hot dark matter gets in the light there; and all matter: see ablaze; cd/m2: at most so bright (calm)
  float sees;                  // see seesInto: such gas shines in lines
  float sunny;                 // which part of the light on it is the sun's
};
// How brightly shines what lies around a place, cd/m2; q: what the light's own cells say there (gridAt), one or the mean of many
DV float glowOf(const Veil& veil, const float4& q) { return q.w > 0 ? (.2126f * q.x + .7152f * q.y + .0722f * q.z) / (q.w * veil.unit) : 0; }
// Light flies some .05 km / (kg/m3) through plasma before an electron turns it round: at the thin front of such a blast that is many km, and as far as that the heat evens out. The
// calculation lets no light fly, and has it jump there from one cell to the next. Returns K
DV float evenedOut(const Scenery& e, float3 p, float rho, float T) {
  constexpr float FLIES = .05f;
  const float far = fminf(log2f(FLIES / (rho * e.v.fine.cell)), LEVELS - 2.f);  // as a size of the cells of the light
  if (far <= 0 || depthIn(e.veil, p) <= 0) return T;
  const int l = int(far);
  const float4 q = gridAt(e.veil, p, l) * (1 - far + l) + gridAt(e.veil, p, l + 1) * (far - l);
  return q.w > 0 ? T + (heatOfLight(glowOf(e.veil, q)) - T) * fminf(far, 1) * youngIn(e.k) : T;
}
DV Matter matterAt(const Scenery& e, const Spot& q, float3 p, bool flows) {
  const Looks& k = e.k;
  Matter m = {q};
  const float lux = lum(givenAt(e.v, p).lux);
  m.heats = heated(k, lux), m.burns = ablaze(k, lux), m.most = lum(calm(e.veil, p, f3(1e20f))), m.sunny = lum(k.lux) / (lum(k.lux) + lux);
  if (flows) {
    m.white = 1000 * q.white, m.all = m.white + q.smoke + q.spray / k.spray;
    if (m.all <= 0) return m;
    const float share = m.white / m.all, o = 1 / fmaxf(1 - share, 1e-3f), rho = .001f * m.all, T = fmaxf(youngIn(k) > 0 && q.white > 0 ? evenedOut(e, p, rho, hotOf(q)) : hotOf(q), m.burns), light = lum(shine(k, T));
    const Clear clear = clearing(k, m.all * whiteStops(k, rho, T), rho, length(p), k.lone > 0 ? stopsAround(e.veil, p) : 1e9f);
    m.stopsHot = clear.hot + clear.lines;
    if (m.stopsHot > 0) m.shines = (light * stays(e.veil, k.white, p, light) * clear.hot + lum(shine(k, afterglow(rho))) * clear.lines) / m.stopsHot;
    const float smoke = smokeStops(k, q.haze, q.smoke, lux, widthAt(e.v.rough, p)) * o, spray = q.spray * o;
    m.dull = dullOf(q), m.stops = smoke + spray, m.hands = m.stops > 0 ? (HANDS * smoke + .15f * spray) / m.stops : 0;
    m.sees = seesInto(k, m.stopsHot + m.stops, length(p));
  } else if (q.lumps > 0) m.stops = wreckStops(k, q.lumps, q.tight / q.lumps), m.hands = .13f, m.dull = fmaxf(fminf(fmaxf(q.warm / q.lumps, m.heats), 2300), m.burns);
  return m;
}
HD float brighter(const Looks& k, float light) { return expf((k.white.varies + (k.white.plasma - k.white.varies) * k.lone) * light); }  // so many times as bright is white hot gas by Shows::light
// rank: 0 to 1: the lightest and hottest bits of a place are the first to be white, and the last to go dark; other: see otherThanSteel
DV Adds ofGas(const Looks& k, const Matter& m, const Shows& shows, float rank, float other) {
  constexpr float STRAYS = .29f, PATTERN = .7f;  // how far `light` is from 0 on average; how much it shows in smoke that only hands on the light around it
  if (m.all <= 0) return {0, 0, 0};
  const float light = shows.light, clouds = k.white.clouds * m.sees, bright = shows.net * expf(clouds * light - .5f * STRAYS * STRAYS * clouds * clouds);  // all of it no brighter than without
  const float lines = clampf(other + k.white.mixed * m.sees * (.5f - shows.net / (1 + shows.net)), 0, 1);
  if (rank < m.white / m.all) return {m.stopsHot, -lines, fminf(m.shines, m.most) * brighter(k, light) * bright};
  const float seems = fmaxf(m.dull * (1 + .5f * HOTTER * (light - 1)), m.heats * (1 + HOTTER * light * (1 - k.lone)));
  return {m.stops, m.hands + (-lines - m.hands) * k.lone, fminf(lum(shine(k, seems)), m.most * expf(PATTERN * light * (1 - k.lone))) * bright};
}
DV Adds ofWreck(const Looks& k, const Matter& m, uint32_t luck) {
  constexpr float GLOWS = .3f;  // the light of the gas comes from half the sky, and that makes less of a difference
  const float faces = dot(sph(u01(luck), u01(luck * 3u + 1)), k.sun);  // which way it faces: that decides how much of the sun it catches
  return {m.stops, m.hands * (1 + GLOWS * faces + (4 * fmaxf(faces, .05f) - 1 - GLOWS * faces) * m.sunny), .7f * lum(shine(k, m.dull))};
}
// Of matter that nobody can see far into, all places count the same, however dense it is there: or what lies deep inside would outshine what one really sees
constexpr float OPAQUE = 5;  // so thick a cell is at most, as optical depth
DV void addTo(const Wedge& w, int l, float3 at, const Adds& a, float room) {  // at: see onPicture; room: km3 that it fills
  // a bit that goes into large cells may lie there all alone: it is spread over three of them along every axis, round and soft, or one would see the cells
  const int n = l ? 3 : 2;
  const auto parts = [&](float x, int& first, float* part) {
    if (l) {
      const float c = floorf(x), f = x - c;
      first = int(c) - 1, part[0] = .5f * (1 - f) * (1 - f), part[2] = .5f * f * f, part[1] = 1 - part[0] - part[2];
    } else {
      const float c = floorf(x - .5f), f = x - .5f - c;
      first = int(c), part[0] = 1 - f, part[1] = f;
    }
  };
  const float s = 1 / float(1 << l), pixel = pixelIn(w, at.z) * float(1 << l);
  const int W = sideAt(w.w, l), H = sideAt(w.h, l), D = sideAt(w.d, l);
  int x0, y0, z0;
  float px[3], py[3], pz[3];
  parts(at.x * s, x0, px), parts(at.y * s, y0, py);
  for (int v = 0; v < n; v++)
    for (int u = 0; u < n; u++) {
      const int x = x0 + u, y = y0 + v;
      if (x < 0 || y < 0 || x >= W || y >= H) continue;
      const Reach& reach = reachAt(w, l, x, y);
      const float z = cellFrom(w, reach, at.z), deep = deepIn(w, reach, z) * float(1 << l), part = room / (pixel * pixel * deep) * px[u] * py[v];
      parts(z * s, z0, pz);
      for (int j = 0; j < n; j++) {
        const int k = z0 + j;
        if (k < 0 || k >= D) continue;
        const float share = part * pz[j], stops = share * fminf(a.stops, OPAQUE / deep);
        float* to = (float*)&w.cell[l][cellIn(w, l, x, y, k)];
        atomicAdd(to, stops), atomicAdd(to + 1, stops * a.hands), atomicAdd(to + 2, stops * a.light), atomicAdd(to + 3, share);
      }
    }
}
// Where p is as seen from the hull above or below it: is that closed, and how deep inside of it is p, km? The walls of the trench count, too, or what lies behind them would stray into it
struct Under {
  float deep;
  bool shut;
  float left;  // share of the hull that is still there
};
DV Under underAt(const Scenery& e, float3 p, float r) {
  const float3 way = p / fmaxf(r, 1e-3f);
  const float4 hull = hullAt(e.v, way);
  float3 n;
  return {bp::inside(p - way * hull.x, n), tornAt(e.skin, way).x > e.skin.closes, hull.y};
}
DV bool hidden(const Scenery& e, const Under& u) { return u.shut && u.deep > -e.v.fine.cell && u.deep < 4 * e.v.fine.cell; }  // nobody sees through a closed hull (cooked)
DV bool ofHull(const Scenery& e, const Under& u) { return u.deep < 2.5f * e.v.fine.cell && u.left > .1f; }                   // wreck that is drawn as pieces of the hull
// What of the bits is further out than the grid, for every cell of Views::far; and close to where it ends all of them, so that no cell is half empty
__global__ void kCountAway(Views v, Bits b) {
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i >= b.many || b.at[i] == GONE) return;
  const float3 p = toStation((shareOf(b.at[i]) - f3(.5f)) * (2 * v.fine.half));
  if (const float r = length(p); r < v.fine.half - 3 * lengthAt(v.far, v.fine.half) || r > v.far.half) return;
  const float3 q = cellOf(v.far, p) + luckOf(i);
  const int n = v.far.n, x = int(floorf(q.x)), y = int(floorf(q.y)), z = int(floorf(q.z));
  if (x < 0 || y < 0 || z < 0 || x >= n || y >= n || z >= n) return;
  countIn(b.away[(size_t(z) * n + y) * n + x], b, i, hash1(uint32_t(i) * 5u + 3));
}
// A lump of a few cells that flies all alone, far from the hull, has got its round shape from those cells, and it is there from one picture to the next: such crumbs are
// left out. Which share of what is so dense (stops: 1/km) can be seen at p, r km from the middle
DV float together(const Scenery& e, float3 p, float r, float stops) {
  constexpr float CLOSE = 5, AWAY = 25;  // km above the hull: smoke that comes out of a crack begins small
  const float cell = e.v.fine.cell, lone = smooth(1, 6, stops * cell) * smooth(CLOSE, AWAY, r - bp::RK);
  if (lone <= 0 || depthIn(e.veil, p) <= 0) return 1;
  return 1 - lone * (1 - smooth(.05f, .2f, gridAt(e.veil, p, 3).w * cell / DEEPEST));  // so much of the 8 x 8 x 8 cells around it is full
}
DV Crowd crowdAround(const Views& v, const Bits& b, float3 p, bool flows) {
  if (within(v, p)) return crowdAt(b, v.fine.n, v.fine.cell, (toGrid(p) + f3(v.fine.half)) / v.fine.cell, flows);
  const int n = v.far.n;
  return crowdIn(b, b.away, n, roomAt(v.far, p), cellOf(v.far, p), flows, [&](int x, int y, int z) { return (size_t(z) * n + y) * n + x; });
}
// The calculation's cells lie in rows, and that shows where something is thinner than one of them, like the hull and what presses against it. So the place to look
// at is shifted to and fro by a little less than a cell. What flies off takes its shift along
DV float3 swayed(const Scenery& e, float3 p, float r) {
  constexpr float WIDE = 2.1f;  // km in the station
  const float4 q = grainAt(e.veil.grain, p * (bp::RK / (WIDE * fmaxf(r, 1.f))));
  return p + f3(q.x, q.y, q.z) * (.8f * e.v.fine.cell);
}
// Where light hot gas pushes against heavy smoke the two run into each other in fingers, and these curl up. The calculation takes about eight cells to follow one, and smaller ones
// are drawn by chance; they grow as the cloud does. Returns where to look up what there is at p, which was looked up at `at` without them
DV float3 curled(const Scenery& e, float3 p, float r, float3 at) {
  constexpr int KINDS = 3;
  constexpr float LARGEST = 2.6f, CLOSE = 3, AWAY = 25;  // km, as the gas comes out; km above the hull: from there on; ...
  const float much = e.k.white.curls * (1 - e.k.lone) * smooth(0, .5f, e.k.swollen - 1) * smooth(CLOSE, AWAY, r - bp::RK);
  if (much <= 0) return at;
  float wide = LARGEST * e.k.swollen;
  float3 x = p;
#pragma unroll
  for (int n = 0; n < KINDS; n++, wide *= .5f) x += whirlAt(e.veil.whirl, x / wide + f3(5.3f * n)) * (much * wide);
  return at + x - p;
}
constexpr float ENOUGH = 16;           // bits that have to share a cell of the size they go into
constexpr float FEWEST = 1, FULL = 6;  // where there are no more than so many in one of the calculation's cells that is drawn as it is (kFill); and from there on by them alone
HD float evens(const Looks& k, float white) { return 1 + (k.white.even + 2 * k.lone - 1) * white; }  // but so many times as many in white hot gas, and more where one sees through it
constexpr int SPLIT = 2;               // along every axis: the smaller bits that one is split into, each where it was built in it
__global__ void kStrew(Scenery e, Bits b, Wedge w) {
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i >= b.many || b.at[i] == GONE) return;
  const Views& v = e.v;
  const bool flows = b.at[i] & FLOWING;
  const uint32_t luck = hash1(uint32_t(i) ^ 0x7f4a7c15u);
  const float3 p = toStation((shareOf(b.at[i]) - f3(.5f)) * (2 * v.fine.half));
  const float when = u01(luck);  // while the shutter is open: a bit is seen at one moment, and all of them together over the whole time
  const CamPose c = poseIn(w, when);
  const float r = length(p), roams = 1 + .5f * faster(flows) * fmaxf(r - 40, 0);  // km: so far from here the smaller ones may lie
  const float3 seen = onPicture(w, c, p);
  const float pixel = pixelIn(w, fmaxf(seen.z, 1)), aside = 4 + roams / pixel;
  if (seen.z < 1 || seen.x < -aside || seen.y < -aside || seen.x > w.w + aside || seen.y > w.h + aside) return;
  if (seen.z > reachOf(w, seen.x, seen.y).ends + 2 * roams) return;  // behind something that nobody sees through
  const Under under = underAt(e, p, r);
  if (hidden(e, under) || (!flows && ofHull(e, under))) return;
  const float3 looks = swayed(e, p, r);
  const Crowd crowd = crowdAround(v, b, looks, flows);
  if (crowd.tight <= 0 || crowd.many <= FEWEST) return;
  const Matter m = matterAt(e, spotSeen(v, flows ? curled(e, p, r, looks) : looks, e.k.t), p, flows);
  if (m.stops + m.stopsHot <= 0) return;
  const float white = flows ? m.white / m.all : 0, drawn = smooth(FEWEST, FULL * evens(e.k, white), crowd.many) * together(e, p, r, fmaxf(m.stops, m.stopsHot));
  const float3 built = builtAt(b, i);
  const float was = roomOf(b, i, b.at[i]), room = fminf(was / crowd.tight, within(v, p) ? v.fine.cell * v.fine.cell * v.fine.cell : roomAt(v.far, p)), wide = cbrtf(room);  // km3; km that it is wide
  const bool isSown = sown(b, i);
  const float wider = isSown ? sownWide(r) : cbrtf(1 / crowd.tight), flown = isSown ? 60 : fmaxf(r - length(built), 0);  // so much wider than when it was built (Stray)
  const float apart = clampf(under.deep / v.fine.cell, -1, 1) * .3f * v.fine.cell;  // away from the hull, in front of it or behind it, or the two would melt into each other
  const float3 moved = toStation(unpacked(b.moves[i], b.fast)) * ((when - .5f) * w.lasts);
  const float other = flows && fmaxf(white, e.k.lone) > 0 ? otherThanSteel(e.veil.grain, built) : 0;
  constexpr int MANY = SPLIT * SPLIT * SPLIT;
  for (int n = 0; n < MANY; n++) {
    const uint32_t h = hash1(luck + n * 0x9e3779b9u);
    const float3 off = (f3(n % SPLIT + u01(h), n / SPLIT % SPLIT + u01(h + 1), n / (SPLIT * SPLIT) + u01(h + 2)) / float(SPLIT) - f3(.5f)) * wide;
    const Stray stray = strayAt(e.veil, e.k.white, e.k.stirs, built + off / wider, wider, p, flown, faster(flows), white, pixel);
    const float3 x = p + off + stray.by + moved;
    float3 at = onPicture(w, c, x);
    at.z += apart;
    if (at.z < 1) continue;
    const Shows shows = lightAt(e, p + off, stray.by, white, m.sees, pixel, stray.light);
    Adds a = flows ? ofGas(e.k, m, shows, clampf(.5f - .5f * shows.light + .06f * (u01(h + 3) - .5f), 0, .9999f), other) : ofWreck(e.k, m, h);
    if (!flows && m.burns > 0) a.light *= unevenly(e.k, e.veil.grain, built + off / wider, DECKED, e.k.stirs.fine * pixel);
    const Reach& reach = reachOf(w, at.x, at.y);
    const float cell = pixel * pixel * deepIn(w, reach, cellFrom(w, reach, at.z));  // km3
    const float level = flows ? log2f(ENOUGH * evens(e.k, white) / 3.4f * room / (MANY * cell)) / 3 : 0;
    addTo(w, min(int(fmaxf(level, 0) + u01(h + 4)), SIZES - 1), at, a, room / MANY * drawn);
  }
}
// Where there are too few bits: as the calculation's cells have it, at the number k of a column (in the smallest cells)
DV float4 filledAt(const Scenery& e, const Bits& b, const Wedge& w, int l, const Place& at, const Reach& reach, float k) {
  const Views& v = e.v;
  const float s = float(1 << l), ahead = aheadOf(w, reach, k);
  float4 to = make_float4(0, 0, 0, 0);
  if (ahead > reach.ends) return to;
  const float3 p = placeIn(w, poseIn(w, .5f), (at.x + .5f) * s, (at.y + .5f) * s, ahead);
  const float r = length(p);
  if (r > .97f * v.far.half) return to;
  const Under under = underAt(e, p, r);
  if (hidden(e, under)) return to;
  const float3 looks = swayed(e, p, r);
  Spot q = spotSeen(v, curled(e, p, r, looks), e.k.t);
  if (q.white + q.spray + q.haze + q.lumps <= 0) return to;
  const auto lacks = [&](bool flows, float white) { return 1 - smooth(FEWEST, FULL * evens(e.k, white), crowdAround(v, b, looks, flows).many); };
  // dense smoke ends where that evened out grid says so: looked up between its cells it would end in steps, for its edge is where it is still nearly as thick as nothing
  const float full = depthIn(e.veil, p) > 0 ? fminf(gridAt(e.veil, p, 0).w * v.fine.cell / DEEPEST * 1.2f, 1) : fminf(awayAt(e.veil, p).w * widthAt(v.far, p) / DEEPEST * 1.2f, 1);
  const auto adds = [&](const Adds& a, float part) {
    part *= (1 + smooth(1, 6, a.stops * v.fine.cell) * (full - 1)) * together(e, p, r, a.stops);
    const float stops = part * fminf(a.stops, OPAQUE / (deepIn(w, reach, k) * s));
    to = to + make_float4(stops, stops * a.hands, stops * a.light, part);
  };
  if (q.white + q.spray + q.haze > 0) {
    const Matter m = matterAt(e, q, p, true);
    const float white = m.all > 0 ? m.white / m.all : 0;
    if (const float part = lacks(true, white); part > 0) {
      // young plasma shows what was built where, and that only its bits know: where they are too few it would be flat and grey. So there a pattern of the same kind, which grows as the cloud does
      const float pixel = pixelIn(w, ahead) * s, young = youngIn(e.k), swollen = e.k.swollen,
                  other = young > 0 ? young * strayAt(e.veil, e.k.white, e.k.stirs, p / swollen, swollen, p, fmaxf(r - bp::RK, 0), faster(true), 1, pixel).light : 0;
      const Shows shows = lightAt(e, p, f3(0), 1, m.sees, pixel, other);
      if (white > 0) adds(ofGas(e.k, m, shows, 0, .5f), part * white);
      if (white < 1) adds(ofGas(e.k, m, shows, 1, .5f), part * (1 - white));
    }
  }
  if (q.lumps > 0 && !ofHull(e, under))
    if (const float part = lacks(false, 0); part > 0) {
      const Matter m = matterAt(e, q, p, false);
      const float uneven = m.burns > 0 ? unevenly(e.k, e.veil.grain, p / e.k.swollen, DECKED, e.k.stirs.fine * pixelIn(w, ahead) * s) : 1;
      adds({m.stops, m.hands, .7f * lum(shine(e.k, m.dull)) * uneven}, part);
    }
  return to;
}
// Far in front and far behind the cells are kilometres deep, and between two layers of gas one would hit now the one and now the other: in stripes like those of a fingerprint. So such a
// cell is looked into at several places, one behind the other
__global__ void kFill(Scenery e, Bits b, Wedge w, int l) {
  constexpr int MOST = 8;
  constexpr float APART = .7f;  // of the calculation's cells
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const Place at = myCell(w, l, i);
  if (at.y >= sideAt(w.h, l)) return;
  const float s = float(1 << l);
  const Reach& reach = reachAt(w, l, at.x, at.y);
  const int many = min(max(int(ceilf(deepIn(w, reach, (at.k + .5f) * s) * s / (APART * e.v.fine.cell))), 1), MOST);
  float4 sum = make_float4(0, 0, 0, 0);
  for (int n = 0; n < many; n++) sum = sum + filledAt(e, b, w, l, at, reach, (at.k + (n + .5f) / many) * s);
  w.cell[l][i] = w.cell[l][i] + sum * (1.f / many);
}
__global__ void kSpread(Wedge w, int l) {  // what is in the next larger cells, smoothly, on to these
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const Place at = myCell(w, l, i);
  if (at.y >= sideAt(w.h, l)) return;
  const float s = float(1 << l), ahead = aheadOf(w, reachAt(w, l, at.x, at.y), (at.k + .5f) * s);
  w.cell[l][i] = w.cell[l][i] + meanOf(w.cell[l + 1], nearbyAt(w, l + 1, (at.x + .5f) * s, (at.y + .5f) * s, ahead));
}
// The outside of dense smoke lies where the bits get so few that they no longer fill the space: they stop light there all at once, and what a few of them do that have
// strayed further out does not count. For gas that one sees far into nothing changes, nor for what is white hot: that gets thinner and thinner to the outside
__global__ void kSharpen(Wedge w) {
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const Place at = myCell(w, 0, i);
  if (at.y >= w.h) return;
  float4& q = w.cell[0][i];
  if (q.w <= 0) return;
  const float full = q.x / q.w, white = smooth(SMOKES, BLAZES, heatOfLight(q.z / fmaxf(q.x, 1e-20f))), dense = (1 - white) * smooth(.5f, 4, full * 3 * deepIn(w, reachAt(w, 0, at.x, at.y), at.k + .5f)), by = 1 + dense * (smooth(.12f, .62f, q.w) / fminf(q.w, 1) - 1);
  q.x *= by, q.y *= by, q.z *= by;
}
__global__ void kGroup(Wedge w, int l) {  // the mean of these, for the next larger ones
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const Place at = myCell(w, l + 1, i);
  if (at.y >= sideAt(w.h, l + 1)) return;
  float4 sum = make_float4(0, 0, 0, 0);
  for (int n = 0; n < 8; n++)
    sum = sum + w.cell[l][cellIn(w, l, min(2 * at.x + (n & 1), sideAt(w.w, l) - 1), min(2 * at.y + (n >> 1 & 1), sideAt(w.h, l) - 1), min(2 * at.k + (n >> 2), sideAt(w.d, l) - 1))];
  w.cell[l + 1][i] = sum * .125f;
}

// ---- its light
// Which way the outside of the cloud faces at a cell, out of it; from cells twice as wide, so that it does not depend on single bits
DV float3 facesOut(const Wedge& w, const CamPose& c, int x, int y, int k) {
  constexpr int L = 1;
  const Reach& reach = reachAt(w, 0, x, y);
  const float ahead = aheadOf(w, reach, k + .5f), deep = deepIn(w, reach, k + .5f), pixel = pixelIn(w, ahead);
  const auto thick = [&](int i, int j, int m) {
    const int a = min(max((x >> L) + i, 0), sideAt(w.w, L) - 1), b = min(max((y >> L) + j, 0), sideAt(w.h, L) - 1);
    const float z = numberOf(w, L, a, b, ahead + m * deep * float(1 << L));
    const float4* q = w.cell[L] + cellIn(w, L, a, b, int(z));
    const float here = sqrtf(sqrtf(q[0].x));
    return here + (sqrtf(sqrtf(q[1].x)) - here) * (z - int(z));
  };
  float3 g = f3(0);
  for (int n = -1; n <= 1; n++)
    for (int m = -1; m <= 1; m++) {
      const float s = (n ? 1.f : 2.f) * (m ? 1.f : 2.f);
      g += f3(thick(1, n, m) - thick(-1, n, m), thick(n, 1, m) - thick(n, -1, m), thick(n, m, 1) - thick(n, m, -1)) * s;
    }
  const float3 up = c.r * (g.x / pixel) - c.u * (g.y / pixel) + c.f * (g.z / deep);  // to where there is more
  return up * (-1 / fmaxf(length(up), 1e-12f));
}
// And which way white hot gas swells there, as the calculation's own cells have it: it only gets thinner and thinner to the outside, so nobody sees a surface with every small bump
DV float3 swells(const Scenery& e, float3 p, float r) {
  constexpr int L = 2;
  const float s = float(1 << L) * e.v.fine.cell;
  const auto at = [&](float x, float y, float z) {
    const float3 q = p + f3(x, y, z) * s;
    return (depthIn(e.veil, q) > 0 ? gridAt(e.veil, q, L) : awayAt(e.veil, q)).w;
  };
  const float3 in = f3(at(1, 0, 0) - at(-1, 0, 0), at(0, 1, 0) - at(0, -1, 0), at(0, 0, 1) - at(0, 0, -1));
  return normalize(p * (.3f / fmaxf(r, 1e-3f)) - in * (1 / fmaxf(length(in), 1e-9f)));
}
// Where one looks at hot gas at a slant one sees less deep, so that it looks cooler: darker and redder, as the sun does at its rim. There square + 2/3 counts; gas that
// flies apart gets thinner far more slowly to the outside, and its rim is darker still (square: 1 where one looks straight down)
HD float cooler(const White& hot, float square) { return powf((square + hot.rim) / (1 + hot.rim), .25f); }
// How much darker red, green and blue light of something get that is only `part` as hot: by a lot where it just glows, and hardly more than that part where it is plasma
HD float3 dimmed(float T, float part) {
  const auto by = [&](float colour) { return expm1f(fminf(colour / T, 80)) / expm1f(fminf(colour / (T * part), 80)); };
  return f3(by(22800), by(26550), by(33000));
}
// What a place stops, 1/km, by the cells of one size; beside the picture the same as at its rim
DV float thickAt(const Wedge& w, const CamPose& c, int l, float3 p) {
  const float3 q = onPicture(w, c, p);
  if (q.z < 1) return 0;
  const int x = min(max(int(floorf(q.x)) >> l, 0), sideAt(w.w, l) - 1), y = min(max(int(floorf(q.y)) >> l, 0), sideAt(w.h, l) - 1);
  const float k = cellFrom(w, reachAt(w, l, x, y), q.z);
  return k < 0 || k >= w.d ? 0 : w.cell[l][cellIn(w, l, x, y, int(k) >> l)].x;
}
// How much of the light from the side `to` gets to p past what lies within `far` km: that is finer here than in the calculation's cells
DV float pastNear(const Wedge& w, const CamPose& c, float3 p, float3 to, float far) {
  constexpr int L = 1, STEPS = 7;
  float dim = 0;
  for (int n = 0; n < STEPS && dim < 9; n++) {
    const float a = far * n * n / (STEPS * STEPS), b = far * (n + 1) * (n + 1) / (STEPS * STEPS);
    dim += (b - a) * thickAt(w, c, L, p + to * (.5f * (a + b)));
  }
  return expf(-.8f * dim);
}
// Gas and smoke cool where they can shine out into space: on their outside, but not in the folds; one can see into them how hot it still is inside. So: how much of all
// that is around a cell is hidden by what lies near. On a flat outside that is half of it, on a hump less, in a fold more
constexpr int NOOKS = 2;                                   // of cells so wide (cell[NOOKS])
constexpr float CREASE = 2.6f;  // km: so large a fold of smoke is, near the hull; and it widens with everything else as it flies out
__global__ void kFolds(Wedge w, float each, float* folds) {  // each: a fold is so large, times how far from the middle of the station it lies; 0: smoke's
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const Place at = myCell(w, NOOKS, i);
  if (at.y >= sideAt(w.h, NOOKS)) return;
  constexpr int WAYS = 20, STEPS = 5;
  constexpr float s = float(1 << NOOKS);
  const CamPose c = poseIn(w, .5f);
  const float3 p = placeIn(w, c, (at.x + .5f) * s, (at.y + .5f) * s, aheadOf(w, reachAt(w, NOOKS, at.x, at.y), (at.k + .5f) * s));
  const float r = length(p), around = each > 0 ? each * fmaxf(r, 70) : CREASE * fmaxf(r / 110, 1);
  float open = 0;
  for (int n = 0; n < WAYS; n++) {
    const float up = 1 - (2 * n + 1.f) / WAYS, flat = sqrtf(1 - up * up), turn = 2.3999632f * n;  // evenly in all directions
    const float3 to = f3(flat * cosf(turn), flat * sinf(turn), up);
    float dim = 0;
    for (int m = 0; m < STEPS && dim < 9; m++) {
      const float begins = around * m * m / (STEPS * STEPS), ends = around * (m + 1) * (m + 1) / (STEPS * STEPS);
      dim += (ends - begins) * thickAt(w, c, NOOKS, p + to * (.5f * (begins + ends)));
    }
    open += expf(-dim);
  }
  folds[i] = clampf(1.6f - 2.4f * open / WAYS, 0, 1);  // flat: .4; a corner between two of them: .8
}
// Light wanders through plasma from one electron to the next, and carries heat along: by now nothing smaller than this is hotter than what lies around it (White::wanders). So the mean
// of the light around every cell, along one axis after the other; last: wanders[0]. Of these numbers: 1/km that it stops; and that times its light
__global__ void kWanders(Wedge w, int axis, float far) {  // far: km
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const Place at = myCell(w, NOOKS, i);
  if (at.y >= sideAt(w.h, NOOKS)) return;
  constexpr int MOST = 12;  // cells to either side
  constexpr float s = float(1 << NOOKS);
  const Reach& reach = reachAt(w, NOOKS, at.x, at.y);
  const float k = (at.k + .5f) * s, ahead = aheadOf(w, reach, k), bell = far / (s * (axis == 2 ? deepIn(w, reach, k) : pixelIn(w, ahead)));
  const int most[3] = {sideAt(w.w, NOOKS) - 1, sideAt(w.h, NOOKS) - 1, sideAt(w.d, NOOKS) - 1}, reaches = min(int(ceilf(2.5f * bell)), MOST);
  float2 sum = make_float2(0, 0);
  float all = 0;
  for (int n = -reaches; n <= reaches; n++) {
    int cell[3] = {at.x, at.y, at.k};
    cell[axis] = min(max(cell[axis] + n, 0), most[axis]);
    if (axis < 2) cell[2] = int(numberOf(w, NOOKS, cell[0], cell[1], ahead) + .5f);
    const size_t from = cellIn(w, NOOKS, cell[0], cell[1], cell[2]);
    const float part = expf(-.5f * n * n / fmaxf(bell * bell, .01f));
    sum = sum + (axis ? w.wanders[(axis + 1) & 1][from] : make_float2(w.cell[NOOKS][from].x, w.cell[NOOKS][from].z)) * part, all += part;
  }
  w.wanders[axis & 1][i] = sum / all;
}
__global__ void kShine(Scenery e, Wedge w) {  // one thread for every pixel, from front to back
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const int x = int(i % w.w), y = int(i / w.w);
  if (y >= w.h) return;
  const Views& v = e.v;
  const Looks& k = e.k;
  const CamPose c = poseIn(w, .5f);
  const float3 ray = wayTo(w, c, x + .5f, y + .5f), d = normalize(ray);
  const float slant = length(ray), misty = e.air.fast > 0 ? e.skin.highest : 0;
  const Reach& reach = w.reach[i];
  float4* cell = w.cell[0] + cellIn(w, 0, x, y, 0);
  float clear = 1;
  Fog was = {0, 0, 0, 0, 1e9f, 0};
  bool foggy = false;
  // Where bits have strayed apart they may be so few that one would see between them, though there is so much white hot gas that nobody sees through it. So behind where
  // the calculation says so, as far as bits stray, there is a wall of it
  float dim = 0, wall = 1e9f, glows = 0;  // km from the eye; cd/m2
  for (int n = 0; n < w.d && clear > .002f; n++) {
    const float near = aheadOf(w, reach, float(n)) * slant, far = aheadOf(w, reach, n + 1.f) * slant, step = far - near;
    const float3 p = c.p + d * (.5f * (near + far));
    const float r = length(p);
    float4 q = cell[n];
    if (dim < HIDES) {
      const float4 around = depthIn(e.veil, p) > 0 ? gridAt(e.veil, p, 1) : awayAt(e.veil, p);
      if ((dim += around.w * step) >= HIDES) {
        const Matter m = matterAt(e, spotSeen(v, p, k.t), p, true);
        wall = near + faster(true) * fmaxf(r - 60, 0), glows = m.white > .5f * m.all ? ofGas(k, m, lightAt(e, p, f3(0), 1, m.sees, pixelIn(w, near / slant), 0), 0, .5f).light : 0;
        // the front of a young plasma is all clumps and gaps: the one cell where the way ends may be an empty one, and the wall may only begin where the wedge ends
        if (const float young = youngIn(k); young > 0) glows += (glowOf(e.veil, around) - glows) * young, wall = fminf(wall, aheadOf(w, reach, w.d - 3.f) * slant);
      }
    }
    const bool bare = near > wall && glows > 0;
    if (bare) q = make_float4(HIDES / step, 0, HIDES / step * glows, 1);
    float3 light = f3(0);
    float stops = q.x;
    if (stops * step > 1e-5f) {
      const float hands = q.y / stops, thick = 1 - expf(-2 * stops * step), young = youngIn(k);
      const Nearby nearby = nearbyAt(w, NOOKS, x + .5f, y + .5f, aheadOf(w, reach, n + .5f));
      float shines = q.z / stops;
      if (young > 0 && k.white.wanders > 0)
        if (const float2 mean = meanOf(w.wanders[0], nearby); mean.x > 0) shines += (mean.y / mean.x - shines) * young;
      // The light above is known in cells four times as wide as these. And no bit has brought the larger ones along to that wall: without them it is a smooth skin, like a soap bubble
      if (young > 0 && k.white.ever > 0)
        shines *= expf(k.white.ever * young * k.white.plasma * boilsAt(e.veil, k.white, p, k.swollen, fmaxf(k.white.finest, k.stirs.fine * pixelIn(w, near / slant)), 0, 1, bare ? 0 : KINDS_LONE, KINDS_ALL));
      const float3 out = facesOut(w, c, x, y, n);
      if (shines > 1) {
        const float lines = (k.lone - youngIn(k)) * (1 - smooth(.1f, 1, stops * .1f * r));
        float T = heatOfLight(shines), now = shines;
        if (const float dark = (1 - smooth(SMOKES, BLAZES, T)) * (1 - lines); dark > 0) {
          const float in = fmaxf(1.6f * meanOf(w.creases, nearby) - .6f, 0);
          T = fmaxf(T * (1 - dark * (1 - SKIN) * (1 - in * in)), fminf(T, heated(k, lum(givenAt(v, p).lux)))), now = lum(shine(k, T));
        }
        const float white = smooth(SMOKES, BLAZES, T) * (1 - lines);
        float3 faces = out;
        if (white > 0) {
          faces = normalize(lerp3(out, lerp3(swells(e, p, r), p / fmaxf(r, 1e-3f), k.white.round), white));
          const float in = meanOf(w.folds, nearby), all = in + (meanOf(w.nooks, nearby) - in) * k.white.nooks;
          const float finer = k.lone < 1 ? white * k.white.varies * boilsAt(e.veil, k.white, p, k.swollen, fmaxf(k.white.finest, k.stirs.fine * pixelIn(w, near / slant)), k.white.veins, k.white.deeper, CARRIED, KINDS_ALL) : 0;
          now *= powf(k.white.outside, white * (1 - all)) * powf(k.white.inside, white * all) * expf(finer), T = heatOfLight(now);
        }
        const float3 rim = dimmed(T, 1 - fmaxf(thick, white) * (1 - cooler(k.white, clampf(-dot(faces, d), 0, 1))));
        const float other = fmaxf(-hands, 0);
        light = lerp3(colourAt(k, now) * rim * lerp3(f3(1), swallowed(other, T), white), colourOfLines(other), lines) * now;
      }
      if (hands > .002f) {
        const float beside = 3 * v.fine.cell;  // km
        const float3 from = p + out * (.7f * step), further = p + out * (1.2f * v.fine.cell);
        const Given g = givenAt(v, p);
        const auto faced = [&](float3 to) { return 1 - thick + thick * (.15f + 1.85f * fmaxf(dot(out, to), 0.f)); };
        const float3 sun = k.lux * (.004f + pastNear(w, c, from, k.sun, beside) * sunThrough(e.veil, further + k.sun * beside, k.sun, v.fine.cell, .35f) * pastBall(v, p, k.sun, 1e6f, k.t) * faced(k.sun));
        const float one = length(g.from);
        const float3 glow = gathered(v, e.veil, further) * (1 - one + one * faced(g.from / fmaxf(one, 1e-3f)));
        light += (sun + glow) * (hands * .4f / M_PIf);
        if (float back = furnace(lum(glow)); back > 1) {  // and that boils like all the rest
          const float wide = pixelIn(w, near / slant);
          back *= brighter(k, lightAt(e, p, f3(0), 1, 0, wide, 0).light) * unevenly(k, e.veil.grain, p / k.swollen, DECKED, k.stirs.fine * wide);
          light += colourAt(k, back) * (back * fminf(hands / HANDS, 1));
        }
      }
      light = light * stops;
    }
    const bool before = foggy;
    foggy = misty > 0 && r > 60 && r < bp::RK + 15 + misty;
    if (foggy) {
      constexpr int PARTS = 2;
      if (!before) was = fogAt(e, c.p + d * near);
      for (int m = 0; m < PARTS; m++) {
        const float3 to = c.p + d * (near + step * (m + 1) / PARTS);
        const Fog now = fogAt(e, to);
        if (fmaxf(was.stops, now.stops) > 1e-5f) {  // how much there is on the way through a layer that may be thinner than the step
          const float part = step / PARTS, rise = fabsf(now.out - was.out), even = rise > .1f * part ? fabsf(now.above - was.above) / rise : .5f * (was.stops + now.stops);
          float stays;
          const float3 glow = fogLight(e, to - d * (.5f * part), now.stops > was.stops ? now : was, stays);
          const float mist = even * .5f * (was.uneven + now.uneven) * stays / PARTS;
          light += glow * mist, stops += mist;
        }
        was = now;
      }
    }
    light = stops > 1e-9f ? light / stops : f3(0);
    if (!(stops + lum(light) < 1e30f)) atomicInc(w.odd, ~0u), stops = 0, light = f3(0);  // one of these would blacken every pixel around it, and the light's own glow the whole picture
    clear *= expf(-stops * step);
    cell[n] = make_float4(stops, light.x, light.y, light.z);
  }
}
__global__ void kThrough(Wedge w) {  // the same way once more: now all is known that a cell needs of its neighbours
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const int x = int(i % w.w), y = int(i / w.w);
  if (y >= w.h) return;
  const CamPose c = poseIn(w, .5f);
  const float slant = length(wayTo(w, c, x + .5f, y + .5f));
  float4* cell = w.cell[0] + cellIn(w, 0, x, y, 0);
  float3 L = f3(0);
  float clear = 1;
  for (int n = 0; n < w.d; n++) {
    const float4 q = cell[n];
    if (clear > .002f) {
      const float left = expf(-q.x * deepIn(w, w.reach[i], n + .5f) * slant);
      L += f3(q.y, q.z, q.w) * (clear * (1 - left)), clear *= left;
    } else clear = 0;
    cell[n] = make_float4(L.x, L.y, L.z, clear);
  }
}
// The light of all that lies nearer than `ahead` km (along the camera's axis), and how clear the way is, at a place in the picture, in pixels.
// whole: without the cell there, and only what comes before it counts
DV float4 throughTo(const Wedge& w, float px, float py, float ahead, bool whole = false) {
  const float x = clampf(px - .5f, 0, w.w - 1.001f), y = clampf(py - .5f, 0, w.h - 1.001f);
  const int a = int(x), b = int(y);
  float4 sum = make_float4(0, 0, 0, 0);
  for (int n = 0; n < 4; n++) {
    const int i = a + (n & 1), j = b + (n >> 1);
    const float z = clampf(cellFrom(w, reachAt(w, 0, i, j), ahead) - whole, 0, float(w.d));
    const int k = min(int(z), w.d - 1);
    const float4* q = w.cell[0] + cellIn(w, 0, i, j, 0);
    const float4 before = k > 0 ? q[k - 1] : make_float4(0, 0, 0, 1);
    sum = sum + (before * (1 - z + k) + q[k] * (z - k)) * ((n & 1 ? x - a : 1 - x + a) * (n >> 1 ? y - b : 1 - y + b));
  }
  return sum;
}
// How far out there is anything to be seen: how many bits there are in every shell; and is there a cell of the grid that stops light
constexpr int FAR_SHELLS = 4096;
HD float shellIn(const Views& v) { return fmaxf(2 * v.fine.half / FAR_SHELLS, 1); }  // km that they are thick
__global__ void kShellsOf(Views v, Veil veil, unsigned* shell) {
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const int n = v.fine.n / 2, x = int(i % n), y = int(i / n % n), z = int(i / n / n);
  if (z >= n) return;
  const float3 p = toStation((f3(x + .5f, y + .5f, z + .5f) * (2.f / v.fine.n) - f3(.5f)) * (2 * v.fine.half));
  if (gridAt(veil, p, 1).w * 2 * v.fine.cell > FAINT) atomicInc(shell + min(int(length(p) / shellIn(v)), FAR_SHELLS - 1), 0xffffffffu);
}
__global__ void kShells(Views v, Bits b, unsigned* shell) {
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i >= b.many || i % 61 || b.at[i] == GONE) return;
  atomicInc(shell + min(int(length((shareOf(b.at[i]) - f3(.5f)) * (2 * v.fine.half)) / shellIn(v)), FAR_SHELLS - 1), 0xffffffffu);
}
