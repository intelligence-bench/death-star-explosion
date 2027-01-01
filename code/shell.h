// shell.h - the hull in pieces: along which seams it tears, when, and how far it is open. Where, when and how far comes from the calculation; the pattern of seams
// and pieces is drawn by hand (their sizes come from pieces.h), and so is what a hole does to the hull beside it.
#pragma once
#include "hullatlas.h"
#include "scenery.h"

// ---- chance
// Four random numbers, -1 to 1, that change smoothly from place to place, about as fast as p from one whole number to the next
constexpr int GRAIN = 128, GRAIN_EACH = 4;  // cells of the texture, after which it repeats itself; and of them for every step of 1
DV float4 grainAt(cudaTextureObject_t grain, float3 p) {
  constexpr float o = float(GRAIN_EACH) / GRAIN;
  return tex3D<float4>(grain, p.x * o, p.y * o, p.z * o);
}
// Eddies, about as large as such a step: which way something is carried there, and how fast (1 on average). Nowhere does more of it come together than leaves
DV float3 whirlAt(cudaTextureObject_t whirl, float3 p) {
  const float4 q = grainAt(whirl, p);
  return f3(q.x, q.y, q.z);
}
DV float3 carried(cudaTextureObject_t whirl, float3 p, float far) {  // how far from p something is that they have carried for `far` such steps
  constexpr int STEPS = 3;
  float3 x = p;
  for (int n = 0; n < STEPS; n++) x += whirlAt(whirl, x + whirlAt(whirl, x) * (.5f * far / STEPS)) * (far / STEPS);
  return x - p;
}
// What boils in the light of plasma (looks.h: ablaze) was built of decks, halls and armour. Where there is little of it the vapour in front gets hotter, and what stands out catches more
// of the light. So many times as bright as on average it is there. built: km from the middle of the station; flat: so many times as wide as high all of that was; km: the finest to be seen
constexpr float DECKED = 2.5f;  // ... inside the hull
DV float unevenly(const Looks& k, cudaTextureObject_t grain, float3 built, float flat, float km) {
  constexpr float LARGEST = 9, NEXT = .42f;  // km; and so much smaller each next kind is
  const float much = k.white.plasma * k.white.lit * youngIn(k);
  if (much <= 0) return 1;
  built.z *= flat;
  float sum = 0, counts = .62f;
  for (float wide = LARGEST; wide > .5f * km; wide *= NEXT, counts *= .8f) sum += counts * smooth(.5f * km, km, wide) * grainAt(grain, built / wide).w;
  return expf(much * sum);
}

// ---- pieces: the hull is plated in rings that run around it, on frames from pole to pole, and it comes apart along both, though never dead straight. The dish has rings and ribs of
// its own. First great sheets of many plates tear away from each other, so that a crack runs on and on, from plate to plate; then each of them falls into its plates, and most of these
// are cut up into smaller and smaller pieces
struct Bowl {  // the dish: part of a ball
  float3 axis, east, north, middle;  // straight out through its middle; to its sides; the middle of that ball
  float round, lip;                  // km: how large the ball is; cosine of the angle, seen from the middle of the station, from its middle to its lip
};
DV Bowl bowl() {
  const float angle = bp::DANG * M_PIf / 180;
  const float wide = bp::RK * sinf(angle), round = (wide * wide + bp::DDEP * bp::DDEP) / (2 * bp::DDEP);
  const float3 axis = bp::dirLL(bp::DLAT, bp::DLON), east = normalize(cross(f3(0, 0, 1), axis));
  return {axis, east, cross(axis, east), axis * (bp::RK * cosf(angle) - bp::DDEP + round), round, cosf(angle)};
}
constexpr float RING = 6;                // km: how wide a ring of plates is, about
constexpr int OF_DISH = 1000, IN_DISH = 4;  // the rings of the dish have the numbers from there on, from its middle outwards
struct Ring {
  int id;
  float from, wide;  // km: where it begins, north of the equator or along the bowl from its middle; ...
  float around;      // km, all the way round in its middle
  int many;          // plates in it
  float first;       // where the first of them begins, in plates
};
DV float ringBegins(int ring) { return RING * (ring + (ring ? .5f * (u01(hash3(ring, 7, 451)) - .5f) : 0)); }  // km north of the equator
DV Ring ringAt(int ring) {
  if (ring >= OF_DISH) {
    constexpr float rib[IN_DISH + 1] = {0, 4.27f, 10.45f, 18.3f, 25.83f};  // km along the bowl
    constexpr int plates[IN_DISH] = {8, 16, 16, 32};
    const int k = ring - OF_DISH;
    const float round = bowl().round;
    return {ring, rib[k], rib[k + 1] - rib[k], 2 * M_PIf * round * sinf(.5f * (rib[k] + rib[k + 1]) / round), plates[k], 0};
  }
  const uint32_t row = hash3(ring, 5, 977);
  const float from = ringBegins(ring), wide = ringBegins(ring + 1) - from, around = 2 * M_PIf * bp::RK * fmaxf(cosf((from + .5f * wide) / bp::RK), .02f);
  return {ring, from, wide, around, max(3, int(around / (RING * (.6f + 1.1f * u01(row))))), u01(row * 3u + 1)};
}
DV Ring ringWith(float up, bool inDish) {
  int n = inDish ? OF_DISH : int(floorf(up / RING));
  if (inDish) {
    while (n < OF_DISH + IN_DISH - 1 && up >= ringAt(n).from + ringAt(n).wide) n++;
  } else n += up < ringBegins(n) ? -1 : up >= ringBegins(n + 1) ? 1 : 0;
  return ringAt(n);
}
DV float3 placeIn(const Ring& q, float along, float up, float r) {  // where something is: in plates along the ring; see Ring::from; km from the middle of the station (outside the dish)
  const float turn = ((along - q.first) / q.many - .5f) * 2 * M_PIf;
  if (q.id < OF_DISH) return f3(cosf(up / bp::RK) * cosf(turn), cosf(up / bp::RK) * sinf(turn), sinf(up / bp::RK)) * r;
  const Bowl d = bowl();
  const float a = up / d.round;
  return d.middle + ((d.east * cosf(turn) + d.north * sinf(turn)) * sinf(a) - d.axis * cosf(a)) * d.round;
}
struct Shard {
  uint32_t id;
  float3 seed;       // km: about its middle
  float size, edge;  // km: how large it is, about; to its border
  int most;          // how far the hull is cut up there: 0: a great sheet, 1: a plate, and so on
  float opens = 1e3f, parts = 1;  // to the seam that opens first, as a multiple of: km: how large the pieces are that this one parts. The larger they are, the wider it opens
};
constexpr float SEEN = 1.5f;  // km: from further away than that nobody asks how far it is to the border of a great sheet
DV Shard greatOf(const Ring& r, int plate) {  // which great sheet a plate belongs to: some of them are larger than others
  constexpr float LARGE = 27, SMALL = 14, MANY = .45f;  // km; share of the large ones that stay as they are
  const float3 middle = placeIn(r, plate + .5f, r.from + .5f * r.wide, bp::RK);
  const Piece a = pieceAt(middle + f3(7.7f), LARGE);
  if (u01(a.id * 5u + 1) < MANY) return {a.id, a.seed - f3(7.7f), .8f * LARGE, 1e3f, 0};
  const Piece b = pieceAt(middle + f3(1.9f), SMALL);
  return {hash3(a.id, b.id, 3), b.seed - f3(1.9f), .8f * SMALL, 1e3f, 0};
}
DV Shard shardAt(cudaTextureObject_t grain, float3 x, int most = 9) {  // most: so far cut up at most
  constexpr int SIZES = 5;
  constexpr float size[SIZES] = {5.4f, 2.4f, 1.1f, .5f, .23f}, stays[SIZES] = {.06f, .16f, .34f, .6f, 1};
  const Bowl d = bowl();
  const float r = length(x), c = clampf(dot(x, d.axis) / r, -1, 1), lip = fabsf(acosf(c) - acosf(d.lip)) * bp::RK;
  const bool inDish = c > d.lip;
  // a crack finds its way from beam to beam, never dead straight, and only in the dish it has ribs to follow
  // (a: how it strays on the way from one beam to the next; b: how steel tears, as rough on a small scale as on a large one)
  const float4 a = grainAt(grain, x / 1.9f), b = grainAt(grain, x / .55f + f3(4.7f)) * .16f + grainAt(grain, x / .21f + f3(2.3f)) * .07f, e = grainAt(grain, x / 8.5f + f3(1.3f)) * (inDish ? .4f : 1.8f);
  const float3 q = inDish ? normalize(x - d.middle) : x / r;
  const float up = (inDish ? acosf(clampf(-dot(q, d.axis), -1, 1)) * d.round : asinf(clampf(q.z, -1, 1)) * bp::RK) + e.x + a.x * .5f + b.x, strays = e.y + a.y * .5f + b.y;
  const float turn = (inDish ? atan2f(dot(q, d.north), dot(q, d.east)) : atan2f(q.y, q.x)) / (2 * M_PIf) + .5f;
  const Ring mine = ringWith(fmaxf(up, inDish ? 0 : -1e9f), inDish);
  const auto along = [&](const Ring& o) {  // the borders between its plates lean to either side
    const float LEANS = inDish ? .1f : .9f, flat = (turn + strays / o.around) * o.many + o.first, at = floorf(flat);
    const auto leans = [&](int n) { return LEANS * (u01(hash3(o.id, (n + o.many) % o.many, 613)) - .5f); };
    return flat + (leans(int(at)) * (1 - flat + at) + leans(int(at) + 1) * (flat - at)) * clampf((up - o.from) / o.wide - .5f, -.5f, .5f);
  };
  const float place = along(mine), wide = mine.around / mine.many;
  const int plate = int(floorf(place));
  const float2 in = make_float2((place - plate) * wide, fmaxf(up, inDish ? 0 : -1e9f) - mine.from);  // where in the plate, km
  if (most <= 0) {
    Shard s = greatOf(mine, plate);
    s.edge = fminf(s.edge, lip);
    const auto beside = [&](float far, int n, int k) {  // where the next plate belongs to another one there is a border
      if (far >= fminf(s.edge, SEEN) || (inDish && (n < OF_DISH || n >= OF_DISH + IN_DISH))) return;
      const Ring o = n == mine.id ? mine : ringAt(n);
      if (greatOf(o, n == mine.id ? k : int(floorf(along(o)))).id != s.id) s.edge = far;
    };
    beside(in.x, mine.id, plate - 1), beside(wide - in.x, mine.id, plate + 1), beside(in.y, mine.id - 1, 0), beside(mine.wide - in.y, mine.id + 1, 0);
    return s.id = hash3(s.id, inDish, 5), s.seed = inDish ? s.seed : normalize(s.seed) * r, s.parts = s.size, s.opens = s.edge / s.parts, s;
  }
  float2 low = make_float2(0, 0), high = make_float2(wide, mine.wide);
  Shard s = {hash3(mine.id, (plate + mine.many) % mine.many, 31), x, 0, fminf(fminf(fminf(in.x, high.x - in.x), fminf(in.y, high.y - in.y)), lip), most};
  s.parts = RING, s.opens = s.edge / s.parts;
  for (int n = 0; n < SIZES; n++) {
    for (int cuts = 0; cuts < 4; cuts++) {
      const float2 now = high - low;
      if (now.x * now.y < 1.5f * size[n] * size[n]) break;
      const bool across = now.x > now.y * (.6f + .8f * u01(s.id * 5u + 2));  // mostly the longer way
      const float slant = 1.3f * (u01(s.id * 7u + 3) - .5f), part = .3f + .4f * u01(s.id * 11u + 4);
      float &from = across ? low.x : low.y, &to = across ? high.x : high.y;
      const float cut = from + (to - from) * part, here = across ? in.x : in.y, aside = across ? in.y - .5f * (low.y + high.y) : in.x - .5f * (low.x + high.x);
      const float past = here - cut - slant * aside, far = fabsf(past) / sqrtf(1 + slant * slant);
      s.edge = fminf(s.edge, far), s.id = hash3(s.id, past > 0, n + 1);
      if (far < s.opens * size[n]) s.opens = far / size[n], s.parts = size[n];
      (past > 0 ? from : to) = cut;
    }
    if (n + 1 >= most || u01(s.id * 13u + 6) < stays[n]) break;
  }
  const float2 mid = (low + high) * .5f;
  s.seed = placeIn(mine, plate + mid.x / wide, mine.from + mid.y, r), s.size = sqrtf((high.x - low.x) * (high.y - low.y));
  return s;
}
// What a hull gives when it is stretched does not come evenly from all of its seams: where one has sprung open the steel beside it is no longer pulled. So a few tear wide open and the
// rest stay shut (as Mott found for shells), and a tear is wide in its middle and runs out at both ends. So many times as wide as all would be on average is the gap at x; the further it is
// stretched (by which share), the more of them give, and the longer the tears get
DV float yields(cudaTextureObject_t grain, float3 x, float stretched) {
  constexpr float SPREAD = .4f, WIDEST = 5, FIRST = .55f, ALL = -.55f, EVERYWHERE = .25f;  // how far `gives` strays, on average; ...; what has to be exceeded at first, and by a stretch of so much
  const float gives = grainAt(grain, x / 7.f + f3(5.1f)).x + .35f * grainAt(grain, x / 2.6f + f3(8.3f)).y;
  const float from = FIRST + (ALL - FIRST) * smooth(0, EVERYWHERE, stretched), z = from / SPREAD;
  const float mean = SPREAD * .3989423f * expf(-.5f * z * z) - from * .5f * erfcf(z * .70710678f);  // of what exceeds it, where that is spread like a bell
  return fminf(fmaxf(gives - from, 0) / mean, WIDEST);
}
// Where the hull has torn: a map of all directions, piece by piece, so that every opening ends at seams; and how far the station's own air has got from there
constexpr int TORN_U = 2048, TORN_V = 1024, FRONT_U = 1024, FRONT_V = 512, HARM_U = 2048, HARM_V = 1024;
struct Skin {
  float4* bent;   // Scene::bent
  float4* torn;   // when it cracked, s (1e9: not yet); share of the hull there that is left; by which share it is stretched because it bulges; -
  float4* harm;   // Harm: how much; and by how much that gets more with every km to the east and to the north; -
  float2* front;  // km above the hull that the air has come; how much of it is there, as the share of the hull right below that would have to be open for that
  float highest;  // the most of that
  float t, pace;  // s: now; so many times faster than in the film everything goes with this energy (Settings::flies)
  float closes;   // s: when the shutter closes: into what tears until then one can see
  float gives;    // 1: beside a hole it bends up; 0: the blast is so strong that it turns to plasma before it can move (Looks::lone), and only the cracks run on
  bool shut;      // nothing has torn yet, anywhere
};
HD int placeOf(float3 d, int U, int V) {  // on a map of so many cells
  const float2 w = wayOf(d);
  return min(max(int(w.y * V), 0), V - 1) * U + min(max(int(w.x * U), 0), U - 1);
}
DV float4 tornAt(const Skin& s, float3 d) { return s.torn[placeOf(d, TORN_U, TORN_V)]; }
DV float2 frontAt(const Skin& s, float3 d) {
  const float2 w = wayOf(d);
  const float x = w.x * FRONT_U - .5f, y = clampf(w.y * FRONT_V - .5f, 0, FRONT_V - 1.001f);
  const int a = int(floorf(x)), b = int(y);
  float2 o = make_float2(0, 0);
  for (int k = 0; k < 4; k++) {
    const float2 q = s.front[(b + (k >> 1)) * FRONT_U + ((a + (k & 1)) % FRONT_U + FRONT_U) % FRONT_U];
    const float part = (k & 1 ? x - a : 1 - x + a) * (k >> 1 ? y - b : 1 - y + b);
    o.x += q.x * part, o.y += q.y * part;
  }
  return o;
}
// Share of the hull that is open: first the seams, as it is stretched, then holes. left: of it; moved: km outwards; bends: see Skin::torn
HD float wider(float moved, float bends) { return 1 + fmaxf(fmaxf(moved, 0) / bp::RK + bends - Scene::GIVES, 0); }
HD float opens(float left, float moved, float bends) {
  const float w = wider(moved, bends);
  return 1 - fminf(left / (w * w), 1);
}
DV float4 smoothAt(const float4* map, int U, int V, float3 d) {  // on a map of so many cells, without a jump anywhere
  const float2 w = wayOf(d);
  const float x = w.x * U - .5f, y = clampf(w.y * V - .5f, 0, V - 1.001f);
  const int a = int(floorf(x)), b = int(y);
  const auto at = [&](int p, int q) { return map[q * U + ((p % U) + U) % U]; };
  return (at(a, b) * (1 - x + a) + at(a + 1, b) * (x - a)) * (1 - y + b) + (at(a, b + 1) * (1 - x + a) + at(a + 1, b + 1) * (x - a)) * (y - b);
}
// Beside a hole the hull does not go on as if nothing had happened: that is smaller than the calculation's cells. What streams out bends up the border, so that it rises towards the hole
// like a petal; and further away than one can see it bend, the seams between its plates have sprung open
struct Harm {
  float much;    // share of the hull around that place that is open; what lies close counts for most
  float3 rises;  // by how much that gets more with every km, and which way
};
DV float3 slopeOf(float3 way, float east, float north) {
  const float3 e = normalize(f3(-way.y, way.x, 1e-6f));
  return e * east + cross(way, e) * north;
}
DV Harm harmAt(const Skin& s, float3 way) {
  const float4 q = smoothAt(s.harm, HARM_U, HARM_V, way);
  return {q.x, slopeOf(way, q.y, q.z)};
}
__global__ void kHarm(Views v, Skin s) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x, x = i % HARM_U, y = i / HARM_U;
  if (y >= HARM_V) return;
  constexpr int RINGS = 9, WAYS = 14;
  constexpr float CLOSE = 3, BENDS = 1.5f;  // km; s that it takes until it has bent (in the film)
  const float3 way = wayAt((x + .5f) / HARM_U, (y + .5f) / HARM_V), east = normalize(f3(-way.y, way.x, 1e-6f)), north = cross(way, east);
  float much = 0, all = 0, toEast = 0, toNorth = 0;
  for (int n = 0; n < RINGS * WAYS; n++) {
    const float far = n / WAYS + .5f, turn = 2 * M_PIf * (n % WAYS + .5f * (n / WAYS % 2)) / WAYS, counts = far * expf(-.5f * far * far / (CLOSE * CLOSE));
    const float a = cosf(turn), b = sinf(turn);
    const float3 there = normalize(way + (east * a + north * b) * (far / bp::RK));
    const float4 torn = tornAt(s, there);
    all += counts;
    if (torn.x > s.t) continue;
    const float part = counts * opens(torn.y, hullAt(v, there).x, torn.z) * smooth(0, BENDS, (s.t - torn.x) * s.pace), rises = part * far / (CLOSE * CLOSE);
    much += part, toEast += rises * a, toNorth += rises * b;
  }
  s.harm[i] = make_float4(much / all, toEast / all, toNorth / all, 0);
}
// What has become of the hull where a piece of it was
struct Tear {
  float cracked, opened;  // s: when it did; 1e9: not yet
  float left, moved, bends;
  Harm harm;
};
// The map of the hull is coarser than the pieces: all that lie in one lump of the station take one of its places near them, or one would see its cells
DV Tear tears(const Views& v, const Skin& s, float3 seed) {
  const float3 way = normalize(seed);
  const float2 w = wayOf(way);
  const uint32_t lump = pieceAt(seed + f3(3.3f), 1.7f).id;
  const int x = int(floorf(w.x * WAY_U - .5f + u01(lump * 3u + 1))), y = int(floorf(w.y * WAY_V - .5f + u01(lump * 7u + 2)));
  const int at = min(max(y, 0), WAY_V - 1) * WAY_U + ((x % WAY_U) + WAY_U) % WAY_U;
  const float4 hull = v.hull[at], bent = s.bent[at];
  return {bent.x, hull.z, hull.y, hull.x, bent.y, {0, f3(0)}};
}
DV float4 bentAt(const Skin& s, float3 way) { return smoothAt(s.bent, WAY_U, WAY_V, way); }  // the same without a jump anywhere
DV float3 slopeAt(const Skin& s, float3 way) {  // which way the hull rises there, and how steeply
  const float4 q = bentAt(s, way);
  return slopeOf(way, q.z, q.w);
}
DV float apartAt(const Views& v, const Skin& s, float3 way) {  // so many times as large as a piece is the gap beside it: that is so all along a crack, and not only at one piece
  return wider(hullAt(v, way).x, bentAt(s, way).y) - 1;
}
// It breaks into great sheets first, and the more it is stretched, the smaller its pieces get. Steel is not as strong everywhere: one place cracks up to LATER s after another,
// and one sheet falls apart sooner than the next. And what the calculation finds missing where it cracks has been torn off or eaten away piece by piece: that takes GOES s
// (both: in the film)
constexpr float LATER = .5f, GOES = 1;
constexpr int ONE_BY_ONE = 3;  // Shard::most of the pieces that crack one by one: so what has torn ends anywhere, and not where a plate does
DV float laterAt(cudaTextureObject_t grain, float3 seed) {  // 0 to 1: how much later than the first one a piece cracks; what lies close together does so at about the same time
  return clampf(.5f + .8f * grainAt(grain, seed / 5.f + f3(6.7f)).x + .4f * grainAt(grain, seed / 1.9f + f3(2.9f)).y, 0, 1);
}
constexpr float FELT = .012f;  // less Harm::much than this does nothing
DV float luckOf(const Shard& s) { return .6f + .8f * u01(s.id * 17u + 5); }
DV float holdsUntil(const Shard& great) { return 2.5f * Scene::GIVES / luckOf(great); }  // it falls into its plates when the hull there is stretched by so much more than the first cracks take
// And what is missing is not worn off every piece alike: whole patches have gone, and along their borders single pieces. When it is a piece's turn: 0: first, 1: last of all; each
// number comes equally often, so that as much is gone as the calculation says
DV float turnOf(cudaTextureObject_t grain, const Shard& s) {
  constexpr float PATCH = 3.2f, PLACE = .72f, LUCK = 1 - PLACE, K = 1 / (2 * PLACE * LUCK);  // km; how much its place decides, and how much luck
  const float place = 1 / (1 + expf(-4.7f * grainAt(grain, s.seed / PATCH + f3(2.3f)).z)), both = PLACE * place + LUCK * u01(s.id * 13u + 8);
  return both < LUCK ? K * both * both : both > PLACE ? 1 - K * (1 - both) * (1 - both) : (both - .5f * LUCK) / PLACE;
}
// x: a place, as it was built; alone: without what holes do to it; false: that is still whole
DV bool brokenAt(const Views& v, const Skin& s, cudaTextureObject_t grain, float3 x, Shard& piece, Tear& tear, bool alone = false) {
  const Shard plate = shardAt(grain, x, 1), bit = shardAt(grain, x, ONE_BY_ONE);
  Tear all = tears(v, s, bit.seed);
  all.cracked += LATER / s.pace * laterAt(grain, bit.seed);
  if (!alone) all.harm = harmAt(s, normalize(plate.seed));
  const bool cracks = all.cracked <= s.t, harmed = all.harm.much >= FELT;
  if (!cracks && !harmed) return false;
  // the faster something is torn apart, the smaller its pieces get (as Grady found): with the speed to the power of 2/3
  const float finer = fminf(powf(s.pace, .67f), 4), stretched = cracks ? wider(all.moved, all.bends) - 1 : 0, luck = luckOf(plate);
  const float much = stretched / Scene::GIVES * luck * finer, harm = all.harm.much * luck;
  // around a hole it bends up in whole plates, and the closer to it, the smaller are the pieces; the smallest come from being pulled further and further apart
  int most = harmed ? 1 + (harm > .05f) + (harm > .14f) + (harm > .28f) : 0;
  if (cracks && all.left < 1) most = max(most, 3);  // nor does the first hole have the shape of a plate
  if (!most) piece = shardAt(grain, x, 0);
  if (most || stretched > holdsUntil(piece)) piece = shardAt(grain, x, max(most, 1 + (much > 3) + (much > 8) + (much > 20) + (much > 40)));
  tear = piece.most ? tears(v, s, piece.seed) : all, tear.harm = all.harm;
  if (!alone && piece.most) tear.harm = harmAt(s, normalize(piece.seed));
  tear.cracked = cracks ? all.cracked : s.t, tear.left = cracks ? 1 - (1 - tear.left) * smooth(0, GOES, (s.t - all.cracked) * s.pace) : 1;
  return true;
}
// All loose pieces, for every direction and each of the layers that they fly in (plates.h): how far from the middle of the station their outside is, km (0: there is none); by
// how much it rises with every km to the east and to the north; and how thick they are, km. See relief.h
// Where the hull is still whole the first layer has that with a minus
constexpr int LAYERS = 4, RELIEF_U = 8192, RELIEF_V = 4096, TALL = 32;
struct Relief {
  float4* at;
  float2* tall;         // the outermost and the innermost of them all for every TALL x TALL directions and those around them, km (0: none)
  float lowest, highest;  // km; highest 0: there are none at all
};
__global__ void kTorn(Views v, Skin s, cudaTextureObject_t grain) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= TORN_U * TORN_V) return;
  const float3 way = wayAt((i % TORN_U + .5f) / TORN_U, (i / TORN_U + .5f) / TORN_V);
  float3 n;
  Shard piece;
  Tear tear;
  if (!brokenAt(v, s, grain, way * hullShape(way, n), piece, tear, true)) return void(s.torn[i] = make_float4(1e9f, 1, 0, 0));
  constexpr float SOFT = .15f;  // what is beside a hole feels it little by little
  s.torn[i] = make_float4(tear.cracked, piece.most ? clampf((turnOf(grain, piece) - 1 + tear.left) / SOFT, 0, 1) : tear.left, tear.bends, 0);
}
__global__ void kFront(Views v, Skin s, float fast, float t, float oldest) {  // oldest: s that the first opening is old
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= FRONT_U * FRONT_V) return;
  constexpr float ASIDE = .6f;  // so much faster it gets away from the hull than along it
  const int x = i % FRONT_U, y = i / FRONT_U;
  const float3 way = wayAt((x + .5f) / FRONT_U, (y + .5f) / FRONT_V);
  const float far = fast * oldest * ASIDE / bp::RK;  // as an angle
  const int high = int(far / M_PIf * FRONT_V) + 1, wide = min(int(far / (2 * M_PIf) * FRONT_U / fmaxf(sqrtf(1 - way.z * way.z), .02f)) + 1, FRONT_U / 2);
  const float part = 2 * M_PIf * M_PIf / (FRONT_U * FRONT_V) * bp::RK * bp::RK;  // km2 of the hull that each place on the equator of the map stands for
  float most = 0, comes = 0;
  for (int b = max(y - high, 0); b <= min(y + high, FRONT_V - 1); b++)
    for (int a = x - wide; a <= x + wide; a++) {
      const float3 from = wayAt((a + .5f) / FRONT_U, (b + .5f) / FRONT_V);
      const float4 torn = tornAt(s, from);
      const float late = t - torn.x;
      if (late <= 0) continue;
      const float aside = length(way - from) * bp::RK / ASIDE, up2 = fast * fast * late * late - aside * aside;
      if (up2 <= 0) continue;
      // it spreads over a round patch, thinner and thinner to the edge
      const float wide = fmaxf(ASIDE * fast * late, .7f), thins = up2 / (fast * fast * late * late);
      most = fmaxf(most, up2), comes += part * sqrtf(1 - from.z * from.z) * opens(torn.y, hullAt(v, from).x, torn.z) * 3 * thins * thins / (M_PIf * wide * wide);
    }
  s.front[i] = make_float2(sqrtf(most), fminf(comes, 1));
}
