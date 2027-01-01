// plates.h - the pieces of the hull: how each of them lies, stands or tumbles, and what its outside looks like, with the film's own hull on it (hullatlas.h). How a
// ray meets them: relief.h.
//   What is drawn by hand here: how the pieces turn.
#pragma once
#include "veil.h"

constexpr float THICK = 1.4f;  // km: the armour, and the decks that hang from it: so much at most

struct Plate {  // the part of the hull that a ray meets
  float s;      // km along the ray; < 0: none
  float3 was;   // where that place was built (km from the middle of the station)
  float3 n;     // which way the smooth shape of the hull faces there
  float late;   // s since it cracked, as long as that would have taken in the film's own explosion; <= 0: not yet
  bool loose;   // it is a piece of its own
  float3 slope; // which way it rises there, and how steeply: slopeAt
  float chink, gap;  // share of the pixel that a gap beside the piece takes up, too narrow to be seen as one; km: how wide it is
  float3 axis;  // it has turned round this ...
  float angle;  // ... by so much
  float high;   // km that it stands out there from where the hull would be if it had not
  float thick;  // km that the piece is thick there
  float3 rises; // and by how much that gets more with every km
  float deep;   // km below its outside, where the ray meets its broken edge or its back; 0: its outside
  float3 faces; // which way that edge faces
  float streams; // 1: there is a hole beside it, and gas streams past; 0: only the next piece, which lies a little deeper
};
DV float3 turned(float3 v, float3 axis, float angle) {
  const float c = cosf(angle);
  return v * c + cross(axis, v) * sinf(angle) + axis * (dot(axis, v) * (1 - c));
}
// A direction in a part of the hull that is tilted because it bulges; way: straight out from the middle
DV float3 tilted(float3 v, float3 way, float3 slope) { return normalize(v + way * dot(v, slope) - slope * dot(v, way)); }
// The pieces fly at slightly different speeds, so in time they lie in a few layers. How far a layer has moved compared with what the calculation says, `late`
// seconds after the hull there tore
DV float layerMoves(int n, float late) {
  constexpr float more[LAYERS] = {1, 1.13f, .9f, .78f};
  return 1 + (more[n] - 1) * smooth(0, 8, late);
}
// How thick a piece is, `edge` km from its border: there only the armour is left. The decks that hang from it have been torn off, from one piece more than from the next
DV float thickAt(const Shard& piece, float edge) {
  constexpr float ARMOUR = .28f;  // km
  const float luck = piece.most ? u01(piece.id * 23u + 8) : 1, most = ARMOUR + (THICK - ARMOUR) * luck * luck;
  return ARMOUR + (most - ARMOUR) * smooth(0, fminf(.3f * piece.size, 1.2f), edge);
}
// A place on the hull between pieces that were packed without gaps and now lie `apart` times their size further from each other: x: where it is, as if they were still packed, and then
// where it was built; false: in the gap. As long as they hardly lie apart only some seams have given (yields); later every piece flies by itself, with a gap all around it. A gap that is
// too narrow for the picture only takes up a share of the pixel: the map of the pieces has no place for it, and would have a hole here and there instead. slims: km that the piece covers less
// because it has turned; km: how wide a pixel is; h: how thick the piece is there, and the gap
DV bool between(cudaTextureObject_t grain, const Shard& piece, float apart, float worn, float slims, float km, float3& x, Plate& h) {
  constexpr float TIGHT = .12f, LOOSE = .5f;
  const float free = smooth(TIGHT, LOOSE, apart), tears = apart * (1 - free) * yields(grain, x, apart);
  if (const float gap = piece.size * apart * free + piece.parts * tears + slims + worn; gap < .7f * km) {
    if (const float near = 1 - piece.opens * piece.parts / km; near > 0) h.chink = fminf(h.chink + near * gap / km, 1), h.gap = fmaxf(h.gap, gap);
    return h.thick = thickAt(piece, piece.edge), true;
  }
  x = piece.seed + (x - piece.seed) * (1 + apart * free);
  const Shard there = free > 0 ? shardAt(grain, x, piece.most) : piece;
  const float edge = fminf(there.edge, (there.opens - .5f * tears) * there.parts) - worn;
  h.thick = thickAt(piece, edge);
  return there.id == piece.id && edge > 0;
}
DV void asBuilt(const Scenery& e, Plate& h) {  // as the hull lies while it is whole
  h.chink = h.gap = h.high = h.angle = h.deep = h.late = h.streams = 0, h.thick = THICK, h.rises = f3(0), h.axis = f3(1, 0, 0), h.loose = false;
  h.slope = slopeAt(e.skin, normalize(h.was));
}
// Which piece of this layer is there where the hull was built at h.was (it faces the way h.n), and how it lies; false: none. First the great sheets move apart, and once they fall
// to pieces, these do; beside a hole all of it bends up, and in that every piece lies a little askew, some are flung out further than others, and once they are free they tumble, each round an
// axis that lies in the hull. Only a share of the hull is left (turnOf), and the closer a piece is to its turn, the more its border has been eaten away. km: how wide a pixel is there
DV bool holds(const Scenery& e, Plate& h, int layer, float km) {
  constexpr float SPRINGS = .35f, LIFTS = 4, ROCKS = .7f, FLINGS = 3;  // how far apart the harm moves them; km by which it bends up the hull at most; by what angle a piece may lie askew in that; km
  const cudaTextureObject_t grain = e.veil.grain;
  Shard o;
  Tear torn;
  asBuilt(e, h);  // its slope, too, or each piece would be lighter or darker than the hull beside it
  if (!(h.loose = brokenAt(e.v, e.skin, grain, h.was, o, torn))) return true;
  const float stretched = apartAt(e.v, e.skin, normalize(h.was)), stays = torn.cracked < e.k.t ? 1.f : 0.f;  // only what has cracked has moved apart
  const Shard great = o.most ? shardAt(grain, h.was, 0) : o;
  const float first = stays * fminf(stretched, holdsUntil(great));
  const float3 from = h.was;
  if (!between(grain, great, first, 0, 0, km, h.was, h)) return false;
  Shard p;
  Tear q;
  if (o.most && (h.was.x != from.x || h.was.y != from.y) && brokenAt(e.v, e.skin, grain, h.was, p, q)) o = p, torn = q;
  const Harm here = harmAt(e.skin, normalize(from));
  constexpr float SOFT = .1f;  // so much Harm::much it takes until it is bent up as steeply as it gets, or there would be a kink all along the border of what is loose
  const float feels = clampf(here.much - 2 * FELT, 0, 1), bent = .5f * M_PIf * feels * feels / (feels + SOFT), grows = .5f * M_PIf * feels * (feels + 2 * SOFT) / ((feels + SOFT) * (feels + SOFT));
  const float lifts = LIFTS * e.skin.gives;
  h.high = lifts * sinf(bent), h.rises = here.rises * (lifts * grows * cosf(bent));
  h.late = fmaxf((e.k.t - torn.cracked) * e.skin.pace, 1e-3f), h.slope += h.rises;
  if (int(u01(o.id * 11u + 3) * (LAYERS - .001f)) != layer) return false;
  if (!o.most) return true;
  const float gone = 1 - torn.left, lasts = turnOf(grain, o) - gone;
  if (lasts < 0) return false;
  const float turn = 6.2831853f * u01(o.id * 3u + 1), free = fmaxf(e.k.t - torn.opened, 0) * e.skin.pace;
  float3 a, b;
  onb(h.n, a, b);
  const float luck = u01(o.id * 29u + 4);
  h.high += FLINGS * e.skin.gives * luck * luck * smooth(.1f, .7f, torn.harm.much);
  const float tumbles = (u01(o.id * 5u + 2) - .5f) * .16f * powf(o.size, -.6f) * free;  // in the film about 100 s a turn for 500 m
  h.angle = tumbles + ROCKS * e.skin.gives * (u01(o.id * 19u + 6) - .5f) * smooth(0, .4f, torn.harm.much), h.axis = a * cosf(turn) + b * sinf(turn);
  const float worn = .3f * clampf(1 - lasts / (.05f + .5f * gone), 0, 1) * smooth(0, .15f, gone) * o.size;  // km, from its border inwards
  const float3 across = cross(h.axis, h.n), off = h.was - o.seed;
  const float c = cosf(h.angle), slim = copysignf(fmaxf(fabsf(c), .16f), c), side = dot(off, across), steep = -sinf(h.angle) / slim;
  h.rises += across * steep, h.high += side * steep;
  h.was = o.seed + (h.axis * dot(off, h.axis) + across * (side / slim) + h.n * dot(off, h.n));  // turned like that it covers less
  return between(grain, o, (1 + stretched * stays) / (1 + first) - 1 + SPRINGS * torn.harm.much, worn, o.size * (1 - fabsf(slim)), km, h.was, h);
}
struct Luck {        // for one of the rays that make up a pixel
  int n;             // which of them it is
  float turn, part;  // drawn by chance, 0 to 1
};
// The gas is as wide as the hole that it comes out of, and wider: so what stands in its way throws no shadow with an edge to it. Every ray looks at the light from a few directions, and
// all rays of a pixel together find how much of it gets there. past: what share of the light from a direction gets past the pieces of the hull.
// What share of the light gets to a place that faces the way n; from: see Given: as strong as if it came evenly from all directions within a certain angle of it
template <class Past> DV float getsPast(float3 n, float3 from, const Luck& luck, Past past) {
  constexpr int WAYS = 64, AT_ONCE = 16;
  const float one = length(from);
  if (one < 1e-3f) return 1;
  float3 a, b;
  onb(from / one, a, b);
  float all = 0, gets = 0;
  for (int k = 0; k < AT_ONCE; k++) {
    const int c = (luck.n * AT_ONCE + k) * 23 % WAYS;  // those of one ray lie far apart
    const float up = 1 - 2 * (1 - one) * (c + luck.part) / WAYS, side = sqrtf(fmaxf(1 - up * up, 0)), turn = 2.3999632f * c + 2 * M_PIf * luck.turn;
    const float3 to = a * (side * cosf(turn)) + b * (side * sinf(turn)) + from * (up / one);
    if (const float counts = dot(n, to); counts > 0) all += counts, gets += counts * past(to);
  }
  return all > 0 ? gets / all : 1;
}
// All light on a place at p that faces the way n, lux: also that from below the hull. By cones that lie evenly over all that the place can see
template <class Past> DV float3 gasOn(const Scenery& e, float3 p, float3 n, const Luck& luck, Past past) {
  constexpr int CONES = 80, AT_ONCE = 40;
  float3 a, b;
  onb(n, a, b);
  const float3 from = p + n * (1.2f * e.v.fine.cell);
  float3 sum = f3(0);
  for (int k = 0; k < AT_ONCE; k++) {
    const int c = (luck.n * AT_ONCE + k) * 7 % CONES;
    const float side = sqrtf((c + luck.part) / CONES), turn = 2.3999632f * c + 2 * M_PIf * luck.turn;
    const float3 to = a * (side * cosf(turn)) + b * (side * sinf(turn)) + n * sqrtf(fmaxf(1 - side * side, 0));
    if (const float3 L = through(e.v, e.veil, e.skin, from, to, .25f, true); lum(L) > 0) sum += L * past(to);
  }
  return sum * (M_PIf / AT_ONCE);
}
// K: the skin of steel at p, where the hull is broken and faces the way n. If the gas that has got there is hotter than steel can get, that melts and boils within a hundredth of a
// second, and where it is thin or no longer as hot, the steel is as hot as that. lux: the light on it
DV float hotIn(const Scenery& e, float3 p, float3 n, float lux) {
  constexpr float BOILS = 3200, NINTH = .11f, OFF = .5f;  // K; what shines at about 3000 K gets brighter with the ninth power of how hot it is; km
  const float3 from = p + (n - normalize(p)) * OFF;
  const float4 q = depthIn(e.veil, from) > 0 ? gridAt(e.veil, from, 2) : awayAt(e.veil, from);
  const float bright = q.w > 0 ? fminf(lum(f3(q.x, q.y, q.z)) / (q.w * e.veil.unit), lux / M_PIf) : 0;  // it never outshines all that it sees
  return fmaxf(scorched(e.k, lux), BOILS * powf(fminf(bright / lum(shine(e.k, BOILS)), 1), NINTH) * (1 - expf(-2 * q.w)));
}
// The light of the gas above the hull on what faces the way n, lux. On what lies flat this is exact, and what stands up and faces the gas gets much more: that brings out every edge, for
// most of this light only grazes the hull. AROUND: a little of it comes from all sides
DV float3 falls(const Given& g, float3 n) {
  constexpr float AROUND = .1f;
  return g.lux * (fmaxf(dot(n, g.from), 0) + AROUND * (1 - length(g.from)));
}
// The light of steel at so many K in this light: what it throws back and what it glows with, unless it is ablaze; uneven: see unevenly
DV float3 steelIn(const Looks& k, float3 lux, float3 paint, float hot, float glows, float uneven) {
  const float burns = ablaze(k, lum(lux));
  return burns > hot ? shine(k, burns) * uneven : lux * paint / M_PIf + shine(k, hot) * glows;
}
constexpr float GIVES_BACK = .25f;  // so much of the light on it the hull throws back, as a whole
DV float3 fromHull(const Given& g, float3 way, float3 n) { return falls(g, way) * (GIVES_BACK * .5f * (1 - dot(n, way))); }  // on what is not turned straight out, and so sees some of it
DV bool fromBehind(const Plate& h, float3 d) { return dot(h.n, turned(-d, h.axis, -h.angle)) < 0; }  // d: which way the ray goes
// Light from the outside of a piece of the hull, or from its back, cd/m2; p: where it is now; d: which way the ray goes; km: how wide a pixel is there; past: see gasOn
template <class Past> DV float3 hullLight(const Scenery& e, const Plate& h, float3 p, float3 d, float km, const Luck& luck, Past past) {
  const float3 way = normalize(p), built = normalize(h.was), toEye = turned(-d, h.axis, -h.angle);  // as if the piece had not turned
  const bool back = fromBehind(h, d);
  float3 n;
  const float r = hullShape(built, n);
  const HullSpot s = hullSeen(e.atlas, built * r, n, back ? n : toEye, .5f * km);  // half a pixel comes closest to the film
  const auto turns = [&](float3 x) { return tilted(turned(x, h.axis, h.angle), way, h.slope) * (back ? -1.f : 1.f); };
  const float3 now = turns(s.normal), side = turns(n);
  const float3 paint = back ? s.albedo * (.35f + .5f * vnoise(h.was * 14.f)) : s.albedo;  // on the inside: torn decks, bare and dark
  const float sunny = sunThrough(e.veil, p + side * e.v.fine.cell, e.k.sun, e.v.fine.cell, .08f) * past(e.k.sun);  // the station's own shadow is in the atlas
  float3 L;
  if (back) L = e.k.lux * paint * (sunny * fmaxf(dot(now, e.k.sun), 0.f) / M_PIf);
  else {
    const auto sunOn = [&](float3 x) { return fmaxf(dot(x, e.k.sun), 0.f) + .03f; };  // never nothing, for the atlas has the exact share
    L = (s.sun * (sunny * fminf(sunOn(now) / sunOn(s.normal), 4)) + s.fill) * FILM_LIGHT;
    if (e.lamps < LAST_LAMP) L += s.lamps * (hullLampsLeft(built, s.battery, e.lamps) / fmaxf(.1f, dot(n, toEye)) * FILM_LIGHT);
  }
  const Given g = shedAt(e.shed, way);
  // as it was built, and with its neighbours still around it as long as it is not loose
  const auto gasAs = [&](const HullForm& form) {
    const float3 faces = back ? now : turns(form.normal);
    const auto pastAll = [&](float3 to) { return h.loose || getsTo(e.atlas, form, turned(to, h.axis, -h.angle)) ? past(to) : 0.f; };
    return (back ? gasOn(e, p, now, luck, past) : falls(g, faces) * getsPast(faces, g.from, luck, pastAll)) + fromHull(g, way, faces);
  };
  const int best = sideAbove(e.atlas, built * r);
  float3 gas = gasAs(hullForm(e.atlas, built * r, best));
  if (e.gentle > 0 && !back) {
    float all = 1;
    for (int k = 0; k < HullAtlas::SIDES; k++)
      if (const float share = k == best ? 0 : formShare(e.atlas, built * r, k, best); share > 0) gas += gasAs(hullForm(e.atlas, built * r, k)) * share, all += share;
    gas = gas / all;
  }
  const float uneven = unevenly(e.k, e.veil.grain, h.was, back ? DECKED : 1, e.k.stirs.fine * km);
  L += steelIn(e.k, gas, paint, back ? hotIn(e, p, now, lum(gas)) : scorched(e.k, lum(gas)), .8f, back ? uneven : sqrtf(uneven));  // its outside is steel all over
  const Spot own = spotSeen(e.v, p - way * e.v.fine.cell, e.k.t);  // what it glows with by itself
  if (own.lumps > 0) L += shine(e.k, fminf(own.warm / own.lumps, 2300)) * .7f;
  return L;
}
// Light from the broken edge of a piece, or from what one sees of it from below: decks above each other, torn off, and they glow in what streams past
template <class Past> DV float3 edgeLight(const Scenery& e, const Plate& h, float3 p, float3 d, float km, const Luck& luck, Past past) {
  constexpr float DECKS = .24f, PAINT = .11f;  // km: what stands out as one storey; how much of the light they throw back
  const float4 q = grainAt(e.veil.grain, p / .45f), o = grainAt(e.veil.grain, p / 1.7f);
  const float decks = .5f + .5f * cosf(2 * M_PIf * (h.deep + .1f * o.x) / DECKS) * smooth(.6f, .2f, km / DECKS);  // as far as the picture can show them
  const float paint = PAINT * (.35f + .9f * decks) * clampf(1 + .9f * q.x, .3f, 2), cell = e.v.fine.cell;
  const float3 way = normalize(p), n = normalize(h.faces + f3(q.y, q.z, q.w) * .6f);  // torn, so it never faces quite the same way
  const float3 gas = gasOn(e, p, n, luck, past) + fromHull(shedAt(e.shed, way), way, n);
  const float3 sun = e.k.lux * (sunThrough(e.veil, p + n * (1.2f * cell), e.k.sun, cell, .08f) * fmaxf(dot(n, e.k.sun), 0.f) * past(e.k.sun));
  // What streams past hugs one stretch of an edge and heats it, and comes off the next; and what is thin gets as hot as the gas, what is thick does not
  const float hugs = smooth(-.3f, .4f, grainAt(e.veil.grain, p / 5.f + f3(3.3f)).x), thin = clampf(q.x + .5f * o.x, -1, 1);
  const float hot = fmaxf(scorched(e.k, lum(gas)), hotIn(e, p, h.faces, lum(gas)) * h.streams * (.7f + .22f * hugs + .08f * thin));
  return steelIn(e.k, gas + sun, f3(paint), hot, .5f + .3f * decks, unevenly(e.k, e.veil.grain, p, DECKED, e.k.stirs.fine * km));
}
