// looks.h - how matter from the blast looks: how strongly it stops light, how hot its outside seems, how much light that is, and how long it can go on.
// The rules come from models that follow the outside of such a cloud layer by layer, with vapour, drops and light (they are not part of this package);
// here they are formulas that can be asked for every cell. Units as in grid.h; light in cd/m2 as linear red, green and blue.
#pragma once
#include "step.h"

struct White {              // how white hot gas is drawn (wedge.h)
  float calmer = .4f;       // sound is so fast in it that it evens out what is small: of what is smaller than `small` km only so much is left, ...
  float small = 4, large = 20;  // ... and of what is larger than `large` all
  float finest = .4f;       // km: the finest of it
  float varies = 2;         // e^varies times as bright are its brightest threads, and as much darker, and redder, its darkest places
  float plasma = 2.4f;      // the same in what was plasma all through, as long as one only sees its outside: the first fireballs of nuclear bombs are mottled like that
  float knit = .9f;         // share of the light of gas that one sees into which comes from the net of threads in it (wedge.h: threadsAt); ...
  float net = 30;           // ... km: how wide its largest meshes are, as it comes out; ...
  float thin = .015f;       // ... and how thin the threads, compared with the meshes
  float clouds = 2;         // e^clouds times as bright are the brightest regions of such gas
  float mixed = .5f;        // so much more of the light of a thread comes from steel, and of the light between them from all the rest
  float outside = .7f, inside = 1.3f;   // so many times as bright as on average it is where it can shine out into space all around, and deep in a fold
  float broad = 0;          // so much of the two largest kinds of what strays there is in it (wedge.h: strayAt)
  float fold = .13f, nook = .04f;  // what lies closer than this times the way from the middle of the station makes a fold, a large one and a small one; ...
  float nooks = .5f;        // ... and so much the small ones count
  float rim = .35f;         // see cooler ...
  float round = .8f;        // ... so much it darkens to its rim as one ball does, like the sun, and not each swelling for itself
  float gives = .8f;        // see stays: how much of its light it loses to what is dark beside it
  float boils = 1;          // how uneven it has become on its way out through the wreck (wedge.h: boilsAt), times our best guess; ...
  float eddy = 14;          // ... km: the largest of what is uneven, as it comes out; ...
  float smaller = .8f;      // ... and so much less the next kind counts, which is half as large; ...
  float veins = .5f;        // ... and so much of that are bright threads between darker heads, not just clouds
  float deeper = .3f;       // ... one sees deeper and deeper into it, and so ever new ones: so much of that counts, or it would seem to boil; ...
  float bends = .35f;       // ... the large ones carry the small ones along so far, times how large they are: much, and all of it is drawn out into strands
  float chance = 0;         // which of all the patterns that could have come of it this one is
  float even = 1;           // so many times more bits than in smoke have to share a cell of the picture
  float lit = .5f;          // what boils in the light of plasma (ablaze) is so much as uneven as that itself (shell.h: unevenly)
  float wanders = 1.2f;     // km: in young plasma light has carried heat so far by the time it bursts out, and that grows with the cloud (wedge.h: kWanders)
  float ever = 0;           // 1: in plasma, too, every cell of the picture looks up what is smaller than the bits, down to `finest`, as white hot gas always does
  float curls = .3f;        // where it pushes against smoke the two have run into each other so far, times how large the curls are (wedge.h: curled)
};
struct Stirs {         // how gas and smoke have been stirred in what is too small for the calculation's cells (wedge.h: strayAt)
  float rolls = 1.2f;  // eddies have carried what is in them at most so far, times how large they are
  float runs = .25f;   // and light matter has run ahead of heavy matter at most so far
  float fine = 2;      // points of the picture that the smallest eddy is wide
};
struct Looks {
  float t = 0;                // s after the reactor went
  float limit = 1;            // boiled steel that gets out with more heat than a certain amount (whitens) shines white until it has shone that heat away;
                              // cooler gas hides behind its own smoke at once. This times our best guess, which may be wrong by .7 to 1.5
  float body = 1.3f;          // km: how wide the stream of white hot gas is where it comes out
  float fresh = 0;            // MJ/kg that the reactor's own gas held at first
  float grains = 1;           // how big the drops are that boiled steel turns to, times our best guess
  float swollen = 1;          // so many times as large as when it came out is by now what is uneven in white hot gas
  float lone = 0;             // 1: the blast is so strong that all of it was plasma, and flies apart too fast to turn to drops again (Lone)
  float dear = 1 / 70.f;      // W/m2 that come with every lux of the light of the hot gas. The hotter that is the more of it nobody can see: at 5000 K 1/87, at 400,000 K 184
  float spray = .19f;         // m2 covered by a kg of spray (drops of 1.2 mm)
  float piece = .22f;         // km: what crushed wreck breaks into
  float block = .22f;         // km: what the hull breaks into
  float3 sun = f3(0), lux = f3(0);  // direction to the sun; its light on a surface that faces it, lux
  White white;
  Stirs stirs;
  const float3* glow = nullptr;     // the table below, on the card
  Steel steel = {};                 // the tables of what it is made of
};
constexpr int GLOWS_N = 512;
constexpr float GLOW0 = 500, GLOW1 = 2e8f;  // K: ends of the table

inline std::vector<float3> glowTable() {
  std::vector<float3> v(GLOWS_N);
  for (int i = 0; i < GLOWS_N; i++) {
    double c[3];
    iron::glow(GLOW0 * pow(double(GLOW1) / GLOW0, double(i) / (GLOWS_N - 1)), c);
    v[i] = f3(float(std::max(0., c[0])), float(std::max(0., c[1])), float(std::max(0., c[2])));
  }
  return v;
}
HD float3 shine(const Looks& k, float T) {  // of a surface at T that shines as strongly as anything can
  if (T <= GLOW0) return f3(0);
  const float q = fminf(log2f(T / GLOW0) / log2f(GLOW1 / GLOW0) * (GLOWS_N - 1), GLOWS_N - 1.001f);
  const int i = int(q);
  return lerp3(k.glow[i], k.glow[i + 1], q - i);
}

// ---- boiled steel in the open
struct Birth {  // of gas: the heat with which it got out, MJ/kg; how dense it was there, kg/m3; how long ago, s; and the heat it still has, MJ/kg
  float heat, rho, age, left;
};
// From what it holds now: some of its heat has become motion since (e MJ/kg, p MPa, u km/s), and it has thinned out. Gas at the front also has motion that
// the gas behind has given it: what counts is no more than the most heat it ever had (most). away: km from the hull
HD Birth birthOf(const Looks& k, float e, float p, float rho, float u, float most, float away) {
  const float wide = 1 + fmaxf(away, 0) / k.body;
  return {fminf((e + p / rho + .5f * u * u) * .8f, fmaxf(most, e)), clampf(rho * wide * wide, 1e-3f, 400), fmaxf(away / fmaxf(u, .05f), .3f), e};
}
constexpr float CLEAR = 8.5f;  // MJ/kg that vapour holds when it gets too cold to shine. It pays for its light down to here and no further (scene.h: kFade),
                               // so it must be dark by then, or it would shine for ever
// What is left of the heat of vapour when it has thinned out from one density to another (kg/m3) and has shone none away: what it holds above 5 MJ/kg
// falls to .57 from 10 to 1 kg/m3 and to .73 for every further power of ten below .001. From the state of boiling iron: right within a twentieth or so
constexpr float STAYS = 5;
HD float falls(float rho) {  // log10 of that part of its heat, but for a constant
  const float l = log10f(fmaxf(rho, 1e-12f)), m = fmaxf(l + 3.5f, 0);
  return .135f * l + .01375f * m * m;
}
HD float fallsAt(float f) {  // kg/m3 at which it is that much
  const float m = f > -.4725f ? (sqrtf(.018225f + .055f * (f + .4725f)) - .135f) / .0275f : (f + .4725f) / .135f;
  return powf(10, m - 3.5f);
}
HD float keeps(float from, float to) { return powf(10, falls(to) - falls(from)); }  // the share of that part of its heat that is left
HD float thinned(float heat, float from, float to) { return heat > STAYS ? STAYS + (heat - STAYS) * keeps(from, to) : heat; }
HD float whitens(const Looks& k, float rho) { return k.limit * (10.5f + 3 * powf(rho, .37f)); }  // MJ/kg
// How white hot (1) or dark (0) it looks: hot gas ends once it has shone its heat away
HD float whiteness(const Looks& k, const Birth& b) { return smooth(.85f, 1.25f, b.heat / whitens(k, b.rho)) * smooth(CLEAR, CLEAR + 6, b.left); }
HD float seems(const Looks& k, const Birth& b, float now) {  // K: how hot its outside seems while it is white; now: kg/m3
  const float x = b.heat / whitens(k, b.rho), big = fmaxf(b.heat * .001f, 1),
              hot = 2750 * powf(b.heat * .01f / big, .55f) * powf(big, .35f) * powf(fmaxf(b.rho, 1) * .1f, -.13f) * powf(b.age, -.14f),
              level = 5300 * fminf(1, powf(x * .4545f, .6f)) * (x < 2.2f ? powf(b.age, -.05f) : 1.f);
  return fminf(fmaxf(hot, level), patch(k.steel.T, Steel::NR, rowOf(now), colOf(b.left)).v);  // no hotter than it still is
}
HD float spends(float seems) { return 5.67e-14f * powf(.9f * seems, 4); }  // MW that leave a m2 of it with all its light, visible or not
HD float boiled(float heat) { return clampf((heat - 1.3f) / 7.2f, 0, 1); }  // share that was gas when it got out; the rest was spray
// Plasma at a million degrees (2e32 J) holds ten million times the heat of other white hot gas, and needs some tenths of a second to shine it away: before that (1) it
// is as hot as it came out, however thin
HD float youngIn(const Looks& k) { return k.lone * (1 - smooth(.03f, .3f, k.t)); }
// m2 covered by a kg of white hot gas (kg/m3, K). From the lines of iron; the thinnest gas has too few atoms that meet, and lets more through. Young plasma has hardly any
// lines that the eye would see: light is stopped there by free electrons that pass close by a nucleus, the more of them the denser it is, and at least they turn it round.
// (Kramers' law for iron that has lost some 14 electrons. The hotter it is, the more it has lost, so that its heat makes little difference)
HD float whiteStops(const Looks& k, float rho, float T) {
  const float lines = (4 * rho / (rho + 5e-6f) + 250 * powf(rho, .6f)) * exp2f(.004f * (fminf(T, 5000) - 5000)), electrons = .012f + 7700 * rho;
  return lines + (electrons - lines) * youngIn(k);
}
// And of gas that has cooled but is still vapour: that is nearly clear
HD float vapourStops(float rho) { return fminf(.01f + 20 * rho, 50.f); }

// ---- smoke and spray: boiled steel that is not hot enough for that, or no longer
// Vapour turns to drops once it has thinned out enough. The denser it is then, and the slower it goes on thinning out, the bigger they get, from soot to
// coarse sand (drops.h: fog), and the less light a kg of them stops. Inside it goes on turning to drops for a long time, which keeps it at some 2000 K.
// That heat has to get out through what has cooled in front:
//   - a veil of the finest smoke, from the thin outer edge of all gas that bursts into empty space. It makes the light some 25 times weaker, so that the
//     cloud looks dark within a second or two; after some minutes it has thinned out itself (two layer models agree on both: not part of this package);
//   - the outer layers of the coarse smoke, which grow with the root of time: in a cloud that widens evenly they weigh
//     sqrt(2/5 * 4/3 sigma T^4 / covers * time / heat) on every m2. So once the veil is gone the cloud glows again, dimmer and dimmer
// Lone: what has been plasma and is far too thin by then never does that, for its atoms hardly meet any more (2e32 J, after two seconds). It stays clear. For a long time
// they go on catching their electrons again, and that glows: not in all colours but in the lines of iron, from violet to green, like the gas that a supernova throws out.
// Like there a kg of it covers a hundredth of a m2 or so, all lines together, and it gets colder only slowly: the electrons bring some 40 MJ/kg, and in a minute it
// shines away no more than that. So only where drops would get ten times as large as the smallest that lasts there is time for them before all is too thin
constexpr float NUCLEUS = .003f;                                                        // micrometres: no drop smaller than this lasts
HD float afterglow(float rho) { return clampf(4500 * powf(rho / 1.1e-6f, .09f), 2000, 6000); }  // K
// White hot gas that one can see through for kilometres (a tenth of the way it has come) sends out all of its heat within some hundredths of a second, 10 MJ/kg at
// 4 * 3 m2/kg * 2.3e7 W/m2: so by now it is dark. The calculation, whose cells are far wider than the edge of the cloud, would let it flash up here and there.
// Only what never turns to drops goes on glowing in those lines. stops: 1/km, of white hot gas; r: km from the middle; around: 1/km that is stopped in its
// neighbourhood: a lump as small as a cell of the calculation, all alone in what one can see through, has nothing to keep its heat in
struct Clear {
  float hot, lines;  // 1/km that it stops, as white hot gas and in lines
};
// Which share of what never turns to drops one sees all through, later on. stops: 1/km, whatever it is; r: km from the middle
HD float seesInto(const Looks& k, float stops, float r) { return (k.lone - youngIn(k)) * (1 - smooth(.1f, 1, stops * .1f * r)); }
HD Clear clearing(const Looks& k, float stops, float rho, float r, float around = 1e9f) {  // rho: kg/m3
  const float shut = fmaxf(youngIn(k), smooth(.1f, 1, fminf(stops, 4 * around) * .1f * r));
  return {stops * shut, k.lone * (1 - shut) * 1000 * rho * vapourStops(rho)};
}
HD float loneIn(double E, double mass) { return smooth(3.7f, 5.5f, log10f(float(E / mass * 1e-6))); }  // J, kg; from 5e3 to 3e5 MJ/kg
constexpr float DEW = 8.2f, VEIL = 25, CLEARS = 300;  // MJ/kg that vapour holds when it begins to turn to drops; how much weaker; s after which it is half gone
struct Dull {
  float covers;  // m2 that a kg of the smoke covers
  float seems;   // K: how hot the outside of the smoke and the spray seems
};
HD Dull dullOf(const Looks& k, const Birth& b, float now) {  // now: kg/m3
  // how dense it was when it turned to drops, and when that was, s after it got out
  const float rho = b.left > STAYS + .01f ? clampf(fallsAt(falls(now) + log10f((DEW - STAYS) / (b.left - STAYS))), fminf(now, b.rho), b.rho) : b.rho,
              since = fmaxf(b.age * powf(fminf(now / rho, 1), .36f), .03f),
              drop = k.grains / (1 / (19 * sqrtf(since)) + 1 / (1300 * rho * powf(since, .9f)));  // micrometres
  // plasma does not get colder because it thins out but by shining: so its drops, if any, begin as thin as it is now, and that is how large they would get
  const float lone = k.lone * smooth(30 * NUCLEUS, 10 * NUCLEUS, 1300 * now * powf(b.age, .9f)),  // share that never will turn to drops;
              drops = smooth(DEW + .6f, DEW - .3f, b.left) * (1 - lone);                         // and that has by now
  Dull d;
  d.covers = fminf(110 / drop, 1000) * drops + vapourStops(now) * (1 - drops);  // the finest covers 700 to 1700 (fire.h)
  const float gas = boiled(b.heat), covers = gas * d.covers + (1 - gas) * k.spray,
              inside = fminf(clampf(2000 * powf(now / 1.2e-4f, .05f), 1000, 3200), 300 + 1150 * b.left),  // K: where vapour turns to drops, or cooler if all has
              cooled = b.age - since * powf(fminf(since / b.age, 1), 4), holds = fmaxf(b.left - 1, .3f),  // s; MJ/kg that it can still give off
              layers = .75f * sqrtf(3.02e-14f * powf(inside, 4) * covers * fmaxf(cooled, 0) / holds),
              veil = VEIL * smooth(0, .1f, gas) * powf(b.age, .15f) / (1 + powf(b.age / CLEARS, 3));
  d.seems = inside * fminf(1.17f * powf(1 + layers + veil, -.25f), 1);  // one sees a little way into them, and what is visible comes from the hottest
  d.seems += (afterglow(now) - d.seems) * lone;
  return d;
}
HD float glows(float seems) { return 5.67e-14f * powf(seems / 1.17f, 4); }  // MW that leave a m2 of it, visible or not

// ---- what the light of the hot gas does to what floats in it. lux: that light
// Frozen air next to fire. How hot is what sends out this light, by its colour, K; and how much heat comes with it, W/m2: the redder, the more of it nobody sees
// (at 5000 K 80 lm go with every W, at 1800 K not even one)
HD float colourOf(float3 light) {
  const float x = clampf(light.y / fmaxf(light.x, 1e-20f), 0, 1.3f);
  return 800 + x * (4800 + 900 * x * x);
}
HD float heatOf(float3 light) {
  const float T = colourOf(light);
  return lum(light) * 5.67e-8f * powf(T, 4) * (expf(24800 / T) - 1) / (3.1415927f * 1.3e11f);
}
// Share of the heat from something at T that grains of ice a micrometre across take up: only what lies beyond 2.7 micrometres
HD float iceTakes(float T) { return fminf(.14f * powf(1800 / T, 2.1f), 1); }
HD float iceHeat(float3 light) { return lum(light) > 0 ? heatOf(light) * iceTakes(colourOf(light)) : 0; }
// Share of it that is left when it has taken up so many W/m2 for so many s: after 1700 J/m2 a grain is gone
HD float iceLeft(float heat, float age) { return expf(-heat * age / 1700); }
// Dense smoke looks darker than it is inside. What can be seen of it is a skin that weighs a few grams per m2, and it cools within thousandths of a second; then
// the glow from below has to get through it. Where eddies bring up fresh gas every .02 s it is at .72 of the heat inside (T_skin = T (1 + .75 tau)^-1/4, tau = 4)
constexpr float SKIN = .72f, SKIN_SHOWS = .83f;  // and as bright as something at .83 of it: the few places that have just been torn open count for most
// 1/km that a cell with so much of what can be smoke (1000 kg/m3) stops, `haze` if left alone. Light of more than 3.5e7 lux turns drops back to vapour
// (2000 K), and the brighter it is, the fewer can last; but only as many go as it has had the time to heat: it takes 6 MJ/kg, and it has shone for a third of the
// time so far. wide: km, of the cell
HD float tooBright(float lux) {  // the share of them that cannot last
  const float x = lux / 3.5e7f, q = x * x + powf(x / 2.2f, 4);
  return q / (1 + q);
}
HD float smokeStops(const Looks& k, float haze, float smoke, float lux, float wide) {
  const float heat = 6.2e-10f * lux * k.t / (fmaxf(smoke, 1e-9f) * wide), gone = tooBright(lux) * (1 - expf(-heat * (1 + heat * heat)));  // heat: so many times as much as all of it takes
  return haze * (1 - gone) + smoke * vapourStops(smoke * .001f) * gone;
}
// The outside of dense smoke in such light turns to vapour within hundredths of a second, and that gets as hot as what shines on it: it hands back nearly all of the light, like the wall
// of a furnace. What it keeps is the heat that goes on into it: with 20 m2/kg, 12 MJ/kg and 3e7 W/m2 it soaks up 1.9 kg/m2 in 5 s, and that is a tenth or so. cd/m2, for so many lux
constexpr float FURNACE = .87f;
HD float furnace(float lux) { return FURNACE * tooBright(lux) * lux / 3.1415927f; }
// K: the skin of thick steel in light: it takes some seconds until it has soaked up enough; boiling holds it at 3200 K
HD float scorched(const Looks& k, float lux) {
  const float heat = .75f * lux * k.dear;  // W/m2
  return fminf(300 + 2.1e-4f * heat, fminf(powf(heat / 5.67e-8f, .25f), 3200));
}
HD float heated(const Looks& k, float lux) { return 1.2f * powf(lux * k.dear / (4 * 5.67e-8f), .25f); }  // K: how hot dark matter gets in it
// The light of plasma is another matter: with it comes ten thousand times as much heat as one can see. Steel that so many W/m2 fall on boils after 1.65e15 / heat^2 s: here within
// millionths of a second. The vapour in front of it soaks up all that follows and turns to plasma as well, until it gives back what it gets. So all that such a blast shines on
// is ablaze before anything of the blast itself has got there. K: how hot that seems; 0: the light is not that strong
HD float ablaze(const Looks& k, float lux) {
  const float heat = lux * k.dear, soaks = heat * sqrtf(.1f * k.t) / 4e7f;  // so many times as much as it takes, if it has shone for a tenth of the time so far
  return soaks > 4 ? powf(FURNACE * heat / 5.67e-8f, .25f) * smooth(4, 40, soaks) : 0;
}
