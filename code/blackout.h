// blackout.h - the station loses its power once the reactor is hit: district by district, and some live on for a while on their own
// batteries. The lamps hang on their parts and move with them, so the last ones drift away on pieces of the wreck
#pragma once
#include "dmath.h"

struct Outage {
  float fails, dies;  // seconds after the reactor goes: the district loses its power; what lives on batteries there goes out as well
};
constexpr float FLICKERS = .45f;   // for so long before it fails, s
constexpr float LAST_LAMP = 29.f;  // nothing is lit any more after this
constexpr float ON_BATTERY = .8f;  // how bright a lamp is then

// The fate of a lamp with or without a battery at the place n, seen from the station's middle; first: where the power fails first.
// Districts lie along the decks, like everything else on the station: bands of latitude, cut into lengths. Large ones hang on one line
// from the reactor each, and the blocks inside them follow one after another
HD Outage outageAt(float3 n, float3 first, bool battery) {
  auto district = [&](float high, float wide, uint32_t salt) {
    const float lat = asinf(clampf(n.z, -1, 1)) * 57.2958f, lon = atan2f(n.y, n.x) * 57.2958f;
    const float band = floorf(lat / high), across = wide / fmaxf(.2f, cosf((band + .5f) * high / 57.2958f));
    return hash3(int(band) + 99, int(floorf((lon + 360.f * u01(hash1(int(band) + salt))) / across)), salt);
  };
  const uint32_t large = district(11.f, 19.f, 7), block = district(2.8f, 5.5f, 23);
  const float away = acosf(clampf(dot(n, first), -1, 1)) / 3.14159f;  // 0..1
  Outage o;
  o.fails = .3f + 9.5f * away + 2.6f * (u01(large) - .4f) + .7f * u01(block);
  o.fails = fmaxf(o.fails, .6f);
  o.dies = o.fails;
  if (battery && u01(large * 3u + 1u) < .6f && u01(block * 3u + 1u) < .5f) {
    const float u = u01(block * 5u + 2u);
    o.dies += 1.5f + 13.f * u * sqrtf(u);
  }
  return o;
}
// How much of its light such a lamp gives, t seconds after the reactor goes
HD float lampPower(const Outage& o, float t) {
  const uint32_t mine = floatBits(o.fails);  // the lamps of a block flicker in step
  auto flicker = [&](float each, float low) { return u01(hash3(mine, uint32_t(t / each), 5)) < .45f ? low : 1.f; };
  if (t < o.fails - FLICKERS) return 1;
  if (t < o.fails) return flicker(.07f, .25f);
  if (t >= o.dies) return 0;
  const float left = smooth(0.f, 1.2f, o.dies - t);
  return ON_BATTERY * smooth(.1f, .5f, t - o.fails) * left * (left < 1 ? flicker(.09f, .3f) : 1.f);
}
