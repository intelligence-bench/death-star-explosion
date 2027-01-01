// film.cu - runs the explosion and draws it as the camera sees it (film.h), picture by picture, as light that has yet to be developed (print.cu).
//   film [NAME=VALUE ...] camera=FILE hull=FOLDER out=FOLDER FIRST-LAST
// FILE has a line for each picture: its number, the time in the film, s; the time since the reactor went, s; then where the camera stands (km from the middle of the
// station), its right, up and ahead, and half the height of the picture one km ahead. (scene.py writes it.)
// out/l_<picture>.half: width, height (two ints), then for every pixel red, green, blue (1 = 44333 cd/m2) and how much of the sky is open (below 0: none, and which part
// of the light is not the hull's), as 16 bit floats.
// A picture that is there already is not drawn again. The explosion itself is calculated from the beginning every time: each moment follows from the one before.
// NAME: the settings of the calculation (burst.h; bits=400: millions of bits that the picture is made of) and of how it looks (scenery.h); samples= (rays for each pixel),
// slices= (cells behind each other: Wedge)
#include <algorithm>
#include <deque>
#include <map>
#include <unistd.h>
#include "film.h"

struct Moment {
  double film = 0, t = 0;  // s: in the film; after the reactor went
  CamPose c = {};
};
static std::map<int, Moment> readCamera(const std::string& name) {
  std::map<int, Moment> all;
  FILE* f = fopen(name.c_str(), "r");
  int k;
  Moment m;
  CamPose& c = m.c;
  while (f && fscanf(f, "%d %lf %lf %f %f %f %f %f %f %f %f %f %f %f %f %f", &k, &m.film, &m.t, &c.p.x, &c.p.y, &c.p.z, &c.r.x, &c.r.y, &c.r.z, &c.u.x, &c.u.y, &c.u.z,
                  &c.f.x, &c.f.y, &c.f.z, &c.tanv) == 16)
    all[k] = m;
  if (f) fclose(f);
  return all;
}

// A field in the card's texture memory, that kernels write and look up
struct Texture {
  cudaArray_t array = nullptr;
  cudaTextureObject_t look = 0;
  cudaSurfaceObject_t write = 0;
  int n = 0;
  // endless: it repeats itself, and places in it are counted from 0 to 1; otherwise in cells
  void make(int cells, bool endless = false, cudaChannelFormatDesc format = cudaCreateChannelDesc(16, 16, 16, 16, cudaChannelFormatKindFloat)) {
    n = cells;
    ok(cudaMalloc3DArray(&array, &format, make_cudaExtent(n, n, n), cudaArraySurfaceLoadStore));
    cudaResourceDesc from = {};
    from.resType = cudaResourceTypeArray, from.res.array.array = array;
    cudaTextureDesc how = {};
    how.addressMode[0] = how.addressMode[1] = how.addressMode[2] = endless ? cudaAddressModeWrap : cudaAddressModeClamp;
    how.filterMode = cudaFilterModeLinear, how.readMode = cudaReadModeElementType, how.normalizedCoords = endless;
    ok(cudaCreateTextureObject(&look, &from, &how, nullptr)), ok(cudaCreateSurfaceObject(&write, &from));
  }
};
// Four fields of smooth random numbers (grainAt)
__global__ void kGrain(cudaSurfaceObject_t out) {
  const int i = blockIdx.x * blockDim.x + threadIdx.x, x = i % GRAIN, y = i / GRAIN % GRAIN, z = i / GRAIN / GRAIN;
  if (z >= GRAIN) return;
  constexpr int STEPS = GRAIN / GRAIN_EACH;
  const float3 p = f3(x + .5f, y + .5f, z + .5f) / float(GRAIN_EACH), c = f3(floorf(p.x), floorf(p.y), floorf(p.z)), f = p - c;
  const auto ease = [](float q) { return q * q * q * (10 + q * (6 * q - 15)); };
  float v[4] = {0, 0, 0, 0};
  for (int k = 0; k < 8; k++) {
    const int o[3] = {k & 1, k >> 1 & 1, k >> 2};
    const uint32_t h = hash3((int(c.x) + o[0]) % STEPS, (int(c.y) + o[1]) % STEPS, (int(c.z) + o[2]) % STEPS);
    const float3 to = f - f3(float(o[0]), float(o[1]), float(o[2]));
    const float w = (o[0] ? ease(f.x) : 1 - ease(f.x)) * (o[1] ? ease(f.y) : 1 - ease(f.y)) * (o[2] ? ease(f.z) : 1 - ease(f.z));
    for (int n = 0; n < 4; n++) v[n] += w * 1.9f * dot(to, sph(u01(h * (8u * n + 3) + n), u01(h * (8u * n + 5) + 7 * n)));
  }
  put(out, x, y, z, make_float4(v[0], v[1], v[2], v[3]));
}
__global__ void kWhirl(cudaTextureObject_t grain, cudaSurfaceObject_t out) {  // see whirlAt: the curl of three of them
  const int i = blockIdx.x * blockDim.x + threadIdx.x, x = i % GRAIN, y = i / GRAIN % GRAIN, z = i / GRAIN / GRAIN;
  if (z >= GRAIN) return;
  constexpr float STEP = 1.f / GRAIN_EACH, MEAN = 1.95f;
  const float3 p = f3(x + .5f, y + .5f, z + .5f) * STEP;
  const auto along = [&](float3 a) { return (whirlAt(grain, p + a * STEP) - whirlAt(grain, p - a * STEP)) * (.5f / (STEP * MEAN)); };
  const float3 a = along(f3(1, 0, 0)), b = along(f3(0, 1, 0)), c = along(f3(0, 0, 1));
  put(out, x, y, z, make_float4(b.z - c.y, c.x - a.z, a.y - b.x, 0));
}

struct Film {
  Scene& scene;
  Burst& b;
  HullAtlasFiles hull;
  Texture grid[LEVELS], away, grain, whirl;
  Texture harsh, glow, glowAway, last, beside;  // harsh: grid[0] before it is softened; for the others see Veil
  Skin skin;
  Relief relief;
  Shed even;                     // see kGraze
  Shed shed, warm, single;  // see Scenery; and as every place has found it, not yet shared out between neighbours
  struct Then {  // the light on the hull in an earlier picture
    double t;    // s
    Shed shed;
  };
  std::deque<Then> past;
  std::vector<Shed> spare;                   // room for more of them
  static constexpr double SEEN = 2e-4;       // s: only if the pictures lie closer together than that does one see light get to the hull
  Wedge wedge = {};
  float3* coarse[2];  // see kReach
  std::vector<float4> card;
  float4* sum;
  float* outsides;  // see kFilm
  int w, h, samples;
  float brightest = 0;  // cd/m2, of all cells
  double drawn = -1e9;  // the last picture: s after the reactor went; of its light Veil::unit and where the cells were, how far all had flown (Looks::swollen), and all its light
  float lastUnit = 1, lastSwollen = 1;
  Cube then = {};
  Scenery lit;

  Film(Scene& s, const std::string& atlas, int samples, int slices) : scene(s), b(s.b), w(int(s.show.w)), h(int(s.show.h)), samples(samples) {
    for (int l = 0; l < LEVELS; l++) grid[l].make(b.s.G >> l);
    harsh.make(b.s.G), away.make(s.v.far.n), glow.make(b.s.G / APART), glowAway.make(s.v.rough.n), last.make(b.s.G >> LAST), beside.make(b.s.G >> LAST), grain.make(GRAIN, true), whirl.make(GRAIN, true);
    RUN(GRAIN * GRAIN * GRAIN, kGrain, grain.write), RUN(GRAIN * GRAIN * GRAIN, kWhirl, grain.look, whirl.write);
    skin = {reserve<float4>(WAY_U * WAY_V), reserve<float4>(TORN_U * TORN_V), reserve<float4>(HARM_U * HARM_V), reserve<float2>(FRONT_U * FRONT_V), 0, 0};
    relief = {reserve<float4>(size_t(LAYERS) * RELIEF_U * RELIEF_V), reserve<float2>(talls()), 0, 0};
    for (Shed* s : {&shed, &warm, &single, &even}) *s = {reserve<float4>(SHED_U * SHED_V), reserve<float4>(SHED_U * SHED_V)};
    wedge.w = w, wedge.h = h, wedge.d = slices, wedge.front = slices * 3 / 8 / 8 * 8, sum = reserve<float4>(size_t(w) * h), outsides = reserve<float>(size_t(w) * h);
    for (int l = 0; l < SIZES; l++) wedge.cell[l] = reserve<float4>(wedge.cells(l));
    for (float** f : {&wedge.nooks, &wedge.folds, &wedge.creases}) *f = reserve<float>(wedge.cells(NOOKS));
    for (float2*& f : wedge.wanders) f = reserve<float2>(wedge.cells(NOOKS));
    wedge.odd = reserve<unsigned>(1), wedge.reach = reserve<Reach>(size_t(w) * h), b.bits.away = reserve<Count>(fars());
    for (float3*& c : coarse) c = reserve<float3>(size_t(sideAt(w, 3)) * sideAt(h, 3));
    if (!hull.load(atlas)) exit(1);
  }
  static size_t talls() { return RELIEF_U / TALL * (RELIEF_V / TALL); }
  size_t fars() const { return size_t(scene.v.far.n) * scene.v.far.n * scene.v.far.n; }
  // What the gas holds, as light, in all sizes of cells; round: see `cooked`. From the first to the last what stops light stays the same, so it can be asked for that meanwhile
  void cook(const Scenery& e, int round) {
    RUN(b.lines(), kCook, scene.v, scene.k, e.veil, skin, round, harsh.write);
    RUN(fars(), kCookAway, scene.v, scene.k, e.veil, skin, round, away.write);
    RUN(b.lines(), kSoften, harsh.look, grid[0].write, b.s.G);
    for (int l = 1; l < LEVELS; l++) RUN(size_t(grid[l].n) * grid[l].n * grid[l].n, kCoarser, grid[l - 1].look, grid[l].write, grid[l].n);
  }
  // Where the light is by now; each: s from one picture to the next. Two cameras may look at the same moment: it is as bright for the one as for the other, and only
  // the lamps of the station go by the time in the film
  const Scenery& scenery(double film, double each) {
    if (b.t != drawn) lit = lightUp(each), drawn = b.t, lastUnit = lit.veil.unit, lastSwollen = lit.k.swollen, then = lit.veil.fine;
    lit.lamps = float(film - POWER_FAILS);
    return lit;
  }
  Scenery lightUp(double each) {
    std::vector<float4> light(scene.roughs());
    float most = 1e4f, ends = bp::RK;
    for (const float4* from : {scene.v.white, scene.v.dull}) {
      fetch(light.data(), from, light.size());
      for (size_t i = 0; i < light.size(); i++) {
        const float q = fmaxf(light[i].x, fmaxf(light[i].y, light[i].z));
        if (q <= 0) continue;
        const float3 p = middleOf(scene.v.rough, int(i));
        most = fmaxf(most, q), ends = fmaxf(ends, length(p) + 1.5f * widthAt(scene.v.rough, p));
      }
    }
    brightest = most;
    const float pace = float(scene.pace());
    skin.t = skin.closes = scene.k.t, skin.pace = pace, skin.gives = 1 - scene.k.lone, send(skin.bent, scene.bent.data(), scene.bent.size());
    RUN(TORN_U * TORN_V, kTorn, scene.v, skin, grain.look), RUN(HARM_U * HARM_V, kHarm, scene.v, skin);
    float oldest = 0;
    for (const float4& q : scene.bent) oldest = fmaxf(oldest, float(b.t) - q.x);
    const Air air = scene.air();
    skin.highest = air.fast * oldest, skin.shut = oldest <= 0;
    if (skin.highest > 0) RUN(FRONT_U * FRONT_V, kFront, scene.v, skin, air.fast, float(b.t), oldest);
    else clear(skin.front, FRONT_U * FRONT_V);
    Scenery e = {scene.v, scene.k, {}, shed, warm, hull.atlas, skin, relief, air, 0};
    // the largest number that the textures can hold is 65504, and no cell stops more than DEEPEST / cell
    e.veil.unit = 6e4f / (3 * most * DEEPEST / scene.v.fine.cell), e.veil.unitGlow = 6e4f / (3 * most * 4), e.veil.fine = scene.v.fine, e.veil.far = scene.v.far, e.veil.seam = seam(scene.v), e.veil.t = scene.k.t, e.veil.pace = pace;
    for (int l = 0; l < LEVELS; l++) e.veil.grid[l] = grid[l].look;
    e.veil.away = away.look, e.veil.glow = glow.look, e.veil.glowAway = glowAway.look, e.veil.grain = grain.look, e.veil.whirl = whirl.look;
    e.veil.beside = beside.look, e.veil.last = last.look, e.veil.lastUnit = lastUnit, e.veil.then = then, e.veil.shrinks = lastSwollen / e.k.swollen, e.veil.grows = float(exp(std::min({(b.t - drawn) * b.s.flies() / SUDDEN, each > 0 && each * b.s.flies() < FOLLOWED ? STEEPEST * (b.t - drawn) / each : 60., 60.})));
    e.veil.frees = FREES * youngIn(scene.k), e.veil.ends = ends;
    const auto onHull = [&](const Shed& to) { RUN(SHED_U * SHED_V, kShed, scene.v, e.veil, skin, single), RUN(SHED_U * SHED_V, kShare, single, to); };
    const auto gather = [&](bool far, const Texture& to) { RUN(size_t(to.n) * to.n * to.n, kGather, scene.v, e.veil, skin, far, to.n, to.write); };
    cook(e, 0), onHull(warm);
    cook(e, 1), gather(false, glow), gather(true, glowAway);
    RUN(size_t(beside.n) * beside.n * beside.n, kCoarser, grid[LAST - 1].look, beside.write, beside.n);
    cook(e, 2);
    if (each > 0 && each < SEEN) arrive([&](const Shed& to) { onHull(to); });
    else if (past.clear(), scene.show.gentle > 0) onHull(even), RUN(SHED_U * SHED_V, kGraze, even, shed);
    else onHull(shed);
    e.gentle = float(scene.show.gentle);
    RUN(size_t(last.n) * last.n * last.n, kCoarser, grid[LAST - 1].look, last.write, last.n);
    return e;
  }
  // The light on the hull with its own travel time; onHull: works out what it would be without
  template <class OnHull> void arrive(OnHull onHull) {
    const double ALL = 4 * bp::RK / LIGHT;  // s: after that it has got everywhere
    while (!past.empty() && (int(past.size()) >= Past::MOST || past.front().t < b.t - ALL)) spare.push_back(past.front().shed), past.pop_front();
    if (spare.empty()) spare.push_back({reserve<float4>(SHED_U * SHED_V), reserve<float4>(SHED_U * SHED_V)});
    past.push_back({b.t, spare.back()}), spare.pop_back(), onHull(past.back().shed);
    Past all = {};
    for (const Then& q : past) all.shed[all.many] = q.shed, all.ago[all.many++] = float(b.t - q.t);
    RUN(SHED_U * SHED_V, kArrives, all, shed);
  }
  // km from the middle: so far out nearly all has come that one can see
  float reach(const Scenery& e) const {
    unsigned* shell = reserve<unsigned>(FAR_SHELLS);
    std::vector<unsigned> many(FAR_SHELLS);
    const auto furthest = [&](double without) {  // out of all of it so much may lie beyond
      fetch(many.data(), shell, many.size());
      double all = 0, sum = 0;
      for (unsigned n : many) all += n;
      int r = FAR_SHELLS - 1;
      while (r > int((bp::RK + 5) / shellIn(scene.v)) && (sum += many[r]) <= without * all) r--;
      return r;
    };
    RUN(b.bits.many, kShells, scene.v, b.bits, shell);
    const int bits = furthest(1e-5);
    clear(shell, FAR_SHELLS), RUN(b.lines() * b.s.G / 8, kShellsOf, scene.v, e.veil, shell);
    const int r = std::max(bits, furthest(0));
    release(shell);
    return 1.04f * shellIn(scene.v) * r + 6;
  }
  // The loose pieces of the hull, as the shutter closes: also those that break off while it is open, or there would be a hole in their place for one picture. pixel: km that one is wide there
  void layPieces(Scenery& e, float pixel) {
    std::vector<float2> tall(talls());
    Scenery last = e;
    last.k.t = last.skin.t = e.skin.closes;
    RUN(size_t(LAYERS) * RELIEF_U * RELIEF_V, kRelief, last, pixel), RUN(tall.size(), kTall, relief);
    fetch(tall.data(), relief.tall, tall.size());
    e.relief.lowest = 1e9f, e.relief.highest = 0;
    for (const float2& q : tall)
      if (q.x > 0) e.relief.highest = fmaxf(e.relief.highest, q.x), e.relief.lowest = fminf(e.relief.lowest, q.y);
  }
  // Everything that floats, as the camera sees it: strewn into the wedge, lit, and added up from front to back
  void strew(const Scenery& e, const CamPose& from, const CamPose& to, double lasts) {
    const float far = reach(e), out = length((from.p + to.p) * .5f);
    const int W = sideAt(w, 3), H = sideAt(h, 3);
    wedge.from = from, wedge.to = to, wedge.lasts = float(lasts), wedge.first = 1.5f * pixelIn(wedge, fmaxf(out - bp::RK, 20));
    // so many cells have to reach from what is dense to the furthest matter
    float low = 1e-5f, high = .2f;
    for (int i = 0; i < 40; i++) (wedge.first * grown(wedge.grows, float(wedge.d - wedge.front)) < 2.1f * far ? low : high) = wedge.grows = .5f * (low + high);
    RUN(size_t(W) * H, kReach, e, wedge, far, coarse[0]);
    RUN(size_t(W) * H, kReachMost, coarse[0], coarse[1], W, H), RUN(size_t(W) * H, kReachSoft, coarse[1], coarse[0], W, H);
    RUN(size_t(w) * h, kReachAll, wedge, coarse[0], W, H);
    b.countBits(), clear(b.bits.away, fars()), RUN(b.bits.many, kCountAway, scene.v, b.bits);
    for (int l = 0; l < SIZES; l++) clear(wedge.cell[l], wedge.cells(l));
    RUN(b.bits.many, kStrew, e, b.bits, wedge);
    RUN(wedge.cells(1), kFill, e, b.bits, wedge, 1);
    for (int l = SIZES - 2; l >= 0; l--) RUN(wedge.cells(l), kSpread, wedge, l);
    RUN(wedge.cells(0), kSharpen, wedge), RUN(wedge.cells(1), kGroup, wedge, 0), RUN(wedge.cells(2), kGroup, wedge, 1);
    RUN(wedge.cells(NOOKS), kFolds, wedge, 0, wedge.creases), RUN(wedge.cells(NOOKS), kFolds, wedge, e.k.white.nook, wedge.nooks), RUN(wedge.cells(NOOKS), kFolds, wedge, e.k.white.fold, wedge.folds);
    if (const float wanders = youngIn(e.k) > 0 ? e.k.white.wanders * e.k.swollen : 0; wanders > 0)
      for (int axis = 0; axis < 3; axis++) RUN(wedge.cells(NOOKS), kWanders, wedge, axis, wanders);
    unsigned odd = 0;
    clear(wedge.odd, 1), RUN(size_t(w) * h, kShine, e, wedge), RUN(size_t(w) * h, kThrough, wedge), fetch(&odd, wedge.odd, 1);
    if (odd) fprintf(stderr, "%u cells of the picture at %.6f s came out as no number\n", odd, double(e.k.t));
  }
  // Everything that a picture is made of; from, to: as the shutter opens and closes, `lasts` s later
  void setUp(Scenery& e, const CamPose& from, const CamPose& to, double lasts) {
    e.skin.closes = e.k.t + .5f * float(lasts);
    layPieces(e, 2 * from.tanv / h * fmaxf(length(from.p) - bp::RK, 1));
    strew(e, from, to, lasts);
  }
  // came: for so much of that time the light of this picture has been there, and before that it was as in the last one
  void draw(Scenery e, const CamPose& from, const CamPose& to, double lasts, const std::string& name, float came = 1) {
    setUp(e, from, to, lasts * came);
    constexpr int EACH = 4;  // samples at a time
    const float wide = bp::RK * h / (length(from.p) * from.tanv);  // points of the picture that the station is wide: chance would decide how bright it is, if it were hardly one
    const int rays = e.k.t <= 0 && wide < 4 ? 8 * samples : samples;
    for (int n = 0; n < rays; n += EACH) RUN(size_t(w) * h, kFilm, e, wedge, n, std::min(EACH, rays - n), sum, outsides);
    const std::vector<float4> was = came < 1 ? card : std::vector<float4>();
    card.resize(size_t(w) * h), fetch(card.data(), sum, card.size());
    std::vector<float> hull(card.size());
    fetch(hull.data(), outsides, hull.size());
    for (size_t i = 0; i < card.size(); i++) {  // how much of the sky is open; or below 0, where there is none, or fire outshines it, which part of the light is not that of the hull's outside
      const float all = lum(f3(card[i].x, card[i].y, card[i].z)), fire = all > 0 ? 1 - hull[i] / all : 0;
      card[i].w = card[i].w > .003f * rays && fire * all < rays * FILM_LIGHT ? card[i].w / rays : -fire;
    }
    for (size_t i = 0; i < was.size(); i++) card[i] = was[i] * (1 - came) + card[i] * came;
    std::vector<unsigned short> bits(4 * card.size());
    for (size_t i = 0; i < card.size(); i++) {
      const float light = 1 / (rays * FILM_LIGHT);
      const float q[4] = {card[i].x * light, card[i].y * light, card[i].z * light, card[i].w};
      // the brightest gas is 1e6 times as bright as the hull: far too much for 16 bits, so numbers above 1 are kept as their root (print.cu undoes it)
      for (int c = 0; c < 4; c++) bits[4 * i + c] = __half_as_ushort(__float2half_rn(q[c] > 1 ? fminf(sqrtf(q[c]), 65504) : q[c]));
    }
    const std::string part = name + ".part";
    FILE* f = fopen(part.c_str(), "wb");
    if (!f || fwrite(&w, 4, 1, f) != 1 || fwrite(&h, 4, 1, f) != 1 || fwrite(bits.data(), 2, bits.size(), f) != bits.size()) fprintf(stderr, "cannot write %s\n", name.c_str()), exit(2);
    fclose(f), rename(part.c_str(), name.c_str());
  }
  static constexpr double POWER_FAILS = 54;  // s in the film: from then on the lamps go out, district by district (blackout.h)
};

static bool readFrames(const char* says, std::vector<int>& to) {  // FIRST-LAST/STEP, or a single one
  int from, last, step = 1;
  const int n = sscanf(says, "%d-%d/%d", &from, &last, &step);
  for (int k = from; n > 0 && k <= (n == 1 ? from : last); k += step) to.push_back(k);
  return n > 0;
}
int main(int argc, char** argv) {
  Burst b;
  Show show;
  show.w = 1920, show.h = 1080, show.far = 6000, show.cells = 320, show.sun = f3(24, -68, 0), show.settles = .1;
  b.s.bits = 400;
  std::string out, hull, camera;
  std::vector<int> frames;
  int samples = 16, slices = 192;
  for (int i = 1; i < argc; i++) {
    const std::string a = argv[i];
    const size_t q = a.find('=');
    const std::string name = a.substr(0, q), value = q == std::string::npos ? "" : a.substr(q + 1);
    if (value.empty()) {
      if (!readFrames(argv[i], frames)) return fprintf(stderr, "which frames are %s?\n", argv[i]), 1;
    } else if (name == "out") out = value;
    else if (name == "hull") hull = value;
    else if (name == "camera") camera = value;
    else if (name == "samples") samples = atoi(value.c_str());
    else if (name == "slices") slices = atoi(value.c_str());
    else if (!b.s.take(name, atof(value.c_str())) && !show.take(name, atof(value.c_str()))) return fprintf(stderr, "what is %s?\n", argv[i]), 1;
  }
  const std::map<int, Moment> path = readCamera(camera);
  if (out.empty() || frames.empty() || path.empty()) return fprintf(stderr, "say where to (out=FOLDER), which frames, and give the camera's path (camera=FILE)\n"), 1;
  for (const int k : frames)
    if (!path.count(k)) return fprintf(stderr, "no camera for frame %d\n", k), 1;
  std::stable_sort(frames.begin(), frames.end(), [&](int a, int c) { return path.at(a).t < path.at(c).t; });
  const double started = Burst::seconds();
  b.setup();
  Scene scene(b, show);
  scene.k.lux = f3(3.1f, 3.0f, 2.86f) * FILM_LIGHT;  // the film's sun
  Film film(scene, hull, samples, slices);
  fprintf(stderr, "ready after %.0f s\n", Burst::seconds() - started);
  double running = 0, lighting = 0, drawing = 0;
  for (size_t i = 0; i < frames.size(); i++) {
    const int k = frames[i];
    const Moment& now = path.at(k);
    const double t0 = Burst::seconds();
    if (now.t > b.t) scene.follow(now.t);
    const double t1 = Burst::seconds();
    // What has only just come out is as hot as it was inside, but its outermost layer cools within a few thousandths of a second: so it pays for its light first,
    // and from now on once for every picture, or one would see it flash
    scene.fade(), scene.layOut(), show.fades = 1e9;
    show.stretches = std::min(3 + 2 * (i + 1 < frames.size() && path.count(frames[i + 1]) ? path.at(frames[i + 1]).t - now.t : 0) * scene.pace(), 8.);  // more of them for a longer time
    const auto near = [&](int n) { return path.count(n) ? path.at(n) : now; };
    const double each = std::max(near(k + 1).t - now.t, now.t - near(k - 1).t);
    const Scenery e = film.scenery(now.film, each);
    finish();
    const double t2 = Burst::seconds();
    running += t1 - t0, lighting += t2 - t1;
    char name[40];
    snprintf(name, sizeof(name), "/l_%05d.half", k);
    if (access((out + name).c_str(), R_OK) == 0) continue;
    // it moves while the shutter is open, 1/60 s: 0.4 of the time from one frame to the next
    constexpr float OPEN = .4f;
    const auto between = [&](const CamPose& a, const CamPose& c) {
      constexpr float f = .5f * OPEN;
      return CamPose{lerp3(a.p, c.p, f), normalize(lerp3(a.r, c.r, f)), normalize(lerp3(a.u, c.u, f)), normalize(lerp3(a.f, c.f, f)), a.tanv + (c.tanv - a.tanv) * f};
    };
    const CamPose opens = between(now.c, near(k - 1).c), closes = between(now.c, near(k + 1).c);
    const double lasts = OPEN * std::max(near(k + 1).t - now.t, 0.);
    film.draw(e, opens, closes, lasts, out + name);
    drawing += Burst::seconds() - t2;
    if (i % 12 == 0 || i + 1 == frames.size()) {
      double all;
      const double used = inUse(all);
      printf("frame %d  film %.2f s  t %.3f s  cells %.3f km  parcels %.1f M  bits %.0f M  so far: running %.0f s, light %.0f s, drawing %.0f s  card %.1f of %.1f GB\n", k, now.film, b.t,
          b.cell, scene.many * 1e-6, b.bits.many * 1e-6, running, lighting, drawing, used, all);
      scene.tell(stdout), fflush(stdout);
    }
  }
}
