// scenery.h - the explosion together with what its light does: runs the one, follows the matter that leaves the grid, works out how the hot gas lights
// everything else, and hands all of that to whoever draws it: film.cu.
#pragma once
#include <algorithm>
#include "develop.h"
#include "scene.h"
#include "fire.h"

struct Stand {  // of a camera
  float lat, lon, km;  // from the middle of the station
  float backs, aims;   // km/s: with which it backs away; with which the point it looks at moves out of the middle and through the dish, along with the cloud
};
struct Show {
  double w = 960, h = 540, samples = 4;
  std::vector<Stand> view;
  float3 sun = f3(24, -68, 0);                       // latitude and longitude over which the sun stands
  double lens = 34;                                  // how much they see from top to bottom, degrees
  double fps = 0;                                    // pictures for every second; 0: only at the times given
  double notes = .1, share = .01;                    // s: how often matter that leaves the grid is noted down; or after that share of the time so far
  double fades = .06;                                // share of the time so far: how often hot gas pays for its light, and at least as many s apart as `notes`
  double far = 700, cells = 448, rough = 112;        // km: how far out it is followed; in how many cells a side, and in how many for the light
  double limit = 1, grains = 1, spray = .19, block = 0;  // looks.h; block 0: three times as wide as the pieces from inside
  double air = -1, ice = 2400;                       // scene.h: Air; -1: as in fire.h
  double raw = 0, cut = 110;                         // 1: see above; km, 0: no such picture
  double stretches = 30;                             // see Scene::pay: at most so many at a time
  White white;                                       // looks.h
  Stirs stirs;
  double gentle = 0;                                 // 1: without seams and blotches where fire lights the whole hull from one side (hullatlas.h: formShare; veil.h: kGraze)
  double settles = 0;                                // s: how long light takes to follow what sends it out, for films (at the film's energy; else as much faster or
                                                     // slower as everything goes there); 0: every picture has its own
  bool take(const std::string& name, double value) {
    const struct {
      const char* name;
      double* value;
    } knob[] = {{"w", &w}, {"h", &h}, {"samples", &samples}, {"lens", &lens}, {"fps", &fps}, {"notes", &notes}, {"share", &share}, {"fades", &fades},
        {"far", &far}, {"cells", &cells}, {"rough", &rough}, {"limit", &limit}, {"grains", &grains}, {"spray", &spray}, {"block", &block}, {"air", &air}, {"ice", &ice}, {"raw", &raw}, {"cut", &cut}, {"settles", &settles}, {"gentle", &gentle}, {"stretches", &stretches}};
    for (auto& k : knob)
      if (name == k.name) return *k.value = value, true;
    const struct {
      const char* name;
      float* value;
    } fine[] = {{"calmer", &white.calmer}, {"small", &white.small}, {"large", &white.large}, {"finest", &white.finest}, {"varies", &white.varies}, {"plasma", &white.plasma}, {"knit", &white.knit}, {"net", &white.net}, {"wanders", &white.wanders}, {"ever", &white.ever}, {"lit", &white.lit}, {"thin", &white.thin}, {"clouds", &white.clouds}, {"mixed", &white.mixed}, {"outside", &white.outside}, {"inside", &white.inside},
        {"broad", &white.broad}, {"fold", &white.fold}, {"nook", &white.nook}, {"nooks", &white.nooks}, {"rim", &white.rim}, {"round", &white.round}, {"gives", &white.gives},
        {"boils", &white.boils}, {"eddy", &white.eddy}, {"smaller", &white.smaller}, {"veins", &white.veins}, {"deeper", &white.deeper}, {"bends", &white.bends}, {"chance", &white.chance}, {"even", &white.even}, {"curls", &white.curls},
        {"rolls", &stirs.rolls}, {"runs", &stirs.runs}, {"fine", &stirs.fine}};
    for (auto& k : fine)
      if (name == k.name) return *k.value = float(value), true;
    return false;
  }
};

struct Scene {
  Burst& b;
  const Show& show;
  Views v = {};
  Looks k;
  Parcel* parcels = nullptr;             // what left the grid, on the card; how many, and for how many there is room
  size_t many = 0, room = 0;
  std::vector<float4> built, hull;       // the hull at the start (mass, distance), and as kSee wants it
  std::vector<float4> bent;              // when it cracked in every direction, s (1e9: not yet); by which share it is stretched because it bulges; how steeply it does, to the east and to the north
  std::vector<float3> middle;            // of the cells of v.rough as they are now, km
  std::vector<int> order;                // of those cells, so that neighbours in it are neighbours in space, too
  float4* got = nullptr;                 // see kSettle: the light at the time `settled`, s
  float3* came = nullptr;
  double settled = -1;
  struct Sends {
    double heat = 0, light = 0;           // W, visible or not, and lm
    float dear() const { return light > 0 ? fmaxf(float(heat / light), Looks().dear) : Looks().dear; }
  } sends, sent;                           // what all of the gas sends out now; and what has got to where it shines on by now (lightUp)
  float4* seen;                          // the hull as kHull sees it
  double* paid;                          // see kFade
  double noted = 0, faded = 0, lit = -1;  // s: until when all of that has been done; and when white hot gas first came out, -1: not yet
  float reach = 0;                         // km: of the cube where parcels start
  struct {
    double white = 0, dull = 0;            // visible or not, from white hot gas; and from smoke and spray
  } now, away;                             // W of light that get away now, going by how all that looks; J that have so far
  double power = 0;                        // W that white hot gas loses by shining, on other things too
  double shone = 0, owed = 0;              // J that it has paid for that with its heat so far; J not paid for yet
  double white = 0;                        // kg of gas that is white hot, inside the station or out

  Scene(Burst& burst, const Show& s) : b(burst), show(s) {
    const int G = b.s.G, far = int(s.cells), rough = int(s.rough);
    v.fine = {G, 0, 0}, v.far.n = far, v.rough.n = rough, fit();
    v.spot = reserve<Spot>(size_t(G) * G * G), v.away = reserve<Spot>(size_t(far) * far * far);
    const size_t n = size_t(rough) * rough * rough;
    v.stops = reserve<float4>(n), v.dim = reserve<float2>(n), v.white = reserve<float4>(n), v.dull = reserve<float4>(n), v.holds = reserve<float3>(n), v.loses = reserve<float>(n);
    v.gets = reserve<float4>(n), v.from = reserve<float3>(n), v.sun = reserve<float>(8 * n);
    for (size_t i = 0; i < n; i++) order.push_back(int(i));
    std::vector<unsigned> place(n);  // the bits of its three numbers, one after the other in turns
    for (size_t i = 0; i < n; i++)
      for (int bit = 0; bit < 9; bit++) place[i] |= (i % rough >> bit & 1) << 3 * bit | (i / rough % rough >> bit & 1) << (3 * bit + 1) | (i / rough / rough >> bit & 1) << (3 * bit + 2);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return place[a] < place[b]; });
    got = reserve<float4>(n), came = reserve<float3>(n);
    v.vents = reserve<float2>(VENTS_U * VENTS_V * VENTS_OUT), v.hull = reserve<float4>(WAY_U * WAY_V), seen = reserve<float4>(WAY_U * WAY_V), paid = reserve<double>(2 * TRIES + 2);
    look();
    k.sun = bp::dirLL(s.sun.x, s.sun.y), k.lux = f3(2.9f, 3.0f, 3.13f) * (133000 / 3.f);
    k.glow = (const float3*)onCardF3(glowTable()), k.steel = b.steel;
    lookAtHull(), built = hull;
    for (float4& q : hull) q = make_float4(0, 1, 1e9f, 0);
    send(v.hull, hull.data(), hull.size());
    bent.assign(hull.size(), make_float4(1e9f, 0, 0, 0));
  }
  // The cells for the light, and those for what has left the grid, grow along with the grid, which follows the cloud: if the hot front ran through cells that stand
  // still, every one of them would light up as it came in, and all that lies around would get brighter and darker in turns
  void fit() {
    const float grown = float(b.cell / b.cellAtTime(0));
    v.fine.cell = float(b.cell), v.fine.half = float(.5 * b.s.G * b.cell);
    v.far = boxOf(v.far.n, float(show.far), 5 * grown), v.rough = boxOf(v.rough.n, float(show.far), 770.f / v.rough.n * grown);
  }
  void look() {  // takes over what `show` says about the look
    k.limit = float(show.limit), k.grains = float(show.grains), k.spray = float(show.spray), k.piece = float(b.s.piece), k.block = float(show.block > 0 ? show.block : 3 * b.s.piece), k.white = show.white, k.stirs = show.stirs;
    k.lone = loneIn(b.s.E, reactor::MASS);
  }
  static float3* onCardF3(const std::vector<float3>& t) {
    float3* p = reserve<float3>(t.size());
    send(p, t.data(), t.size());
    return p;
  }
  void lookAtHull() {
    hull.resize(WAY_U * WAY_V);
    RUN(WAY_U * WAY_V, kHull, b.g, seen);
    fetch(hull.data(), seen, hull.size());
  }
  // How far the hull has moved in every direction, how much of it is left, and since when it is open
  static constexpr float HOLDS = .012f;  // km/s
  static constexpr float GIVES = .01f;   // share by which steel stretches at most before it tears
  static constexpr float SHOCK = 4e-5f;  // s: where all becomes plasma, the gas that breaks out hits a loose plate at 10,000 km/s and more. In that time the shock gets through it, and
                                         // what was steel is as hot as the gas: so little is left of the pieces after every such time
  void followHull() {
    const std::vector<float4> was = hull;
    lookAtHull();
    const std::vector<float4> seenNow = hull;
    const auto f4 = [](float x, float y = 0, float z = 0) { return make_float4(x, y, z, 0); };
    for (size_t i = 0; i < hull.size(); i++) {
      // the trench holds too little steel to go by: there the hull goes with that above and below it
      float4 now = f4(0), first = f4(0);
      for (int j = -3; j <= 3; j++) {
        const size_t q = size_t(std::clamp(int(i / WAY_U) + j, 0, WAY_V - 1)) * WAY_U + i % WAY_U;
        const float w = (4 - abs(j)) / 16.f;
        now = now + f4(seenNow[q].x, seenNow[q].x * seenNow[q].y, seenNow[q].x * seenNow[q].z) * w, first = first + f4(built[q].x, built[q].x * built[q].y, 0) * w;
      }
      if (now.x > 0) now.y /= now.x, now.z /= now.x;
      first.y /= fmaxf(first.x, 1e-9f);
      const float part = now.x / fmaxf(first.x, 1e-9f), out = now.x > 0 ? now.y - first.y : was[i].x;
      const float loose = b.t - was[i].z > 0 ? float(b.t - was[i].z) : 0;  // s
      hull[i] = make_float4(out, fminf(part, 1) * (1 + (expf(-loose / SHOCK) - 1) * k.lone), was[i].z, now.z);
      // steel stretches by a hundredth at most before it tears; and a hull that moves too slowly is held by what it is made of
      if (was[i].z > 1e8f && ((out > GIVES * bp::RK && now.z > HOLDS) || part < .7f)) hull[i].z = float(b.t);
    }
    send(v.hull, hull.data(), hull.size());
    followCracks();
  }
  // Where one part of the hull is pushed out further than the next it bends, and that stretches it, too: so it cracks all around a place before it opens there
  void followCracks() {
    const auto out = [&](int x, int y) {  // evened out over 3 x 3 directions
      float sum = 0;
      for (int k = 0; k < 9; k++) sum += hull[std::clamp(y + k / 3 - 1, 0, WAY_V - 1) * WAY_U + (x + k % 3 - 1 + WAY_U) % WAY_U].x;
      return sum / 9;
    };
    for (int y = 0; y < WAY_V; y++)
      for (int x = 0; x < WAY_U; x++) {
        const float high = float(M_PI) / WAY_V * bp::RK, wide = 2 * high * WAY_V / WAY_U * fmaxf(cosf(((y + .5f) / WAY_V - .5f) * float(M_PI)), .05f);  // km from one to the next
        const float east = std::clamp((out(x + 1, y) - out(x - 1, y)) / (2 * wide), -1.f, 1.f), north = std::clamp((out(x, y + 1) - out(x, y - 1)) / (2 * high), -1.f, 1.f);
        const float4 &h = hull[y * WAY_U + x];
        float4& q = bent[y * WAY_U + x];
        const float bends = .5f * (east * east + north * north);
        q = make_float4(h.z < q.x ? h.z : q.x > 1e8f && h.x / bp::RK + bends > GIVES && h.w > HOLDS ? float(b.t) : q.x, bends, east, north);
      }
  }
  // The mist above every part of the hull, from all that is open around it (scene.h: ventsAt)
  void lookAtVents() {
    std::vector<int> open;
    float oldest = 0;
    for (size_t i = 0; i < hull.size(); i++)
      if (hull[i].z < b.t) open.push_back(int(i)), oldest = fmaxf(oldest, float(b.t) - hull[i].z);
    v.misty = air().fast * oldest;
    if (v.misty <= 0) return clear(v.vents, VENTS_U * VENTS_V * VENTS_OUT);
    int* card = reserve<int>(open.size());
    send(card, open.data(), open.size());
    RUN(VENTS_U * VENTS_V * VENTS_OUT, kVents, v, air(), float(b.t), card, int(open.size())), release(card);
  }
  // To be called often: notes down what leaves the grid
  void note() {
    const double dt = b.t - noted;
    if (dt <= 0) return;
    fit();
    // where the grid begins to end the cells of v.far have to be full already
    const float half = v.fine.half, before = reach;
    reach = half - 3 * float(b.cell) - seam(v) - 2 * lengthAt(v.far, half);
    followHull();
    k.t = float(b.t), k.fresh = float(b.fresh);
    Parcel* card = reserve<Parcel>(PATCHES);
    std::vector<Parcel> here;
    const auto through = [&](float r, bool ball, float moves) {
      RUN(PATCHES, kParcels, b.g, b.steel, k, r, ball, moves, float(b.t - .5 * dt), float(dt), card);
      here.resize(PATCHES), fetch(here.data(), card, here.size());
      here.erase(std::remove_if(here.begin(), here.end(), [](const Parcel& q) { return q.gas + q.lumps <= 0; }), here.end());
    };
    through(OUTSIDE, true, 0);
    double white = 0;  // km2 through which hot gas streams
    for (const Parcel& q : here) {
      count(q);
      if (q.gas > 0 && q.birth.heat > whitens(k, q.birth.rho)) white += sizeOf(q.p, true);
    }
    k.body = float(std::max(1.3, sqrt(white / M_PI)));  // the main gun's barrel at first
    if (lit < 0 && white > 0) lit = b.t;
    through(reach, true, before > 0 ? float((reach - before) / dt) : 0), release(card);
    if (many + here.size() > room) {
      Parcel* more = reserve<Parcel>(room = 2 * room + 64 * PATCHES);
      if (many) copy(more, parcels, many), release(parcels);
      parcels = more;
    }
    if (!here.empty()) send(parcels + many, here.data(), here.size());
    many += here.size(), noted = b.t;
  }
  // What came out of the station so far (further than OUTSIDE), 1e9 kg: lumps; spray; gas that goes dark; gas hot enough to stay white; and what of
  // that has more than 100 MJ/kg. First on the side of the dish, then on the other
  static constexpr int KINDS = 5;
  double out[2][KINDS] = {}, carries[2][KINDS] = {};  // and its energy, 1e15 J
  void count(const Parcel& q) {
    const int side = dot(q.p, bp::dirLL(bp::DLAT, bp::DLON)) < 0;
    const float gas = boiled(q.birth.heat) * q.gas;
    const int kind = q.birth.heat < whitens(k, q.birth.rho) ? 2 : q.birth.heat < 100 ? 3 : 4;
    const auto add = [&](int n, double kg, double each) { out[side][n] += kg, carries[side][n] += kg * each; };
    add(0, q.lumps, .5 * dot(q.v, q.v)), add(1, q.gas - gas, q.birth.heat), add(kind, gas, q.birth.heat);
  }
  void tell(FILE* f) const {
    // the hull in three parts: up to 60 degrees from the middle of the dish, 60 to 120, and further
    double all[3] = {}, open[3] = {}, fast[3] = {}, there[3] = {};
    for (size_t i = 0; i < hull.size(); i++) {
      const float3 d = wayAt((i % WAY_U + .5f) / WAY_U, (i / WAY_U + .5f) / WAY_V);
      const float x = dot(d, bp::dirLL(bp::DLAT, bp::DLON)), area = sqrtf(1 - d.z * d.z);
      const int n = x > .5f ? 0 : x > -.5f ? 1 : 2;
      all[n] += area, open[n] += hull[i].z < 1e8f ? area : 0, fast[n] += hull[i].w * hull[i].y * area, there[n] += hull[i].y * area;
    }
    static const char* const part[3] = {"dish", "sides", "back"};
    fprintf(f, "%9.4g   hull:", b.t);
    for (int n = 0; n < 3; n++) fprintf(f, "  %s %.0f%% open, %.3g km/s", part[n], 100 * open[n] / all[n], fast[n] / std::max(there[n], 1e-9));
    fprintf(f, "  white gas out since %.4g s\n", lit);
    for (int s = 0; s < 2; s++) {
      fprintf(f, "%9.4g   %s:", b.t, s ? "far side" : "dish side");
      static const char* const name[KINDS] = {"lumps", "spray", "dark gas", "white gas", "over 100 MJ/kg"};
      for (int n = 0; n < KINDS; n++) fprintf(f, "  %s %.2e kg %.2e J", name[n], out[s][n] * 1e9, carries[s][n] * 1e15);
      fprintf(f, "\n");
    }
  }
  Eye eye(const Stand& at) const {
    Eye e;
    e.p = bp::dirLL(at.lat, at.lon) * (at.km + at.backs * float(b.t)), e.f = normalize(bp::dirLL(bp::DLAT, bp::DLON) * (at.aims * float(b.t)) - e.p);
    e.r = normalize(cross(e.f, f3(0, 0, 1))), e.u = cross(e.r, e.f), e.tanv = float(tan(show.lens * M_PI / 360));
    return e;
  }
  Air air() const { return {float(show.air >= 0 ? show.air : b.s.E < fire::FREEZES ? fire::edge(b.s.flies()) / 1e3 : 0), float(show.ice)}; }
  double pace() const { return b.s.flies() / reactor::flies(3.2e24); }  // so many times faster than in the film everything goes with this energy
  // What light leaves every cell of v.rough, as the smoke lies around it now
  int roughs() const { return int(middle.size()); }
  std::vector<Gives> shines() {
    std::vector<Gives> gives(roughs());
    Gives* out = reserve<Gives>(roughs());
    RUN(roughs(), kDim, v, k, air());
    RUN(roughs(), kGives, v, k, out);
    fetch(gives.data(), out, roughs()), release(out);
    power = 0, now = {};
    sends = {};
    for (const Gives& q : gives) power += q.pays * 1e12, now.white += q.white * 1e12, now.dull += q.dull * 1e12, sends.heat += q.comes * 1e12, sends.light += lum(q.light) * 1e6;
    return gives;
  }
  // Not every cell is asked what light it sends to every other: neighbours are taken together, the brighter and the closer to the station, the fewer at a
  // time. All of the light is in there, and as it changes from one moment to the next the groups hardly do
  std::vector<Lamp> gather(const std::vector<Gives>& gives) const {
    constexpr int LAMPS = 1200, BLOCK = 512;  // so many groups, about; and none reaches out of a block of 8 x 8 x 8 cells
    const auto weight = [&](int i) {
      const float r = fmaxf(length(middle[i]), 40);
      return double(lum(gives[i].light) / (r * r));
    };
    double all = 0, sum = 0;
    for (size_t i = 0; i < gives.size(); i++) all += weight(int(i));
    std::vector<Lamp> lamp;
    std::vector<int> group;
    const auto close = [&] {
      Lamp o = {f3(0), f3(0), 0};
      double bright = 0;
      for (int i : group) o.light += gives[i].light, o.p += middle[i] * lum(gives[i].light), bright += lum(gives[i].light);
      if (bright <= 0) return;
      o.p = o.p / float(bright);
      double off = 0;
      for (int i : group) off += dot(middle[i] - o.p, middle[i] - o.p) * lum(gives[i].light);
      o.size = float(sqrt(off / bright)), lamp.push_back(o), group.clear();
    };
    for (size_t n = 0; n < order.size() && all > 0; n++) {
      if (n % BLOCK == 0) close();
      const double before = sum / all * LAMPS, part = weight(order[n]);
      if (part <= 0) continue;
      group.push_back(order[n]), sum += part;
      if (floor(sum / all * LAMPS) > floor(before)) close();
    }
    return close(), lamp;
  }
  // It shines on everything else. That light decides where smoke can last, which again decides how far the light gets: so in a few rounds, starting as if
  // there were no smoke at all, or with the light of a moment ago. Smoke can come back all over in no time when the light gets a little weaker; it takes a few
  // pictures nevertheless, however fast the clock of a film runs: from one to the next the light goes no more than FOLLOWS of the way
  static constexpr double FOLLOWS = .34;
  void lightUp() {
    const int n = roughs();
    std::vector<float4> start(n);
    fetch(start.data(), v.white, n);
    const bool white = std::any_of(start.begin(), start.end(), [](const float4& q) { return q.w > 0; });
    const double since = b.t - settled, settles = show.settles / pace();
    const bool goesOn = settles > 0 && settled >= 0 && since < 5 * settles + .05 * b.t;
    if (!goesOn) std::fill(start.begin(), start.end(), white ? make_float4(1e12f, 1e12f, 1e12f, 0) : float4{}), send(v.gets, start.data(), n);
    for (int round = 0; round < (white ? goesOn ? 2 : 4 : 1); round++) {
      const std::vector<Lamp> lamp = gather(shines());
      Lamp* lamps = reserve<Lamp>(lamp.size() + 1);
      send(lamps, lamp.data(), lamp.size());
      RUN(n, kGets, v, k, lamps, int(lamp.size()));
      release(lamps);
    }
    const double share = goesOn ? std::min(1 - exp(-since / settles), FOLLOWS) : 1;
    if (settles > 0) RUN(n, kSettle, v.gets, v.from, got, came, n, float(share)), settled = b.t;
    sent = {sent.heat + (sends.heat - sent.heat) * share, sent.light + (sends.light - sent.light) * share}, k.dear = sent.dear();
    RUN(n, kDim, v, k, air());
    RUN(8 * n, kSun, v, k);
  }
  void layOut() {  // what is where now
    constexpr double WHITE = 20, FASTER = 2.2;  // km/s: so fast it flies out in the film; and with more energy so many times as fast as the wreck
    k.t = float(b.t), fit();
    k.swollen = lit < 0 ? 1 : float(1 + (b.t - lit) * hypot(WHITE, FASTER * b.s.fliesKm()) / bp::RK);
    middle.resize(order.size());
    for (size_t i = 0; i < middle.size(); i++) middle[i] = middleOf(v.rough, int(i));
    RUN(b.lines(), kSpots, b.g, b.steel, k, v.spot);
    const size_t far = size_t(v.far.n) * v.far.n * v.far.n;
    clear(v.away, far);
    if (many) RUN(many, kFly, parcels, int(many), k, v.far, (float*)v.away);
    RUN(roughs(), kRough, v, k);
  }
  void prepare() { lookAtVents(), layOut(), lightUp(); }  // everything that is the same for all views
  // The light that the hot gas has given off since the last time costs it heat. Its outermost layers may have none left long before that time is over,
  // and then those below them are next: so it goes in as many stretches as it takes, and what one of them leaves unpaid falls to the next
  void fade() { prepare(), pay(); }
  void pay() {  // right after prepare()
    double grid[TRIES + 1], flown[TRIES + 1];
    const auto pay = [&](double dt, double factor) {
      clear(paid, 2 * TRIES + 2);
      RUN(b.lines(), kFade, b.g, b.steel, k, v, float(dt), float(factor), b.volume(), paid);
      if (many) RUN(many, kFade, parcels, int(many), k, v, float(dt), float(factor), paid + TRIES + 1);
      fetch(grid, paid, TRIES + 1), fetch(flown, paid + TRIES + 1, TRIES + 1);
    };
    const int most = int(show.stretches);
    double left = b.t - faded;  // s
    const auto leaves = [&](double dt) { away.white += now.white * dt, away.dull += now.dull * dt, left -= dt; };
    faded = b.t;
    for (int n = 0; n < most && left > 0; n++) {
      if (n > 0) layOut(), shines();
      if (power <= 0) break;
      // as long a stretch as the outermost layers can pay for most of; the last one takes all that is left
      pay(left, 0);
      const auto has = [&](int j) { return (grid[j] + flown[j]) * 1e15; };
      int j = 0;
      while (j < TRIES - 1 && has(j) < .6 * power * left * exp2(-j) && n < most - 1) j++;
      const double dt = left * exp2(-j);
      owed += power * dt, leaves(dt);
      pay(dt, std::clamp(owed / std::max(has(j), 1.), .05, 50.));
      owed -= has(0), shone += has(0), white = (grid[TRIES] + flown[TRIES]) * 1e9, b.takeHeat(grid[0]);
    }
    leaves(left);
  }
  // From one moment to a later one: notes down what leaves the grid all the time, and now and then lets the gas fade
  void follow(double until) {
    while (b.t < until * (1 - 1e-9)) {
      const double next = noted + std::max(show.notes, show.share * b.t);
      b.advance(std::min(until, next));
      if (b.t >= next * (1 - 1e-9)) note();
      else followHull();
      if (b.t - faded >= std::max(show.notes, show.fades * b.t) * (1 - 1e-9)) fade();
    }
  }
  Picture draw(const Eye& e) {
    const int w = int(show.w), h = int(show.h);
    Picture p{w, h, std::vector<float3>(size_t(w) * h, f3(0))};
    std::vector<float3> one(p.v.size());
    float3* card = reserve<float3>(p.v.size());
    for (int s = 0; s < int(show.samples); s++) {
      RUN(p.v.size(), kSee, v, k, e, air(), w, h, uint32_t(s + 1), card);
      fetch(one.data(), card, one.size());
      for (size_t i = 0; i < one.size(); i++) p.v[i] += one[i] / float(show.samples);
    }
    release(card);
    return p;
  }
  // On the right is the side of the dish; half: km from the middle to the left edge
  Picture cut(float half) {
    const int w = int(show.w), h = int(show.h);
    Picture p{w, h, std::vector<float3>(size_t(w) * h)};
    const float3 dish = bp::dirLL(bp::DLAT, bp::DLON), across = normalize(f3(dish.x, dish.y, 0));
    float3* card = reserve<float3>(p.v.size());
    RUN(p.v.size(), kCut, v, k, Cut{across, f3(0, 0, 1), half}, w, h, card);
    fetch(p.v.data(), card, p.v.size()), release(card);
    return p;
  }
};
