// burst.h - the whole calculation: its settings, its memory, the march through time, and the books of mass and energy.
#pragma once
#include "pieces.h"
#include "reactor.h"
#include "bits.h"
#include "report.h"
#include "station.h"
#include <algorithm>
#include <chrono>

struct Settings {
  double E = 3.2e24, tdep = 0;  // J the reactor lets go; s that takes, 0: as in reactor.h
  double x = 0, y = 0, z = 0, srcR = 7.5;  // km: where the blast starts, from the middle of the station (blueprint.h); and this far around it
  double Mf = -1;             // kg of gas that holds all of it at first. 0: none, it heats what is there; -1: as in reactor.h
  double uneven = 1, seed = 0;  // see station.h
  double quick = 0;           // km/s: where sound would be faster, matter is added (step.h: kLook). 0: a limit that suits E
  double Y0 = 2.5;            // MPa: what it takes to press the unbroken structure together. Ships that ran into each other took 47 MJ for every m3 of their
                              // steel that was wrecked (Minorsky); with steel in 5.7 % of the space that makes 2.7 MJ for every m3 of rooms
  double pull = 0;            // MPa: and to pull it apart; 0: as in pieces.h. Both grow and shrink with the share of steel
  double weight = 1;          // 1: everything falls towards the middle, by the station's own weight
  double piece = 0;           // km: the typical lump that the station breaks into; 0: what follows from how fast it flies apart (pieces.h)
  double wear = 1;            // how much of it hot gas eats, times what scorch.h says; 0: nothing
  double drift = 1;           // 1: gas streams between the pieces (drift.h); 0: it moves as they do
  int G = 256;                // cells a side
  double half = 90;           // km from the middle to the sides of the grid at the start
  double rate = 0, from = 0;  // 1/s, s: from then on the grid grows by this share of its first size every second
  double courant = .5;        // share of a cell that the fastest signal may cross in a step
  double even = 0, hall = reactor::HALL / 1e3;  // kg/m3: an even ball instead of the station, for tests; km: the empty hall in the middle
  bool rod = false;           // for tests: only 16 x 16 lines along z, and nothing happens across them
  double bits = 0;            // millions of bits that are followed one by one (bits.h), about
  double spare = 1.25;        // room for so many times as many more, that they split into

  // What was left open above follows from the energy
  void settle() {
    const double some = std::max(E, 1e18);  // the tests let nothing go at all
    if (tdep <= 0) tdep = reactor::takes(some);
    if (Mf < 0) Mf = reactor::gas(some);
    const double rate = flies() / bp::RK / 1e3;
    if (piece <= 0) piece = pieces::solid({}, rate) / 1e3;
    if (pull <= 0) pull = pieces::strength({}, rate) / 1e6;
  }
  double flies() const { return reactor::flies(std::max(E, 1e18)); }  // m/s
  double fliesKm() const { return flies() / 1e3; }                    // km/s, as the grid and the bits have it
  bool take(const std::string& name, double value) {  // by its name on the command line; false: there is no such setting
    const struct {
      const char* name;
      double* value;
    } knob[] = {{"E", &E}, {"tdep", &tdep}, {"x", &x}, {"y", &y}, {"z", &z}, {"srcR", &srcR}, {"Mf", &Mf}, {"Y0", &Y0}, {"half", &half}, {"rate", &rate}, {"from", &from},
        {"courant", &courant}, {"quick", &quick}, {"even", &even}, {"hall", &hall}, {"uneven", &uneven}, {"seed", &seed}, {"piece", &piece}, {"wear", &wear}, {"drift", &drift}, {"pull", &pull}, {"weight", &weight}, {"bits", &bits}, {"spare", &spare}};
    for (auto& k : knob)
      if (name == k.name) return *k.value = value, true;
    return name == "G" && (G = int(value), true);
  }
};

struct Burst {
  Settings s;
  Grid g = {};
  Steel steel = {};
  double t = 0, dt = 0, pace = 0, cell = 0;  // s; length of the last step, and how long it could have been; km, width of a cell
  double fed = 0, Efed = 0, Mfed = 0;        // the reactor has let go up to this moment (s); J and kg so far
  double fresh = 0;                          // MJ/kg that what it heats gets
  double M0 = 0, E0 = 0;                     // kg and J at the start
  long steps = 0;
  double fallen = 0;  // s: the weight has done its work up to then
  Bits bits;
  float* shows = nullptr;             // see kShows
  float4* streams = nullptr;          // see kStreams
  struct Carried {
    double t = 0, cell = 0;  // s: the bits have been taken along up to then; km: how wide the cells were
  } flowing, wreck;
  double moves = 0, moved = 0;  // km/s: the fastest that matter moves from cell to cell; and so many cells it can have got since the bits that flow were taken along
  // on the card; lost: see kSweep, then the kg that kLook has added and the 1e15 J that falling has given (LOST of them); shell, falls: see kWeigh
  static constexpr int LOST = 6;
  double *sums = nullptr, *lost = nullptr, *shell = nullptr;
  float *falls = nullptr, *push = nullptr;  // push: see kPush; none if all lies along one line
  unsigned* top = nullptr;

  float3 from() const { return f3(float(s.x), float(s.y), float(s.z)); }
  size_t lines() const { return s.rod ? 256 : size_t(g.G) * g.G; }
  double volume() const { return cell * cell * cell; }  // of a cell, 1e9 m3: so 1 kg/m3 there makes 1e9 kg, and 1 MJ/m3 makes 1e15 J
  static double seconds() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

  void makeGrid() {
    if (s.G < 16 || s.G % 16 || s.G > 1280) fprintf(stderr, "G must be a multiple of 16, at most 1280\n"), exit(1);
    s.settle();
    g.G = s.G, setCell(cellAtTime(0));
    const size_t n = size_t(g.G) * g.G * g.G;
    for (float** a : {&g.rho, &g.mx, &g.my, &g.mz, &g.all, &g.heat, &g.hot, &g.fill}) *a = reserve<float>(n);
    for (uint16_t*& a : g.tag) a = reserve<uint16_t>(n);
    g.shock = reserve<uint8_t>(n);
    if (!s.rod && (s.drift > 0 || s.wear > 0)) push = reserve<float>(n);
    sums = reserve<double>(SUMS), lost = reserve<double>(LOST), top = reserve<unsigned>(2);
    shell = reserve<double>(SHELLS), falls = reserve<float>(SHELLS);
    pace = s.tdep / 1000;
  }
  void freeGrid() {
    for (float* a : {g.rho, g.mx, g.my, g.mz, g.all, g.heat, g.hot, g.fill}) release(a);
    for (uint16_t* a : g.tag) release(a);
    release(g.shock), release(push), release(sums), release(lost), release(top), release(shell), release(falls);
  }
  void setup() {
    makeGrid();
    fprintf(stderr, "%d^3 cells take %.1f GB. Lets go within %.3g s, in %.3g kg of gas; holds %.3g MPa pressed, %.3g pulled; pieces of %.3g km\n", s.G,
        double(s.G) * s.G * s.G * BYTES / 1e9, s.tdep, s.Mf, s.Y0, s.pull, s.piece);
    steel = realSteel(float(s.Y0), float(s.pull));
    RUN(lines(), kStation, g, Layout{float(s.even), float(s.hall), float(s.uneven), float(s.seed)}, from(), float(s.srcR), std::min(8, int(ceil(cell / .3))), Steel::GIVE);
    openBooks();
    if (s.even <= 0) {
      RUN(lines(), kScale, g, float(reactor::MASS / M0));
      openBooks();
    }
    fprintf(stderr, "it weighs %.4g kg\n", M0);
    if (s.bits > 0) layBits();
    // The hollow the reactor makes holds little matter. In truth its light boils some 1e14 kg off the walls (for the film's 3.2e24 J), and
    // sound in that goes some 100 km/s: 40 times as fast as the wreck will fly on average. No sound is faster than in pure light
    if (s.quick <= 0) s.quick = std::min(1.7e5, std::max(100., 40 * sqrt(2 * s.E / M0) / 1e3));
  }
  // ---- the bits
  static constexpr double FASTEST = 120;  // so many times faster than the wreck of the station nothing is that one can see
  void layBits() {
    const std::vector<uint32_t> blocks = blocksFor(size_t(s.bits * 1e6), bits.size);
    const size_t n = size_t(g.G) * g.G * g.G;
    bits.many = bits.laid = blocks.size() * IN_BLOCK, bits.spare = size_t(s.spare * double(bits.laid));
    bits.block = reserve<uint32_t>(blocks.size()), send(bits.block, blocks.data(), blocks.size());
    bits.at = reserve<uint64_t>(bits.laid + bits.spare), bits.moves = reserve<uint64_t>(bits.laid + bits.spare), bits.fast = float(FASTEST * s.fliesKm());
    bits.was = reserve<uint64_t>(bits.spare), bits.born = reserve<unsigned>(1), bits.count = reserve<Count>(n);
    for (int16_t*& a : g.ahead) a = reserve<int16_t>(n);
    shows = reserve<float>(SHOWS_U * SHOWS_V), streams = reserve<float4>(n), g.stirred = reserve<uint8_t>(n / (AREA * AREA * AREA));
    RUN(bits.many, kPlace, g, bits, float(s.hall)), flowing.cell = wreck.cell = cell;
    fprintf(stderr, "followed by itself: %.0f million bits, %.0f m wide and less, and room for %.0f million more\n", bits.laid * 1e-6, 1e3 * bits.size / 8, bits.spare * 1e-6);
  }
  void carry(bool all = true) {  // or only what flows
    if (!bits.many || t <= (all ? wreck.t : flowing.t)) return;
    const Since flown = {float(flowing.cell), float(t - flowing.t)}, lain = {float(wreck.cell), all ? float(t - wreck.t) : 0.f};
    RUN(lines(), kStreams, g, streams, flown);
    RUN(bits.many, kCarry, g, bits, streams, flown, lain, hash1(uint32_t(steps)));
    RUN(lines(), kRest, g), flowing = {t, cell}, moved = 0;
    if (all) clear(g.stirred, size_t(g.G) * g.G * g.G / (AREA * AREA * AREA)), wreck = flowing;
  }
  void split() {
    if (!bits.many || fed < s.tdep) return;
    float gas;  // kg/m2
    clear(top, 1), RUN(SHOWS_U * SHOWS_V, kShows, g, shows, top), fetch((unsigned*)&gas, top, 1);
    if (gas < 1e-9f) return;  // the hull is still closed
    countBits();
    const uint32_t luck = hash1(uint32_t(steps) ^ 0x3c6ef372u);
    RUN(bits.many, kSplit, g, bits, shows, luck);
    RUN(lines(), kSow, g, bits, shows, float(t), float(3 * s.fliesKm()), luck);
    unsigned born;
    fetch(&born, bits.born, 1), bits.many = bits.laid + std::min(size_t(born), bits.spare);
  }
  void countBits() {
    clear(bits.count, size_t(g.G) * g.G * g.G);
    RUN(bits.many, kCount, g, bits);
  }
  // ---- the books
  std::vector<double> add(float* fastest = nullptr) const {  // the sums over the grid
    std::vector<double> q(SUMS);
    clear(sums, SUMS), clear(top, 1);
    RUN(lines(), kSums, g, steel, sums, top);
    fetch(q.data(), sums, SUMS);
    if (fastest) fetch((unsigned*)fastest, top, 1);
    return q;
  }
  void takeHeat(double e) {  // 1e15 J that somebody else has taken out of the grid
    double q[LOST];
    fetch(q, lost, LOST), q[1] += e, send(lost, q, LOST);
  }
  void openBooks() {
    const std::vector<double> q = add();
    M0 = q[MASS] * volume() * 1e9, E0 = q[ALL] * volume() * 1e15;
  }
  // ---- the reactor
  double letGo(double time) const {  // share of its energy that is out by then
    const double x = std::min(1., std::max(0., time / s.tdep));
    return x * x * (3 - 2 * x);
  }
  void feed(double until) {
    const double part = letGo(until) - letGo(fed);
    if (part <= 0) {  // the last hair's breadth of it
      fed = until;
      return;
    }
    double q[2];
    clear(sums, 2);
    RUN(lines(), kRegion, g, from(), float(s.srcR), sums);
    fetch(q, sums, 2);
    const double own = s.Mf, matter = q[0] > 0 ? part * own / (q[0] * volume() * 1e9) : 0,
                 all = own > 0 ? matter * q[0] : q[1];  // kg/m3 to add to every cell; kg/m3 of all cells there that get heat
    if (all <= 0) fprintf(stderr, "there is nothing the reactor could heat: give it matter of its own (Mf)\n"), exit(1);
    RUN(lines(), kFeed, g, from(), float(s.srcR), float(matter), float(part * s.E / (all * volume() * 1e15)));
    fresh = std::max(fresh, s.E / (own > 0 ? own * 1e6 : q[1] * volume() * 1e15));
    Mfed += part * own, Efed += part * (s.E + own * COLD * 1e6), fed = until;
  }
  // ---- time
  double cellAtTime(double time) const { return 2 * s.half / s.G * (1 + s.rate * std::max(0., time - s.from)); }
  void setCell(double km) {
    cell = km, g.cell = float(km);
    g.thin = float(4.5e-7 * pow(cellAtTime(0) / km, 3));  // a thousand millionth of what a cell of the station held
  }
  double look() {  // km/s from cell to cell
    constexpr double STILL = .003;  // of the speed of the wreck: what is slower has hardly got anywhere by the time that the hull opens
    float fastest[2];
    clear(top, 2);
    RUN(lines(), kLook, g, steel, float(s.quick > 0 ? s.quick : 1e9), float(STILL * s.fliesKm()), volume(), lost + 4, top);
    fetch((unsigned*)fastest, top, 2), moves = fastest[1];
    return std::max(double(fastest[0]), std::max(1e-6, .5 * g.G * g.grow));
  }
  // It falls so slowly that a few steps can go by in between
  void fall() {
    constexpr int EVERY = 8;
    constexpr double GRAV = 6.674e-11;
    if (s.weight <= 0 || steps % EVERY) return;
    const float width = float(.5 * sqrt(3.) * s.G * cell / SHELLS);
    double in[SHELLS], M = 0;
    float pull[SHELLS];
    clear(shell, SHELLS);
    RUN(lines(), kWeigh, g, width, shell);
    fetch(in, shell, SHELLS);
    for (int n = 0; n < SHELLS; n++) M += in[n] * volume() * 1e9, pull[n] = float(s.weight * GRAV * M / pow((n + 1) * width * 1e3, 2) / 1e3);
    send(falls, pull, SHELLS);
    clear(shell, 1);
    RUN(lines(), kFall, g, steel, width, falls, float(t - fallen), shell);
    double q[LOST], work;
    fetch(&work, shell, 1), fetch(q, lost, LOST), q[5] += work * volume(), send(lost, q, LOST), fallen = t;
  }
  void step(double until) {
    const bool grows = s.rate != 0 && t >= s.from;
    if (s.rate != 0 && !grows) until = std::min(until, s.from);
    // The reactor is always a little ahead: first comes all the energy up to the end of the longest step that could follow, then we see how
    // fast that makes things, and only then how long the step may be
    double ahead = std::min(until, t + 1.5 * pace);
    if (fed < s.tdep && s.E > 0) {
      ahead = std::min(ahead, t + s.tdep / 50);
      if (ahead > fed) feed(ahead);
    }
    g.grow = grows ? float(2 * s.half / s.G * s.rate) : 0.f;
    pace = s.courant * cell / look();
    dt = std::min(ahead - t, pace);
    if (dt < until - t && until - t < 1.5 * dt) dt = .5 * (until - t);  // rather two even steps than a tiny one at the end
    const float shrink = grows ? float(cell / cellAtTime(t + dt)) : 1.f;
    const double after = cell / double(shrink);
    g.grow = float((after - cell) / dt);
    double wide[3] = {cell, cell, cell};
    for (int n = 0; n < 3; n++) {  // x y z, then z y x, and so on: over two steps that is of second order
      const int axis = steps & 1 ? 2 - n : n;
      if (s.rod && axis != 2) continue;
      RUN(lines(), kSweep, g, steel, axis, float(dt / cell), shrink, hash1(uint32_t(3 * steps + n)), wide[0] * wide[1] * wide[2], lost);
      wide[axis] = after;
    }
    moved += moves * dt / cell, setCell(after), t += dt;
    if (s.drift > 0 || s.wear > 0) {
      if (!s.rod) RUN(lines(), kPush, g, steel, push);
      for (int n = 0; n < (s.rod ? 1 : 3); n++) {
        const int axis = s.rod ? 2 : steps & 1 ? 2 - n : n;
        RUN(lines(), kDrift, g, steel, axis, float(dt), Pieces{float(1e3 * s.piece), float(s.wear), s.drift > 0}, hash1(uint32_t(3 * steps + n) ^ 0x5bd1e995u), push);
      }
    }
    // Matter moves far less than a cell in a step, for it is sound that makes them so short: so the bits are taken along only now and then, and wreck, which is far
    // slower than gas, still less often
    constexpr double WAITS = 5;  // cells that the fastest of it may have got
    constexpr int CARRY = 4, SPLIT = 12, WRECK = 48;
    if (++steps % SPLIT == 0) carry(steps % WRECK == 0), split();
    else if (steps % CARRY == 0 && moved > WAITS) carry(false);
    fall();
  }
  void advance(double until) {
    while (t < until * (1 - 1e-12)) step(until);
    carry();
  }
  // ---- one line of numbers, and whether the books balance
  static void head(FILE* f) {
    fprintf(f,
        "# E in J, M in kg; out: more than %.0f km from the middle; ever: never melted, melted, partly boiled (more than %.1f MJ/kg); glow: never melted but above 800 K; gas: vapour right now\n",
        OUTSIDE, LIQUID);
    fprintf(f, "%9s %8s %10s %10s %10s %10s %9s | %9s %9s %9s | %9s %9s | %9s %9s %9s %9s %8s %8s %6s %6s\n", "t s", "cell km", "M",
        "E motion", "E heat", "M out", "top km/s", "ever sol", "molten", "boiled", "glow", "gas", "E fed", "M added", "M left", "E left",
        "M off", "E off", "steps", "s");
  }
  void report(FILE* f, double started) const {
    float fastest;
    const std::vector<double> q = add(&fastest);
    double gone[LOST];
    fetch(gone, lost, LOST);
    const double M = volume() * 1e9, E = volume() * 1e15, left = gone[0] + gone[2], away = (gone[1] + gone[3]) * 1e15,
                 added = Mfed + gone[4];
    fprintf(f,
        "%9.4g %8.4g %10.4e %10.4e %10.4e %10.4e %9.4g | %9.3e %9.3e %9.3e | %9.3e %9.3e | %9.3e %9.3e %9.2e %9.2e %8.1e %8.1e %6ld %6.0f\n",
        t, cell, q[MASS] * M, q[MOTION] * E, q[HEAT] * E, q[OUT] * M, fastest, q[EVER_SOLID] * M, q[EVER_MOLTEN] * M, q[EVER_VAPOUR] * M,
        q[GLOWS] * M, q[GAS] * M, Efed, added, left, away, (q[MASS] * M + left) / (M0 + added) - 1,
        (q[ALL] * E + away - gone[5] * 1e15) / (E0 + Efed) - 1, steps, seconds() - started);
    const auto speed = [&](Sum moves, Sum mass) { return q[mass] > 0 ? 1e3 * sqrt(2 * q[moves] / q[mass]) : 0.; };
    fprintf(f, "%9.4g   solid steel:  dish side %.3e kg at %.4g m/s  far side %.3e kg at %.4g m/s\n", t, q[DISH] * M, speed(DISH_MOVES, DISH), q[BACK] * M, speed(BACK_MOVES, BACK));
    fflush(f);
  }
};
