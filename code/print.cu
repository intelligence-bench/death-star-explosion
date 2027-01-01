// print.cu - develops pictures of light (film.cu) as a film camera would have: puts the stars behind them, sets the lens, and gives them its glare, the curve of film and its
// grain (post.h).
//   print OUT_DIR CAMERA LENS IN_DIR FIRST-LAST
// CAMERA: where the camera stands, a line for each picture (film.cu); LENS: a line for each picture (scene.py): number, exposure, glare, contrast, strength of colours, contrast in the
// shadows, orange filter, grain, halo, own, turns, star (Look in post.h), stars of the sky, both, longer, soft, faint, local (Look)
//   print -measure IN_DIR FIRST-LAST : how bright they are, a line for each picture: number, the mean of the logarithm (base 2) of the light on whatever is not
// sky, and how bright the brightest 0.05, 0.5, 2, 5, 10, 25 and 50 per cent of the picture are (1 = 44333 cd/m2)
// IN_DIR/l_<picture>.half as film.cu writes them; OUT_DIR/f_<picture>.png. Pictures that are there already are not developed again
#include <algorithm>
#include <cuda_fp16.h>
#include <unistd.h>
#include <atomic>
#include <deque>
#include <future>
#include <map>
#include <thread>
#include "star.h"
#include "sky.h"

struct Light {
  int w = 0, h = 0;
  std::vector<unsigned short> half;
  bool load(const std::string& name) {
    FILE* f = fopen(name.c_str(), "rb");
    bool whole = f && fread(&w, 4, 1, f) == 1 && fread(&h, 4, 1, f) == 1;
    if (whole) half.resize(size_t(w) * h * 4), whole = fread(half.data(), 2, half.size(), f) == half.size();
    if (f) fclose(f);
    if (!whole) fprintf(stderr, "cannot read %s\n", name.c_str());
    return whole;
  }
};
HD float fromFile(unsigned short v) {  // film.cu keeps the root of what is above 1
  const float x = __half2float(__ushort_as_half(v));
  return x > 1 ? x * x : x;
}
__global__ void kUnpack(const unsigned short* s, float4* o, size_t n) {
  const size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i >= n) return;
  s += 4 * i;
  o[i] = make_float4(fromFile(s[0]), fromFile(s[1]), fromFile(s[2]), 1 - fromFile(s[3]));  // as kBehind wants it: how much is hidden; and as Look::longer does
}

static std::map<int, std::vector<double>> table(const std::string& name, int columns) {  // lines of numbers; the first is the frame
  std::map<int, std::vector<double>> all;
  FILE* f = fopen(name.c_str(), "r");
  char line[1024];
  while (f && fgets(line, sizeof line, f)) {
    std::vector<double> v;
    char *at = line, *end;
    for (double x = strtod(at, &end); end != at; x = strtod(at, &end)) v.push_back(x), at = end;
    if (int(v.size()) >= columns) all[int(v[0])] = v;
  }
  if (f) fclose(f);
  if (all.empty()) fprintf(stderr, "nothing in %s\n", name.c_str()), exit(1);
  return all;
}
static std::vector<int> frames(int n, char** arg) {
  std::vector<int> all;
  for (int i = 0; i < n; i++) {
    int from, to, step = 1;
    const int k = sscanf(arg[i], "%d-%d/%d", &from, &to, &step);
    for (int f = from; k > 0 && f <= (k == 1 ? from : to); f += step) all.push_back(f);
  }
  return all;
}
static CamPose poseOf(const std::vector<double>& v) {
  auto at = [&](int i) { return f3(float(v[i]), float(v[i + 1]), float(v[i + 2])); };
  return {at(3), at(6), at(9), at(12), float(v[15])};
}
static CamPose between(const CamPose& a, const CamPose& b, float f) {
  return {lerp3(a.p, b.p, f), normalize(lerp3(a.r, b.r, f)), normalize(lerp3(a.u, b.u, f)), normalize(lerp3(a.f, b.f, f)), a.tanv + (b.tanv - a.tanv) * f};
}

// Where the clock of the film runs much faster than it should, what takes a second in reality is over from one picture to the next, and would flicker. There
// the shutter stays open for longer: each picture is a mean of those around it. Before that they are turned to where this one's camera sees the same gas, which
// by then flies on evenly, out of the middle of the station (0, 0, 0)
struct Near {
  CamPose c;
  float t, weight;     // s after the reactor went; and how much of it goes into the mean
  const float4* light;
};
__global__ void kMean(const Near* near, int many, int w, int h, float4* out) {  // the first one: the picture itself
  const int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
  if (x >= w || y >= h) return;
  const CamPose& c = near[0].c;
  const float half = .5f * h;
  const float3 way = c.f + c.r * ((x + .5f - .5f * w) / half * c.tanv) + c.u * ((half - y - .5f) / half * c.tanv), p = c.p - way * dot(c.p, c.f);  // on a plane through the middle
  float4 sum = make_float4(0, 0, 0, 0);
  float all = 0;
  for (int k = 0; k < many; k++) {
    const Near& o = near[k];
    const float3 q = p * (o.t / near[0].t) - o.c.p;
    const float deep = dot(q, o.c.f) * o.c.tanv / half, u = dot(q, o.c.r) / deep + .5f * w - .5f, v = half - dot(q, o.c.u) / deep - .5f;
    const int i = int(floorf(u)), j = int(floorf(v));
    if (deep <= 0 || (k > 0 && (i < 0 || j < 0 || i + 1 >= w || j + 1 >= h))) continue;
    const float a = u - i, b = v - j;
    const float4* l = o.light + size_t(w) * min(max(j, 0), h - 2) + min(max(i, 0), w - 2);
    const float4 at = k == 0 ? o.light[size_t(w) * y + x] : (l[0] * (1 - a) + l[1] * a) * (1 - b) + (l[w] * (1 - a) + l[w + 1] * a) * b;
    sum = sum + at * o.weight, all += o.weight;
  }
  out[size_t(w) * y + x] = sum * (1 / all);
}
struct Shutter {
  static constexpr double FAST[2] = {8, 18}, OPEN = 3;  // so many times faster than in reality: from here on, and from there on fully, over that many pictures to either side
  const std::map<int, std::vector<double>>& camera;
  std::string in;
  int w = 0, h = 0;  // of the pictures
  std::map<int, Buf<float4>> kept;
  Buf<unsigned short> packed;
  Buf<Near> list;
  bool load(int k) {  // frame k, unless it is there already
    if (kept.count(k)) return true;
    char name[32];
    snprintf(name, sizeof name, "/l_%05d.half", k);
    if (!camera.count(k) || access((in + name).c_str(), R_OK)) return false;
    Light l;
    if (!l.load(in + name)) return false;
    const size_t n = size_t(l.w) * l.h;
    w = l.w, h = l.h, packed.up(l.half), kept[k].need(n);
    kUnpack<<<int((n + 255) / 256), 256>>>(packed.p, kept[k].p, n);
    return true;
  }
  double open(int k) const {  // for how many pictures to either side, about
    if (!camera.count(k - 1) || !camera.count(k + 1) || camera.at(k + 1)[1] <= camera.at(k - 1)[1]) return 0;
    const double fast = (camera.at(k + 1)[2] - camera.at(k - 1)[2]) / (camera.at(k + 1)[1] - camera.at(k - 1)[1]), x = std::clamp((fast - FAST[0]) / (FAST[1] - FAST[0]), 0., 1.);
    return OPEN * x * x * (3 - 2 * x);
  }
  bool expose(int k, Buf<float4>& picture) {
    const double wide = open(k);
    const int reach = int(ceil(2.2 * wide));
    for (auto q = kept.begin(); q != kept.end();)
      if (abs(q->first - k) > reach + 1) q->second.free(), q = kept.erase(q);
      else q++;
    if (!load(k)) return false;
    std::vector<Near> all;
    for (int o = 0; o <= 2 * reach; o++) {
      const int n = k + (o + 1) / 2 * (o % 2 ? 1 : -1);
      if (load(n)) all.push_back({poseOf(camera.at(n)), float(camera.at(n)[2]), o ? float(exp(-.5 * (n - k) * (n - k) / (wide * wide))) : 1.f, kept[n].p});
    }
    picture.need(size_t(w) * h), list.up(all);
    kMean<<<dim3((w + 15) / 16, (h + 15) / 16), dim3(16, 16)>>>(list.p, int(all.size()), w, h, picture.p);
    return true;
  }
};

static int measure(const std::string& in, const std::vector<int>& which) {
  constexpr double TOP[] = {.05, .5, 2, 5, 10, 25, 50};
  std::vector<std::string> says(which.size());
  std::atomic<size_t> next{0};
  std::atomic<bool> bad{false};
  const auto work = [&] {
    for (size_t n; !bad && (n = next++) < which.size();) {
      char name[32];
      snprintf(name, sizeof name, "/l_%05d.half", which[n]);
      Light l;
      if (!l.load(in + name)) return void(bad = true);
      std::vector<float> lums(size_t(l.w) * l.h);
      double sum = 0, on = 0;
      for (size_t i = 0; i < lums.size(); i++) {
        const float q = lums[i] = lum(f3(fromFile(l.half[4 * i]), fromFile(l.half[4 * i + 1]), fromFile(l.half[4 * i + 2])));
        if (fromFile(l.half[4 * i + 3]) < .5f) sum += log2(q + 1e-3), on++;
      }
      std::sort(lums.begin(), lums.end(), [](float a, float b) { return a > b; });
      char one[32];
      snprintf(one, sizeof one, "%d %.4f", which[n], sum / std::max(on, 1.)), says[n] = one;
      for (double t : TOP) snprintf(one, sizeof one, " %.5g", lums[size_t(t / 100 * lums.size())]), says[n] += one;
    }
  };
  std::vector<std::thread> at;
  for (unsigned n = 0; n < std::clamp(std::thread::hardware_concurrency(), 1u, 12u); n++) at.emplace_back(work);
  for (std::thread& t : at) t.join();
  if (bad) return 1;
  for (const std::string& s : says) printf("%s\n", s.c_str());
  return 0;
}

int main(int argc, char** argv) {
  if (argc >= 4 && !strcmp(argv[1], "-measure")) return measure(argv[2], frames(argc - 3, argv + 3));
  if (argc < 6) return fprintf(stderr, "print OUT_DIR CAMERA LENS IN_DIR FIRST-LAST | print -measure IN_DIR FIRST-LAST\n"), 1;
  const std::string out = argv[1], in = argv[4];
  const auto camera = table(argv[2], 16), iris = table(argv[3], 2);
  Shutter shutter{camera, in};
  Buf<float4> picture;
  Splat stars;
  Post post;
  Star star;
  std::deque<std::future<void>> saving;  // while the next one is worked out
  for (int k : frames(argc - 5, argv + 5)) {
    char name[32];
    snprintf(name, sizeof name, "/f_%05d.png", k);
    if (access((out + name).c_str(), R_OK) == 0) continue;
    if (!camera.count(k) || !iris.count(k) || !shutter.expose(k, picture)) return fprintf(stderr, "frame %d: no light, camera or lens\n", k), 1;
    const int w = shutter.w, h = shutter.h;
    CamPath path;
    const CamPose now = poseOf(camera.at(k)), last = camera.count(k - 1) ? poseOf(camera.at(k - 1)) : now, next = camera.count(k + 1) ? poseOf(camera.at(k + 1)) : now;
    for (int j = 0; j < CAM_TS; j++) {  // it moves while the shutter is open, 1/60 s: 0.4 of the time from one frame to the next
      const float ahead = (float(j) / (CAM_TS - 1) - .5f) * .4f;
      path.c[j] = between(now, ahead < 0 ? last : next, fabsf(ahead));
    }
    const std::vector<double>& set = iris.at(k);  // see above
    constexpr int SS = 3, STARS = 60000;  // the film's stars
    stars.clear(w, h, SS);
    kStars<<<(STARS + 255) / 256, 256>>>(path, stars.b.p, w * SS, h * SS, STARS, .26f * float(h) / 1080 * h / 1080 * (set.size() > 12 ? float(set[12]) : 1));
    kBehind<<<dim3((w + 15) / 16, (h + 15) / 16), dim3(16, 16)>>>(picture.p, w, h, stars.b.p, SS);
    Look look;
    look.exposure = float(set[1]);
    if (set.size() > 2) look.bloom = float(set[2]);
    if (set.size() > 3) look.print = float(set[3]);
    if (set.size() > 4) look.rich = float(set[4]);
    if (set.size() > 5) look.deep = float(set[5]);
    if (set.size() > 6) look.warm = float(set[6]);
    if (set.size() > 7) look.grain = float(set[7]);
    if (set.size() > 8) look.halo = float(set[8]);
    if (set.size() > 9) look.own = float(set[9]);
    if (set.size() > 10) look.turns = float(set[10]);
    if (set.size() > 11) look.star = float(set[11]);
    if (set.size() > 14) look.both = float(set[13]), look.longer = float(set[14]);
    if (set.size() > 15) look.soft = float(set[15]);
    if (set.size() > 16) look.faint = float(set[16]);
    if (set.size() > 17) look.local = float(set[17]);
    post.run(picture.p, w, h, look, k, false, look.star > 0 ? star.around(picture.p, w, h) : nullptr);
    if (saving.size() >= 8) saving.front().get(), saving.pop_front();
    saving.push_back(std::async(std::launch::async, [w, h, to = out + name, rgb = post.h8] { writePNG(to, w, h, rgb.data(), false); }));
  }
  return 0;
}
