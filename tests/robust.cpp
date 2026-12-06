// Build: g++ -std=c++17 -O2 -I.. robust.cpp ../nanohrtf.cpp (add -fsanitize=address,undefined, or -DNH_FORCE_ISA=1|2|4)
// Edge cases: odd and huge call sizes, silence, tiny/huge/negative gains and amplitudes, NaN/Inf
// input, gain 0, source at the listener, poles, and mix == write + add.
#include "nanohrtf.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
static int fails = 0;
#define CHECK(c, msg) do { if (!(c)) { printf("FAIL: %s\n", msg); fails++; } } while (0)
static bool finite(const std::vector<float>& v) { for (float x : v) if (!std::isfinite(x)) return false; return true; }
static double rms(const std::vector<float>& v) { double s = 0; for (float x : v) s += double(x) * x; return std::sqrt(s / v.size()); }
int main() {
  nhListener L = {{0, 0, 0}, {0, 0, -1}, {0, 1, 0}};
  srand(7);
  std::vector<float> in(300000); for (auto& x : in) x = rand() / float(RAND_MAX) - 0.5f;
  // 1. call sizes, chunked vs one call must agree (static source => identical)
  for (int sz : {1, 3, 7, 63, 64, 65, 127, 128, 129, 255, 1000, 4097}) {
    std::vector<float> a(2 * 20000), b(2 * 20000);
    nhSource s1 = {}, s2 = {};
    nh_binauralize(L, &s1, {1, 0.3f, -0.5f}, 0.8f, in.data(), 20000, a.data());
    for (int i = 0; i < 20000; i += sz) nh_binauralize(L, &s2, {1, 0.3f, -0.5f}, 0.8f, in.data() + i, std::min(sz, 20000 - i), b.data() + 2 * i);
    double d = 0; for (size_t i = 0; i < a.size(); i++) d = std::fmax(d, std::fabs(a[i] - b[i]));
    char m[64]; snprintf(m, 64, "chunk size %d matches one call (max diff %.2g)", sz, d); CHECK(d < 1e-4 * 1.0, m);
  }
  // 2. one huge call
  { std::vector<float> o(2 * in.size()); nhSource s = {}; nh_binauralize(L, &s, {0, 0, -1}, 1, in.data(), in.size(), o.data()); CHECK(finite(o) && rms(o) > 0.05, "300000-frame call"); }
  // 3. amplitudes: output scales linearly from 1e-30 to 1e30
  for (double amp : {1e-30, 1e-10, 1.0, 1e10, 1e30}) {
    std::vector<float> x(4096), o(8192), r(8192); for (int i = 0; i < 4096; i++) x[i] = float(in[i] * amp);
    nhSource s = {}, t = {}; nh_binauralize(L, &s, {1, 0, 0}, 1, x.data(), 4096, o.data()); nh_binauralize(L, &t, {1, 0, 0}, 1, in.data(), 4096, r.data());
    double ratio = rms(o) / rms(r) / amp; char m[64]; snprintf(m, 64, "amplitude %g scales linearly (ratio %.6f)", amp, ratio);
    CHECK(finite(o) && std::fabs(ratio - 1) < 1e-3, m);
  }
  // 4. denormal / silent input -> silence, no NaN
  { std::vector<float> x(512, 1e-41f), o(1024); nhSource s = {}; nh_binauralize(L, &s, {1, 0, 0}, 1, x.data(), 512, o.data()); CHECK(finite(o), "denormal input stays finite"); }
  { std::vector<float> x(512, 0.f), o(1024, 5.f); nhSource s = {}; nh_binauralize(L, &s, {1, 0, 0}, 1, x.data(), 512, o.data()); CHECK(rms(o) == 0, "silence in, silence out"); }
  // 5. NaN / Inf input: no NaN/Inf output, and the source recovers afterwards
  for (float bad : {NAN, INFINITY}) {
    std::vector<float> x(in.begin(), in.begin() + 512), o(1024); x[100] = bad; nhSource s = {};
    nh_binauralize(L, &s, {1, 0, 0}, 1, x.data(), 512, o.data()); CHECK(finite(o), "nan/inf input gives finite output");
    nh_binauralize(L, &s, {1, 0, 0}, 1, in.data(), 512, o.data()); CHECK(finite(o) && rms(o) > 0.05, "recovers after nan/inf");
  }
  // 6. gains: negative inverts, zero silences (after the fade), huge gain finite
  { std::vector<float> p(2048), n(2048); nhSource a = {}, b = {}; nh_binauralize(L, &a, {0, 1, 0}, 0.5f, in.data(), 1024, p.data()); nh_binauralize(L, &b, {0, 1, 0}, -0.5f, in.data(), 1024, n.data());
    double d = 0; for (int i = 0; i < 2048; i++) d = std::fmax(d, std::fabs(p[i] + n[i])); CHECK(d < 1e-5, "negative gain phase-inverts"); }
  { std::vector<float> o(2048); nhSource s = {}; nh_binauralize(L, &s, {0, 1, 0}, 0, in.data(), 1024, o.data()); CHECK(rms(o) == 0, "gain 0 is silent"); }
  { std::vector<float> o(2048); nhSource s = {}; nh_binauralize(L, &s, {0, 1, 0}, 1e30f, in.data(), 1024, o.data()); CHECK(finite(o), "huge gain stays finite"); }
  // 7. degenerate geometry
  for (nhVec3 p : {nhVec3{0, 0, 0}, nhVec3{0, 5, 0}, nhVec3{0, -5, 0}, nhVec3{0, 0, 1e-30f}}) {
    std::vector<float> o(2048); nhSource s = {}; nh_binauralize(L, &s, p, 1, in.data(), 1024, o.data()); CHECK(finite(o) && rms(o) > 0.01, "degenerate position");
  }
  // 8. mix == write + add, while moving with fades
  { std::vector<float> w(2048), m(2048, 0.25f); nhSource a = {}, b = {};
    for (int c = 0; c < 4; c++) { nh_binauralize(L, &a, {std::sin(c * 0.3f), 0, -std::cos(c * 0.3f)}, 1, in.data() + 256 * c, 256, w.data() + 512 * c);
      nh_binauralize_mix(L, &b, {std::sin(c * 0.3f), 0, -std::cos(c * 0.3f)}, 1, in.data() + 256 * c, 256, m.data() + 512 * c); }
    double d = 0; for (int i = 0; i < 2048; i++) d = std::fmax(d, std::fabs(m[i] - 0.25f - w[i])); CHECK(d < 1e-6, "mix equals write plus add"); }
  printf("%s: %d failures (path: %s)\n", fails ? "FAILED" : "all edge cases passed", fails, nh_instruction_set());
  return fails != 0;
}
