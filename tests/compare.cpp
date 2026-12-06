// Renders identical scenes through gghrtf and nanohrtf and dumps both outputs.
#include "gghrtf.h"
#include "nanohrtf.h"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <random>
static void dump(const char* name, const std::vector<float>& v) { FILE* f = fopen(name, "wb"); fwrite(v.data(), 4, v.size(), f); fclose(f); }
int main() {
  std::mt19937 rng(1);
  std::normal_distribution<float> nd(0, 0.25f);
  const gghListener gl = {{0, 0, 0}, {0, 0, -1}, {0, 1, 0}};
  const nhListener nl = {{0, 0, 0}, {0, 0, -1}, {0, 1, 0}};
  // 1) static directions: 2000 random directions (Fibonacci sphere), 4096 samples of noise each
  {
    const int ND = 2000, N = 4096;
    std::vector<float> in(N); for (auto& x : in) x = nd(rng);
    std::vector<float> a(ND * N * 2), b(ND * N * 2), dirs(ND * 3);
    for (int i = 0; i < ND; i++) {
      float y = 1 - 2 * (i + 0.5f) / ND, r = std::sqrt(1 - y * y), ph = i * 2.39996323f;
      float x = r * std::cos(ph), z = r * std::sin(ph);
      dirs[3 * i] = x; dirs[3 * i + 1] = y; dirs[3 * i + 2] = z;
      gghSourceState gs = {}; nhSource ns = {};
      ggh_binauralize(gl, &gs, {x, y, z}, 1.0f, in.data(), N, &a[size_t(i) * N * 2]);
      nh_binauralize(nl, &ns, {x, y, z}, 1.0f, in.data(), N, &b[size_t(i) * N * 2]);
    }
    dump("static_in.f32", in); dump("static_gg.f32", a); dump("static_nh.f32", b); dump("static_dirs.f32", dirs);
  }
  // 2) moving sources with various call sizes, noise and a sine sweep, 3D wandering path
  for (int blk : {1, 17, 64, 256, 480, 1024}) {
    const int N = 48000 * 4;
    std::vector<float> in(N);
    for (int i = 0; i < N; i++) in[i] = (i < N / 2) ? nd(rng) : 0.4f * std::sin(2 * 3.14159265f * (100.0f * std::pow(160.0f, (i - N / 2) / float(N / 2))) * (i - N / 2) / 48000.0f);
    std::vector<float> a(N * 2), b(N * 2);
    gghSourceState gs = {}; nhSource ns = {};
    for (int s = 0; s < N; s += blk) {
      int n = std::min(blk, N - s);
      float t = s / 48000.0f;
      float az = t * 2 * 3.14159265f / 3.0f, el = 1.2f * std::sin(t * 0.9f);
      float x = std::cos(el) * std::sin(az), y = std::sin(el), z = -std::cos(el) * std::cos(az);
      float g = 0.6f + 0.4f * std::sin(t * 3.0f);
      ggh_binauralize(gl, &gs, {2 * x, 2 * y, 2 * z}, g, &in[s], n, &a[s * 2]);
      nh_binauralize(nl, &ns, {2 * x, 2 * y, 2 * z}, g, &in[s], n, &b[s * 2]);
    }
    char fa[64], fb[64]; snprintf(fa, 64, "move%d_gg.f32", blk); snprintf(fb, 64, "move%d_nh.f32", blk);
    dump(fa, a); dump(fb, b);
  }
  // 3) edge cases: zero frames, source at listener, exact poles, gain 0, mix variant equals write+add
  {
    float in[300], o1[600], o2[600];
    for (int i = 0; i < 300; i++) in[i] = nd(rng);
    nhSource s1 = {}, s2 = {};
    nh_binauralize(nl, &s1, {0, 0, 0}, 1, in, 0, o1);
    nh_binauralize(nl, &s1, {0, 0, 0}, 1, in, 300, o1);
    nh_binauralize(nl, &s1, {0, 5, 0}, 1, in, 300, o1);
    nh_binauralize(nl, &s1, {0, -5, 0}, 0, in, 300, o1);
    for (float v : o1) if (!std::isfinite(v)) { puts("NONFINITE"); return 1; }
    for (int i = 0; i < 600; i++) o2[i] = 1.0f;
    nh_binauralize(nl, &s2, {1, 0, 0}, 0.7f, in, 300, o1);
    nhSource s3 = {};
    nh_binauralize_mix(nl, &s3, {1, 0, 0}, 0.7f, in, 300, o2);
    double md = 0; for (int i = 0; i < 600; i++) md = std::fmax(md, std::fabs(o2[i] - 1.0f - o1[i]));
    printf("edge cases ok; mix-vs-write max diff %g\n", md);
  }
  printf("sizeof gghSourceState %zu, nhSource %zu\n", sizeof(gghSourceState), sizeof(nhSource));
}
