// Static noise source at 0.5-degree azimuth steps (elevations 0, -40, +20) through both renderers;
// writes sweep.f32 for itd_sweep.py, which measures the rendered ITD curves.
#include "gghrtf.h"
#include "nanohrtf.h"
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>
int main() {
  const int N = 2048; std::mt19937 rng(3); std::normal_distribution<float> nd(0, .3f);
  std::vector<float> in(N); for (auto& v : in) v = nd(rng);
  gghListener gl = {{0,0,0},{0,0,-1},{0,1,0}}; nhListener nl = {{0,0,0},{0,0,-1},{0,1,0}};
  FILE* f = fopen("sweep.f32", "wb");
  for (float elv : {0.0f, -40.0f, 20.0f})
    for (int k = 0; k < 720; k++) {
      float az = (k * 0.5f - 180) * 3.14159265f / 180, e = elv * 3.14159265f / 180;
      nhVec3 p = {std::cos(e) * std::sin(az), std::sin(e), -std::cos(e) * std::cos(az)};
      std::vector<float> a(2 * N), b(2 * N); gghSourceState gs = {}; nhSource ns = {};
      ggh_binauralize(gl, &gs, {p.x, p.y, p.z}, 1, in.data(), N, a.data());
      nh_binauralize(nl, &ns, p, 1, in.data(), N, b.data());
      fwrite(a.data(), 4, 2 * N, f); fwrite(b.data(), 4, 2 * N, f);
    }
  fclose(f);
}
