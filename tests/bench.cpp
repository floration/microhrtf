#include "gghrtf.h"
#include "nanohrtf.h"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>
template <class F> double timeit(F f, int frames) {
  f(); double best = 1e30;
  for (int rep = 0; rep < 25; rep++) {
    auto t0 = std::chrono::steady_clock::now(); f();
    best = std::min(best, std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / frames);
  }
  return best;
}
int main() {
  const int TOTAL = 1024 * 96;
  std::vector<float> in(TOTAL), out(TOTAL * 2);
  for (int i = 0; i < TOTAL; i++) in[i] = std::sin(i * 0.01f) * 0.3f;
  gghListener gl = {{0, 0, 0}, {0, 0, -1}, {0, 1, 0}}; nhListener nl = {{0, 0, 0}, {0, 0, -1}, {0, 1, 0}};
  printf("%-8s %-6s %12s %12s %8s\n", "source", "call", "gghrtf ns/f", "nanohrtf ns/f", "speedup");
  for (int moving = 0; moving < 2; moving++)
    for (int blk : {64, 256, 1024}) {
      auto run_g = [&] { gghSourceState s = {}; for (int i = 0; i < TOTAL; i += blk) { float a = moving ? i * 1e-4f : 0.5f;
        ggh_binauralize(gl, &s, {std::sin(a), 0.2f, -std::cos(a)}, 1.0f, &in[i], blk, &out[2 * i]); } };
      auto run_n = [&] { nhSource s = {}; for (int i = 0; i < TOTAL; i += blk) { float a = moving ? i * 1e-4f : 0.5f;
        nh_binauralize(nl, &s, {std::sin(a), 0.2f, -std::cos(a)}, 1.0f, &in[i], blk, &out[2 * i]); } };
      double g = timeit(run_g, TOTAL), n = timeit(run_n, TOTAL);
      printf("%-8s %-6d %12.2f %12.2f %7.1fx\n", moving ? "moving" : "static", blk, g, n, g / n);
    }
}
