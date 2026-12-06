// 64 moving sources mixed into one stereo bus, 512-frame callbacks, like a game mixer
#include "gghrtf.h"
#include "nanohrtf.h"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>
int main() {
  const int S = 64, B = 512, CALLS = 400;
  std::vector<float> in(B), bus(B * 2), tmp(B * 2);
  for (int i = 0; i < B; i++) in[i] = std::sin(i * 0.05f);
  std::vector<gghSourceState> gs(S); std::vector<nhSource> ns(S);
  gghListener gl = {{0, 0, 0}, {0, 0, -1}, {0, 1, 0}}; nhListener nl = {{0, 0, 0}, {0, 0, -1}, {0, 1, 0}};
  auto t0 = std::chrono::steady_clock::now();
  for (int c = 0; c < CALLS; c++) { for (auto& v : bus) v = 0;
    for (int s = 0; s < S; s++) { float a = c * 0.01f + s; ggh_binauralize(gl, &gs[s], {std::sin(a), 0.1f, std::cos(a)}, 0.5f, in.data(), B, tmp.data()); for (int i = 0; i < 2 * B; i++) bus[i] += tmp[i]; } }
  double tg = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  t0 = std::chrono::steady_clock::now();
  for (int c = 0; c < CALLS; c++) { for (auto& v : bus) v = 0;
    for (int s = 0; s < S; s++) { float a = c * 0.01f + s; nh_binauralize_mix(nl, &ns[s], {std::sin(a), 0.1f, std::cos(a)}, 0.5f, in.data(), B, bus.data()); } }
  double tn = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  double audio = double(CALLS) * B / 48000.0;
  printf("64 moving sources: gghrtf %.1f%% of one core, nanohrtf %.1f%%  -> %.0f vs %.0f sources per core at 48 kHz\n", 100 * tg / audio, 100 * tn / audio, S * audio / tg, S * audio / tn);
}
