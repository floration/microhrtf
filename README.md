# nanohrtf

A smaller, faster, leaner take on [gghrtf](https://github.com/mikejsavage/gghrtf): binauralizes mono
sources with the same SADIE II HRIR set, the same bilinear interpolation and the same click-free
crossfades. Spectrally it is indistinguishable from gghrtf — measured, not assumed — and it repairs
the interaural timing errors in the upstream data (see below).

```cpp
nhListener listener = { .pos = { 0, 0, 0 }, .forward = { 0, 0, -1 }, .up = { 0, 1, 0 } };
nhSource source = { };                       // one per sound, zero-initialized
nh_binauralize( listener, &source, pos, gain, mono, num_frames, stereo );      // overwrite
nh_binauralize_mix( listener, &source, pos, gain, mono, num_frames, bus );     // or add into a bus
```

Add `nanohrtf.cpp` to your build, with `nanohrtf.h`, `nanohrtf_core.inl` and the data headers
next to it. Needs C++17. Build options:

- 48 kHz is the default; for 44.1 kHz use `-DNH_DATA_HEADER='"nanohrtf_data_44100Hz.h"'`.
  `nh_sample_rate()` tells you which one is baked in.
- On x86 the core is compiled for SSE2, AVX2 and AVX-512 + VNNI and the fastest one the CPU
  supports is chosen on first use, so no `-march` flag is needed. `nh_instruction_set()` reports
  the choice. `-DNH_NO_DISPATCH` builds only for the instruction set the compiler targets;
  `-DNH_NO_SIMD` builds plain scalar code. ARM builds use NEON.

## Compared with gghrtf

Measured on a 2.1 GHz Xeon (shared 2-core cloud VM), both libraries built with the same flags
(`g++ -O2`, no `-march`, no LTO or fast-math), best of 25 runs pinned to one core. "AVX2" figures
force nanohrtf's AVX2 path on the same machine to stand in for CPUs without AVX-512.

| | gghrtf | nanohrtf |
|---|---|---|
| Compiled size (code + data) | 261 KB | 155 KB |
| Data per direction | 130 B | 66 B |
| Memory per source | 1,832 B | 980 B |
| Moving source, 256-frame calls | 79 ns/frame | 5.3 (AVX-512) / 11 (AVX2) ns/frame |
| Static source, 1024-frame calls | 62 ns/frame | 2.5 / 4.5 ns/frame |
| Moving source, 64-frame calls | 125 ns/frame | 14 / 21 ns/frame |
| Moving sources per CPU core at 48 kHz | ~240–290 | ~3,000 (AVX2) / ~4,800 (AVX-512) |
| Spectral difference vs gghrtf | — | 0.11 dB typical, 0.39 dB worst |
| Timing (ITD) between nearby directions | jumps up to ~200 µs | smooth |
| Added latency | none | none |
| Source code | ~250 lines, 1 file | ~940 lines, 3 files |

gghrtf is far simpler and reproduces OpenAL Soft exactly; nanohrtf trades code size for speed,
memory, repaired timing and a mix-into-bus API. gghrtf at `-O3 -march=native` only improves to
~45–70 ns/frame: its per-sample ring buffer can't be vectorized. Not measured on ARM.

## Speed versus the previous nanohrtf

Geometric mean over static and moving sources at 64, 256 and 1024-frame calls (full table below):

| Build | CPU | Speedup |
|---|---|---|
| default (`g++ -O2` / `clang++ -O2`) | AVX-512 + VNNI | 4.0x / 2.7x |
| default | AVX2 | 2.6x / 2.5x |
| default | SSE2 only | 1.7x |
| `-march=x86-64-v3` (old version already used AVX2 floats) | AVX-512 + VNNI | 1.8x (clang) |
| `-march=x86-64-v3` | AVX2 | 1.8x (g++) / 1.5x (clang) |
| ARM NEON | — | not measured (no ARM hardware here) |

Where the time went and what changed:

- **16-bit integer convolution on x86.** Each call's input is scaled to the full int16 range
  (block floating point) and the filter to int16, then convolved with `pmaddwd` (or VNNI
  `vpdpwssd` on AVX-512), which does twice the multiply-adds per instruction and per load of a
  float FMA. Rounding stays 78 dB below the signal; output still matches gghrtf at −46 dB, which is
  set by the 8-bit HRIR storage as before.
- **Register-blocked kernel.** Four taps stay in registers and each input vector loaded feeds up to
  four of the eight output accumulators, so the kernel is bound by arithmetic, not loads (before,
  it ran at ~55% of peak, held back by unaligned loads). Accumulators are named variables, because
  GCC spilled the array form to the stack.
- **Runtime dispatch,** so default builds use AVX2 or AVX-512 instead of SSE2.
- **Less per-call work.** The previous call's filter is cached in `nhSource` (it is the fade-out
  filter), so a moving source builds one filter per call instead of two and a static one none.
  Quantization is fused into the single pass that applies gain and delay, the input peak is found
  once per call for both ears, filter building is vectorized and no longer calls `exp2f`/`lrintf`
  or divides, and call edges use the fast kernel wherever at least 40% of its work is real.

The trade-off is 268 more bytes per source (the cached filter) and ~15 KB more code for the three
x86 cores. On CPUs with only AVX2, a build that already used `-march=x86-64-v3` gains less than 2x:
without VNNI every 16-bit multiply-add needs a separate add, and those compete for the same
execution ports, capping the integer kernel at ~1.5–2x the float one.

## Is it transparent?

Every scenario was rendered through both libraries and compared: static sources in 2000
directions, and moving sources with changing gain at call sizes of 1, 17, 64, 256, 480 and 1024
frames.

- **The code alone:** with the HRIRs left uncompressed, the float (scalar/NEON) path matches gghrtf
  at −84 dB; the x86 16-bit path is −78 dB from the float path.
- **Spectra (8-bit HRIR storage), 2000 directions:** per-ear ERB-band level error p99 0.11 dB,
  max 0.39 dB; interaural level error max 0.44 dB. Commonly cited audibility threshold: ~1 dB.
- **Timing:** intentionally different where the upstream delays were wrong (next section).
- Built with `tools/make_data.py --keep-delays`, it matches gghrtf outright: −46 dB broadband
  for static and moving sources, at both sample rates and on every code path (scalar, SSE2,
  AVX2, AVX-512).

## Repaired interaural timing

The upstream onset delays (OpenAL Soft's `Default HRTF.mhr`, from SADIE II) contain onset-detection
errors: whole patches of directions sit 5–11 samples (100–240 µs) off their neighbours. A real
head's arrival time changes by at most ~0.4 samples per 2°, so these steps are impossible, and they
make the ITD jump or reverse as a source moves. `tools/make_data.py` keeps every plausible
neighbour-to-neighbour delay step, replaces the impossible ones with the local slope (or a fitted
spherical-head model's slope between the 15° elevation rings), and rebuilds the field by least
squares. Only the delay bytes change; the filters are untouched.

How we know it's better rather than just smoother:

- **Cone-of-confusion consistency** (an independent physical check: directions with the same
  lateral angle should share an ITD): spread within 10° lateral bins drops from 81 µs to 27 µs
  (much of what remains is the bin width itself).
- **Plausible size:** maximum onset ITD drops from ~800 µs to ~700 µs, in line with a dummy head.
- **Rendered output**, static source swept in 0.5° steps, ITD measured by cross-correlation:

  | Elevation | gghrtf | nanohrtf |
  |---|---|---|
  | 0° | jumps 184 µs within 6° of centre; drops ~200 µs near 96° | rises smoothly to ~840 µs and back |
  | −40° | 200 µs jump at 42–48°; a 200 µs glitch at 150° | smooth, monotone |
  | departure from a smooth curve, p99 | 35–95 µs | 10–21 µs (≈ the 1-sample delay rounding both share) |

## Storage

Each 64-tap HRIR is stored as int8 on a square-law scale (tap = s·q|q|) with a per-HRIR log2 scale
byte. Small late taps get finer steps, which is why 8 bits reach ~0.1 dB. I also tried fewer taps
(48), a 4° azimuth grid and PCA (32 components); they cost 1.3–5.9 dB (p99 band error), so the
2° × 15° grid and all 64 taps are kept.

## Behaviour differences

- Onset delays are repaired (above); use `--keep-delays` to get gghrtf's exactly.
- Negative gains phase-invert the source; gghrtf silently drops them.
- NaN or infinite input never produces NaN/inf output or corrupts the source (gghrtf propagates it).
- Under `-ffast-math`, both libraries shift by the same amount (delay rounding flips at a few
  directions); nanohrtf still tracks gghrtf built with the same flags at −46 dB.

## Files

- `nanohrtf.h`, `nanohrtf.cpp`: the library; `nanohrtf_core.inl`: the processing core, which
  `nanohrtf.cpp` includes once per instruction set
- `nanohrtf_data_48000Hz.h`, `nanohrtf_data_44100Hz.h`: generated HRIR tables
- `tools/make_data.py [--keep-delays] gghrtf_data_<rate>Hz.h > nanohrtf_data_<rate>Hz.h`: the
  generator (needs numpy and scipy; only to regenerate, the tables are already included)
- `tests/`: `robust.cpp` (edge cases: call sizes, silence, tiny/huge/NaN input, gains, geometry;
  passes on every path under AddressSanitizer + UBSan), `compare.cpp` + `analyze.py` (accuracy vs
  gghrtf), `itd_sweep.cpp` + `itd_sweep.py` (rendered ITD curves), `bench.cpp`, `many.cpp` (speed).
  The gghrtf comparisons build against a gghrtf checkout with its `gghrtf_data.h` in place; compile
  `gghrtf.cpp` as C++17 (it clashes with `std::lerp` in C++20 with libstdc++). Add
  `-DNH_FORCE_ISA=1|2|4` to test the SSE2, AVX2 or AVX-512 core on a machine that has them.

## Full benchmark versus the previous nanohrtf (ns per frame, one source)

| Build, CPU | Source | 64-frame calls | 256 | 1024 |
|---|---|---|---|---|
| g++ -O2, AVX-512 | static | 31 → 6.6 | 16.5 → 4.0 | 13.2 → 3.1 |
| | moving | 55 → 14.4 | 18.8 → 5.3 | 11.5 → 3.1 |
| g++ -O2, AVX2 | static | 26 → 9.0 | 12.9 → 5.1 | 11.5 → 4.3 |
| | moving | 49 → 20 | 20 → 7.7 | 12.5 → 4.9 |
| g++ -O2, SSE2 only | static | 36 → 20 | 18.4 → 9.8 | 13.0 → 8.6 |
| | moving | 48 → 27 | 18.4 → 11.1 | 11.4 → 7.3 |
| clang++ -O2, AVX-512 | static | 18.7 → 6.1 | 11.0 → 3.9 | 8.9 → 3.1 |
| | moving | 36 → 16 | 15.2 → 6.1 | 10.2 → 3.6 |
| clang++ -O2, AVX2 | static | 17.7 → 6.9 | 10.7 → 4.1 | 9.0 → 3.5 |
| | moving | 37 → 17 | 15.7 → 6.4 | 10.3 → 4.1 |
| clang++ -O2 -march=x86-64-v3, AVX2 | static | 12.0 → 7.1 | 6.4 → 4.4 | 5.0 → 3.7 |
| | moving | 26 → 16 | 9.8 → 6.9 | 5.8 → 4.3 |
| g++ -O2 -march=x86-64-v3, AVX2 | static | 20.7 → 9.0 | 9.1 → 5.1 | 6.4 → 4.3 |
| | moving | 39 → 20 | 14.3 → 7.8 | 7.7 → 5.0 |

## License

The HRIR data is from the SADIE II database via OpenAL Soft (Apache-2.0). The code here was written
fresh; it reproduces gghrtf's/OpenAL Soft's interpolation and crossfade behaviour, which is
LGPL-2.1+ in those projects, so check that against your licensing needs.
