#!/usr/bin/env python3
"""Convert a gghrtf data header (gghrtf_data_<rate>Hz.h) into nanohrtf's compact table.

Taps: each 64-tap HRIR is stored as int8 on a square-law (sqrt-companded) scale plus one
per-HRIR log2 scale byte: 66 bytes instead of 130, ~0.1 dB p99 ERB-band error.

Delays: the onset delays in the upstream set (OpenAL Soft's Default HRTF.mhr, from SADIE II)
have onset-detection errors: whole patches of directions sit 5-11 samples (100-240 us) off
their neighbours, so the ITD jumps as a source moves across a patch edge. A real head's
arrival time changes by at most ~0.4 samples per 2 degrees, so any larger step between
neighbours is an error. fix_delays() keeps every plausible neighbour-to-neighbour step,
replaces impossible ones with the local slope (azimuth) or a spherical-head model's slope
(elevation, 15 degree spacing), and rebuilds the delay field by least squares.
Pass --keep-delays to keep the upstream delays and match gghrtf exactly.

usage: make_data.py [--keep-delays] gghrtf_data_48000Hz.h > nanohrtf_data_48000Hz.h
requires: numpy, scipy
"""
import math
import re
import sys

import numpy as np
from scipy.optimize import least_squares
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsqr

TAPS = 64
SCALE_STEPS_PER_OCTAVE = 16  # scale = 2^(e/16); e is int8
MAX_AZIMUTH_STEP = 2         # quarter samples; observed natural steps are 0-2, errors 3-46


def parse(path):
    src = open(path).read()
    rate = int(re.search(r"sample_rate = (\d+)", src).group(1))
    head, body = src.split("hrirs[]", 1)
    elevs = [(int(a), int(b)) for a, b in re.findall(r"\{ (\d+), (\d+) \},\n", head)]
    rows = re.findall(r"\{ \{ ([^}]*) \}, (\d+) \}", body)
    hrirs = [([int(v) / 32767.0 for v in taps.split(",")], int(delay)) for taps, delay in rows]
    assert all(len(t) == TAPS for t, _ in hrirs)
    assert sum(n for n, _ in elevs) == len(hrirs)
    return rate, elevs, hrirs


def encode(taps):
    peak = max(abs(v) for v in taps) or 1e-9
    e = math.ceil(math.log2(peak) * SCALE_STEPS_PER_OCTAVE)  # scale >= peak, so |q| <= 127
    assert -128 <= e <= 127
    scale = 2.0 ** (e / SCALE_STEPS_PER_OCTAVE)
    q = []
    for v in taps:
        s = math.copysign(math.sqrt(abs(v) / scale), v)  # inverse of x*|x|
        q.append(max(-127, min(127, round(s * 127))))
    return q, e


def directions(elevs):
    """Unit vectors (right, up, forward) in table order; row r spans -90..90 deg, index 0 = -180 deg."""
    out = []
    for r, (n, _) in enumerate(elevs):
        el = math.radians(-90 + 180 * r / (len(elevs) - 1))
        for i in range(n):
            az = math.radians(i * 360 / n - 180)
            out.append([math.cos(el) * math.sin(az), math.sin(el), math.cos(el) * math.cos(az)])
    return np.array(out)


def sphere_toa(dirs, delays):
    """Arrival time at the left ear of a rigid sphere (Woodworth), fitted to the delays."""
    def model(p):
        a_c, t0, yaw, pitch = p
        ear = np.array([-math.cos(pitch) * math.cos(yaw), math.sin(pitch), math.cos(pitch) * math.sin(yaw)])
        g = np.arccos(np.clip(dirs @ ear, -1, 1))
        return t0 + a_c * np.where(g < np.pi / 2, -np.cos(g), g - np.pi / 2)
    p = least_squares(lambda p: model(p) - delays, [12, 20, 0, 0], loss="soft_l1").x
    return model(p)


def fix_delays(elevs, delays):
    D = np.asarray(delays, dtype=float)  # quarter samples
    N = len(D)
    model = sphere_toa(directions(elevs), D)
    eq = []  # (i, j, expected D[i] - D[j], weight)

    for r, (n, b) in enumerate(elevs):  # azimuth neighbours, 2 degrees apart
        if n < 2:
            continue
        step = np.array([D[b + (i + 1) % n] - D[b + i] for i in range(n)])
        bad = np.abs(step) > MAX_AZIMUTH_STEP
        for i in range(n):
            s = step[i]
            if bad[i]:  # use the slope of the nearest good steps on either side
                near = [step[(i - k) % n] for k in range(1, 8) if not bad[(i - k) % n]][:2]
                near += [step[(i + k) % n] for k in range(1, 8) if not bad[(i + k) % n]][:2]
                s = float(np.mean(near)) if near else 0.0
            eq.append((b + (i + 1) % n, b + i, s, 1.0))

    for r in range(len(elevs) - 1):  # elevation neighbours, 15 degrees apart
        (n, b), (n2, b2) = elevs[r], elevs[r + 1]
        for i in range(n):
            for k in (range(n2) if n == 1 else [round(i * n2 / n) % n2 if n2 > 1 else 0]):
                a, c = b2 + k, b + i
                expect = model[a] - model[c]
                step = D[a] - D[c]
                eq.append((a, c, step if abs(step - expect) <= 12 else expect, 0.3))

    lam = 0.02  # weak pull towards the original values fixes the overall level
    I = np.array([e[0] for e in eq]); J = np.array([e[1] for e in eq])
    G = np.array([e[2] for e in eq]); Wt = np.array([e[3] for e in eq]); M = len(eq)
    A = coo_matrix((np.r_[Wt, -Wt, np.full(N, lam)],
                    (np.r_[np.arange(M), np.arange(M), M + np.arange(N)], np.r_[I, J, np.arange(N)])),
                   shape=(M + N, N)).tocsr()
    F = lsqr(A, np.r_[Wt * G, lam * D], atol=1e-12, btol=1e-12, iter_lim=200000)[0]
    F -= np.median(F - D)  # keep the typical latency unchanged
    return [int(v) for v in np.clip(np.round(F), 0, 255)]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    keep = "--keep-delays" in sys.argv
    rate, elevs, hrirs = parse(args[0])
    delays = [d for _, d in hrirs] if keep else fix_delays(elevs, [d for _, d in hrirs])
    out = sys.stdout
    out.write("// generated by tools/make_data.py from gghrtf's data -- do not edit\n")
    out.write("// HRIR data: SADIE II database via OpenAL Soft, Apache-2.0\n")
    out.write("// onset delays: " + ("upstream, unmodified\n" if keep else "upstream onset-detection errors repaired\n"))
    out.write(f"static constexpr uint32_t kSampleRate = {rate};\n")
    out.write(f"static constexpr unsigned kMaxDelayQ = {max(delays)}; // 6.2 fixed point\n\n")
    out.write("static constexpr struct { uint16_t count, base; } kElevations[] = {\n")
    for n, base in elevs:
        out.write(f"\t{{ {n}, {base} }},\n")
    out.write("};\n\n")
    out.write("static constexpr nhPackedHRIR kHRIRs[] = {\n")
    for (taps, _), delay in zip(hrirs, delays):
        q, e = encode(taps)
        out.write("{{" + ",".join(map(str, q)) + f"}},{delay},{e}}},\n")
    out.write("};\n")


if __name__ == "__main__":
    main()
