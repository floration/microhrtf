# Reads sweep.f32 from ./itd_sweep and prints rendered ITD curves for gghrtf vs nanohrtf.
import numpy as np
from scipy.ndimage import median_filter
N = 2048
x = np.fromfile('sweep.f32', dtype=np.float32).reshape(3, 720, 2, N, 2)[..., 256:, :].astype(np.float64)

def itd(s):  # interaural delay from cross-correlation below 1.5 kHz, 16x upsampled, in us
    L = np.fft.rfft(s[:, 0], 8192); R = np.fft.rfft(s[:, 1], 8192); f = np.fft.rfftfreq(8192, 1 / 48000)
    X = R * np.conj(L); X[f > 1500] = 0
    c = np.roll(np.fft.irfft(X, 8192 * 16), 8192 * 8)
    return (np.argmax(c) - 8192 * 8) / 16 / 48000 * 1e6

az = np.arange(720) * 0.5 - 180
for k, elv in enumerate((0, -40, 20)):
    print(f"elevation {elv:+d}: ITD (us) at azimuth 0..180, every 6 deg")
    for lib, name in ((0, 'gghrtf  '), (1, 'nanohrtf')):
        v = np.array([itd(x[k, i, lib]) for i in range(720)])
        dev = np.abs(v - median_filter(v, size=33, mode='wrap'))
        print(f"  {name}: " + ' '.join(f"{t:.0f}" for t in v[(az >= 0) & (az <= 180)][::12]))
        print(f"            departure from smooth curve: p99 {np.percentile(dev, 99):.0f} us, max {dev.max():.0f} us")
