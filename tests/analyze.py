# Compares dumps written by ./compare (run it first in this directory). Prints perceptual error stats.
import numpy as np
SR=48000
def erb_edges():
    erbn=lambda f:21.4*np.log10(1+0.00437*f); inv=lambda e:(10**(e/21.4)-1)/0.00437
    return inv(np.arange(erbn(50),erbn(20000)+1e-9,1.0))
E=erb_edges()
def bands(X,f):
    idx=np.digitize(f,E)-1; out=[]
    for b in range(len(E)-1):
        m=idx==b
        out.append((np.abs(X[...,m])**2).sum(-1))
    return np.stack(out,-1)
def rd(n): return np.fromfile(n,dtype=np.float32)
# --- static
a=rd('static_gg.f32').reshape(2000,4096,2); b=rd('static_nh.f32').reshape(2000,4096,2)
a=a[:,512:].astype(np.float64); b=b[:,512:].astype(np.float64)
f=np.fft.rfftfreq(3584,1/SR)
A=np.fft.rfft(a,axis=1); B=np.fft.rfft(b,axis=1)
PA=bands(np.moveaxis(A,1,-1),f); PB=bands(np.moveaxis(B,1,-1),f)   # (dir, ear, band)
lvl=10*np.log10(PB/PA)
# ignore bands > 40 dB below the louder ear's loudest band at that direction (inaudible)
ref=10*np.log10(PA); top=ref.max(axis=(1,2),keepdims=True)
mask=ref>top-40
e=np.abs(lvl)[mask]
print(f"STATIC 2000 dirs: per-band level diff (dB): mean {e.mean():.3f}  p99 {np.percentile(e,99):.3f}  p99.9 {np.percentile(e,99.9):.3f}  max {e.max():.3f}")
ild_a=10*np.log10(PA[:,0]/PA[:,1]); ild_b=10*np.log10(PB[:,0]/PB[:,1]); m2=mask.all(1)
de=np.abs(ild_b-ild_a)[m2]
print(f"   interaural level diff error (dB): p99 {np.percentile(de,99):.3f} max {de.max():.3f}")
# interaural phase/time: cross-spectrum phase difference below 1.5 kHz, energy weighted -> us
lf=(f>80)&(f<1500)
ipa=np.angle(A[:,lf,0]*np.conj(A[:,lf,1])); ipb=np.angle(B[:,lf,0]*np.conj(B[:,lf,1]))
w=np.abs(A[:,lf,0]*A[:,lf,1])
dt=np.angle(np.exp(1j*(ipb-ipa)))/(2*np.pi*f[lf])*1e6
itd=np.abs((dt*w).sum(1)/w.sum(1))
print(f"   interaural time diff error (us, <1.5 kHz): p99 {np.percentile(itd,99):.3f} max {itd.max():.3f}")
snr=10*np.log10((a**2).sum((1,2))/((a-b)**2).sum((1,2)))
print(f"   broadband error-to-signal (dB): median {-np.median(snr):.1f}  worst {-snr.min():.1f}")
# --- moving
print("MOVING source (3D path, gain changes, crossfades every call); per 1024-sample frame & ERB band:")
for blk in (1,17,64,256,480,1024):
    a=rd(f'move{blk}_gg.f32').reshape(-1,2).astype(np.float64); b=rd(f'move{blk}_nh.f32').reshape(-1,2).astype(np.float64)
    fr=1024; hop=512; win=np.hanning(fr)
    nfr=(len(a)-fr)//hop
    fa=np.stack([a[i*hop:i*hop+fr]*win[:,None] for i in range(nfr)]); fd=np.stack([(b-a)[i*hop:i*hop+fr]*win[:,None] for i in range(nfr)])
    ff=np.fft.rfftfreq(fr,1/SR)
    S=bands(np.moveaxis(np.fft.rfft(fa,axis=1),1,-1),ff); D=bands(np.moveaxis(np.fft.rfft(fd,axis=1),1,-1),ff)
    top=S.max(axis=(1,2),keepdims=True); m=(S>top*1e-4)&(S>1e-10)
    r=10*np.log10(np.maximum(D,1e-30)/S)[m]
    snr=10*np.log10((a**2).sum()/((a-b)**2).sum())
    print(f"  call size {blk:5d}: error-to-signal per band: median {np.median(r):6.1f} dB, p99 {np.percentile(r,99):6.1f} dB, max {r.max():6.1f} dB | broadband {-snr:6.1f} dB")
