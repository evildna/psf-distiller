"""Synthetic thick-2p bead stack with known, depth-dependent Gaussian PSF (validation data for PSF_Distiller_2P)."""
import numpy as np, tifffile, pandas as pd
rng = np.random.default_rng(7)
W = H = 256; D = 400; px = 100.0; pz = 500.0; R = 100.0       # nm; 200 nm beads
fxy = lambda d: 360 + 0.8 * d                                  # true FWHM (nm) vs depth (um)
fz = lambda d: 1350 + 6.0 * d
vol = np.zeros((D, H, W), np.float32); rows = []
def add(x, y, z, amp, kind):
    d = z * pz / 1000
    sx = np.sqrt((fxy(d) / 2.3548) ** 2 + R ** 2 / 5) / px     # bead blur as variance R^2/5
    sz = np.sqrt((fz(d) / 2.3548) ** 2 + R ** 2 / 5) / pz
    x0, x1 = int(max(0, x - 6 * sx)), int(min(W, x + 6 * sx + 1)); y0, y1 = int(max(0, y - 6 * sx)), int(min(H, y + 6 * sx + 1))
    z0, z1 = int(max(0, z - 6 * sz)), int(min(D, z + 6 * sz + 1))
    zz, yy, xx = np.mgrid[z0:z1, y0:y1, x0:x1]
    vol[z0:z1, y0:y1, x0:x1] += amp * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * sx ** 2) - (zz - z) ** 2 / (2 * sz ** 2))
    rows.append(dict(x=x, y=y, z=z, depth_um=d, amp=amp, kind=kind, true_fwhm_xy=fxy(d), true_fwhm_z=fz(d)))
amp0 = lambda z: 2500 * np.exp(-(z * pz / 1000) / 150)          # 150 um attenuation length
pts = []
while len(pts) < 160:
    x, y, z = rng.uniform(20, W - 20), rng.uniform(20, H - 20), rng.uniform(15, D - 15)
    if all(abs(x - a) > 34 or abs(y - b) > 34 or abs(z - c) > 28 for a, b, c in pts): pts.append((x, y, z))
kinds = ['single'] * len(pts)
for i in range(8): kinds[i] = 'doublet'
for i in range(8, 14): kinds[i] = 'neighbour'
for i in range(14, 17): kinds[i] = 'saturated'
for (x, y, z), k in zip(pts, kinds):
    a = amp0(z) * rng.uniform(0.8, 1.25) * (3 if k == 'saturated' else 1)
    add(x, y, z, a, k)
    if k == 'doublet': add(x + 2, y, z, a, 'doublet_partner')
    if k == 'neighbour': add(x + 12, y, z, a * 0.8, 'neighbour_partner')
for _ in range(6): add(rng.uniform(1, 4), rng.uniform(20, H - 20), rng.uniform(20, D - 20), 1500, 'edge')
img = np.clip(rng.poisson(vol + 20), 0, 4095).astype(np.uint16)  # bg 20 photons, 12-bit
tifffile.imwrite('synthetic_2p_beads.tif', img[:, None], imagej=True, resolution=(1000 / px, 1000 / px),
                 metadata=dict(spacing=pz / 1000, unit='micron', axes='ZCYX'))
pd.DataFrame(rows).to_csv('synthetic_truth.csv', index=False)
