"""Synthetic bead stack for confocal / widefield validation of PSF Distiller.
usage: make_synthetic_beads.py {confocal|widefield} out.tif
Truth: Gaussian core (FWHM xy/z) blurred by a 100 nm bead; widefield adds an out-of-focus haze component."""
import sys, numpy as np, tifffile
mode, out = sys.argv[1], sys.argv[2]
rng = np.random.default_rng(11)
W = H = 384; D = 90; px = 60.0; pz = 150.0; R = 50.0           # nm; 100 nm beads
FXY, FZ = (250.0, 700.0) if mode == 'confocal' else (280.0, 900.0)
vol = np.zeros((D, H, W), np.float32)
def add(x, y, z, amp, comp):
    for f_xy, f_z, a in comp:
        sx = np.sqrt((f_xy / 2.3548) ** 2 + R ** 2 / 5) / px
        sz = np.sqrt((f_z / 2.3548) ** 2 + R ** 2 / 5) / pz
        x0, x1 = int(max(0, x - 5 * sx)), int(min(W, x + 5 * sx + 1)); y0, y1 = int(max(0, y - 5 * sx)), int(min(H, y + 5 * sx + 1))
        z0, z1 = int(max(0, z - 5 * sz)), int(min(D, z + 5 * sz + 1))
        zz, yy, xx = np.mgrid[z0:z1, y0:y1, x0:x1]
        vol[z0:z1, y0:y1, x0:x1] += amp * a * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * sx ** 2) - (zz - z) ** 2 / (2 * sz ** 2))
comp = [(FXY, FZ, 1.0)] if mode == 'confocal' else [(FXY, FZ, 1.0), (5 * FXY, 4 * FZ, 0.02)]
pts = []
while len(pts) < 60:
    x, y, z = rng.uniform(25, W - 25), rng.uniform(25, H - 25), rng.uniform(25, D - 25)
    if all(abs(x - a) > 36 or abs(y - b) > 36 or abs(z - c) > 25 for a, b, c in pts): pts.append((x, y, z))
for i, (x, y, z) in enumerate(pts):
    a = 1500 * rng.uniform(0.8, 1.25)
    add(x, y, z, a, comp)
    if i < 5: add(x + 3, y, z, a, comp)                         # doublets
for _ in range(4): add(rng.uniform(1, 5), rng.uniform(30, H - 30), rng.uniform(20, D - 20), 1500, comp)
img = np.clip(rng.poisson(vol + 100) + rng.normal(0, 3, vol.shape), 0, 65535).astype(np.uint16)
tifffile.imwrite(out, img[:, None], imagej=True, resolution=(1000 / px, 1000 / px), metadata=dict(spacing=pz / 1000, unit='micron', axes='ZCYX'))
print(mode, 'true core FWHM xy/z', FXY, FZ, 'bead-blurred', np.hypot(FXY, 0.5266 * 2 * R), np.hypot(FZ, 0.5266 * 2 * R))
