# PSF Distiller — Fiji/ImageJ plugin for bead Z-stacks (two-photon, confocal, widefield, custom)

Version 0.3.0. Single-file ImageJ 1.x plugin (Java-8 source; compiled and tested against ij-1.54f, headless).

Layout: `src/` plugin source, `dist/` prebuilt jar, `macros/` batch macro, `test/` synthetic validation.

New in 0.3.0: **Widefield** mode and a **Custom** mode (you enter the expected lateral and axial FWHM, for STED, light sheet, spinning disk or anything else). The menu entry is now **Plugins › PSF Tools › PSF Distiller**.
Since 0.2.0: Confocal_1P mode (emission wavelength and pinhole in Airy units), and a `maxBrightPct` option to keep only dimmer beads (rejects unresolved aggregates).

## Modes
| Mode | Expected FWHM used for box size, merging and "too narrow" rejection |
|---|---|
| Two-photon | Zipfel 2003 (excitation λ) |
| Confocal_1P | Zeiss CLSM limits, interpolated by pinhole (AU) |
| Widefield | 0.51·λem/NA lateral; 0.88·λem/(n − √(n² − NA²)) axial (λem = Emission_wavelength, or 1.1 × excitation if 0) |
| Custom | `Custom_FWHM_xy` and `Custom_FWHM_z` that you enter |

The expected FWHM only steers detection and QC; the reported PSF always comes from your beads. Widefield and other non-Gaussian PSFs (haze, side lobes) are measured as the width of the Gaussian-fitted central profile. In batch macros use e.g. `mode=Widefield emission_wavelength=520`.

## Install
1. Copy `dist/PSF_Distiller_2P.jar` into `Fiji.app/plugins/` and restart Fiji. Menu entry: **Plugins › PSF Tools › PSF Distiller**.
2. Alternative: open the `.java` in Fiji and use **Plugins › Compile and Run…**.

## Build and test
With `ij.jar` (1.54f) in the repository root:

```sh
mkdir -p build
javac --release 8 -cp ij.jar -d build src/PSF_Distiller_2P.java test/RunTest.java test/RunProps.java
cd build
python3 ../test/make_synthetic_2p_beads.py   # needs numpy, pandas, tifffile
java -Djava.awt.headless=true -cp ../ij.jar:. RunTest synthetic_2p_beads.tif out 50 0
```

## Use (Leica .lif/.lof/.xlef, Nikon .nd2)
1. Open the bead stack with **File › Import › Bio-Formats**: View stack with = Hyperstack, select the series. Voxel size is read from the Bio-Formats calibration.
2. Check **Image › Properties**: Z must be "slices", not "frames". Leica XYZ series and Nikon ND2 Z-stacks normally import correctly.
3. Run the plugin. Enter the excitation wavelength, NA and immersion RI. The NA and RI are pre-filled from Leica/Nikon metadata when found (best effort; verify them).
4. For thick samples, set **Depth_bin** (e.g. 25–50 µm). The plugin then distils one PSF per depth range.
5. For several files or series, use the batch macro. It loops over all series with ≥5 slices in a folder and writes one output folder per series.

### Instrument notes
- **Slice_1_is_surface**: on upright 2p systems (Leica SP8/Stellaris DIVE, Nikon A1R MP / AX R MP), check how the stack was acquired. If slice 1 is the deepest plane, untick this box. Without it the depth axis is inverted.
- **Surface_offset**: the nominal depth of slice 1 below the sample surface, when the stack does not start at the surface.
- **Axial_scale** (focal-shift correction) changes only the reported depth (nominal → physical).
  - The PSF itself stays on the acquisition grid, so it matches data recorded with the same nominal z-step.
  - Water-dipping objectives in tissue are close to 1.0. Oil objectives into aqueous samples are about 0.8–0.9.
- **Saturation_value = 0 (auto)**: 255 for 8-bit data. For 16-bit data it is 1023, 4095 or 16383 if the stack maximum hits exactly one of those ADC ceilings, otherwise 65535.
  - Leica HyD photon-counting data do not clip, but pile-up is non-linear at high count rates. Keep bead count rates moderate.
- **Undersampling**: thick-tissue stacks are often taken at 1–5 µm z-steps, which undersamples the 2p axial PSF. The plugin warns if Δz > FWHM_z/2 or Δxy > FWHM_xy/2.
  - For deconvolution PSFs, acquire a dedicated bead stack with Δz ≤ FWHM_z/3 at the same objective, wavelength, zoom and correction-collar setting.

## Algorithm
1. **Detection.** Per-slice Gaussian smoothing (σ in px) and [1 2 1]/4 axial smoothing, streamed with a small slice cache, so memory use is about the raw stack size. 3D local maxima are kept above the per-slice median + k·(1.4826·MAD).
2. **Merging and neighbour rejection.** Maxima are merged within an ellipsoid of merge_radius × the theoretical FWHM. A bead is rejected as *neighbour* if another maximum brighter than neighbour_fraction × its amplitude lies inside the PSF box.
3. **Per-bead QC.**
   - *edge*: the box does not fit inside the stack.
   - *saturated*: any core voxel is at or above the saturation level.
   - *fit failed*, or *too narrow* (< 0.5 × theory; hot pixels).
   - *intensity outlier*: log integrated intensity, after a linear depth detrend within the bin, outside ±k·MAD (catches doublets and aggregates).
   - *shape outlier*: FWHM outside ±k·MAD on any axis.
4. **Sub-voxel centre.** Iterative centroid, then one refinement step from 1D Gaussian fits to line profiles. Each bead is re-centred with separable Keys cubic interpolation (a = −0.5).
5. **Averaging.** Local background (median of the box shell) is subtracted from each bead, each bead is normalised to unit sum, and the beads are averaged (mean or median) per depth bin. Then: shell background removed, negatives clipped, optional radial symmetrisation, optional Richardson–Lucy removal of the bead (partial-volume sampled sphere), and the PSF is normalised to unit sum.
6. **Theory** (Zipfel, Williams & Webb, Nat Biotechnol 2003): ω_xy = 0.320λ/(√2·NA) for NA ≤ 0.7 and 0.325λ/(√2·NA^0.91) for NA > 0.7; ω_z = 0.532λ/√2 · 1/(n − √(n² − NA²)); FWHM = 2√ln2 · ω. For λ = 920 nm, NA 1.0, n 1.33 this gives 352 nm lateral and 1272 nm axial.
7. **Bead-size correction** (reported, when RL is off): FWHM_corr = √(FWHM² − (0.5266·D)²). The term 0.5266·D is the Gaussian-equivalent FWHM of a uniform sphere (σ² = R²/5).

## Outputs (shown, and saved if Output_folder is set)
- `PSF_<image>_C<ch>_<from>-<to>um.tif`: 32-bit unit-sum PSF per depth bin. The calibration matches the input, the origin is at the PSF centre, and the provenance is stored in the Info property.
- `*_PSF_beads.csv`: one row per bead with position, depth, background, integrated and peak intensity, FWHM x/y/z, bin and status/rejection reason.
- `*_PSF_summary.csv`: per bin.
  - N beads and the FWHM of the averaged PSF.
  - Bead-corrected FWHM, and per-bead median ± SD.
  - Theory values, and relative brightness (the attenuation curve).
- `FWHM_lateral/axial_vs_depth` plots and an XY/XZ QC montage (gamma 0.5, XZ at physical aspect ratio).
- An overlay on the input stack: green = accepted, red = rejected; the ROI name carries the reason.
- `*_PSF_params.txt`: every parameter, plus the counts per rejection reason.

## Validation on synthetic ground truth
Generator: [make_synthetic_2p_beads.py](test/make_synthetic_2p_beads.py); headless runner: [RunTest.java](test/RunTest.java).

**Test stack**
- 256×256×400 voxels, 100 × 100 × 500 nm, 200 µm deep.
- True FWHM: 360 + 0.8·d nm lateral and 1350 + 6·d nm axial (d = depth in µm).
- 200 nm beads; intensity attenuation length 150 µm; Poisson noise on a background of 20; 12-bit clipping.
- 143 isolated beads, plus 8 doublets (0.2 µm apart), 6 close pairs (1.2 µm apart), 3 beads at 3× brightness and 6 edge beads.

**Classification and per-bead accuracy**
- All 143 isolated beads were accepted.
- All 12 beads of the close pairs were rejected as neighbours, and all 6 edge beads as edge.
- 7 of 8 doublets were rejected; one was accepted.
- Of the 3 bright beads, the one that actually clipped was rejected as saturated; the other two were rejected as intensity outliers.
- Localisation RMSE: x 8.7, y 3.3, z 14.1 nm.
- Per-bead FWHM / truth (bead-blurred), median: xy 1.003, z 1.005.

**Depth-binned PSFs** ([validation_synthetic.csv](test/validation_synthetic.csv)): the averaged PSF FWHM is within 1 nm laterally and 9 nm axially of the bead-blurred truth in every 50 µm bin. The quadrature bead correction recovers the true lateral FWHM within 1 nm.

RL bead correction (15 iterations) gave lateral FWHMs 6–9 nm (about 2%) below the bead-free truth. Part of this may come from the simulator, which approximates the bead blur as a Gaussian rather than a sphere convolution. Use the quadrature values for reporting widths; use RL only if you want a bead-free PSF for deconvolution.

A single PSF over 0–200 µm (no binning) is a blend: 442 nm lateral and 1858 nm axial, while the per-bead median is 1980 nm axial. A single PSF is therefore not representative of any depth in a thick stack, which is why depth binning matters here.


## Validation of confocal, widefield and custom modes
Generator: [make_synthetic_beads.py](test/make_synthetic_beads.py) (384×384×90, 60 × 60 × 150 nm voxels, 100 nm beads, Poisson noise, doublets and edge beads). Results: [validation_modes.csv](test/validation_modes.csv). Recovered widths are within about 1% of the bead-blurred truth. Run with `RunProps` and a properties file (keys are the `Params` field names, e.g. `mode=2`, `emissionNm=520`, `customXYnm=280`).

## Known limitations
- The validation above uses synthetic PSFs (Gaussian cores; the widefield test adds a broad haze), not real microscope data. The batch macro and the Bio-Formats metadata parsing were not tested, because there is no Fiji/Bio-Formats install in the build environment.
- Strongly aberrated deep PSFs (side lobes, astigmatism) can produce secondary maxima that cause *neighbour* rejections. If more than 50% of beads are rejected this way, the log suggests raising Merge_radius or Neighbour_fraction.
- FWHMs come from 1D Gaussian fits to central line profiles. They describe the core of a non-Gaussian PSF, not its tails.
- In widefield data, noise peaks in the haze are counted as "neighbour" candidates, which triggers a hint; ignore it when the accepted bead count is as expected.
- Assumes square pixels in xy. Radial symmetrisation is off by default, because deep-tissue 2p PSFs are often asymmetric.
- In the lateral plot the theory line can render dark instead of blue (a cosmetic ImageJ Plot quirk; the value is correct).
