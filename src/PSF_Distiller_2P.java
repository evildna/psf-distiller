/*
 * PSF_Distiller_2P.java  --  PSF distiller for bead Z-stacks: two-photon, confocal, widefield, custom FWHM
 *
 * ImageJ 1.x / Fiji plugin. Works on the active image (open Leica .lif/.lof/.xlef or
 * Nikon .nd2 with the Bio-Formats importer as a hyperstack; calibration is taken from it).
 *
 * Pipeline (per channel):
 *   1. Per-slice 2D Gaussian smoothing + [1 2 1]/4 axial smoothing (streamed, low memory)
 *   2. Per-slice robust background / noise (median, MAD) -> 3D local maxima above k*noise
 *   3. Ellipsoidal non-maximum suppression (radius = merge factor x theoretical FWHM)
 *   4. Rejection: edge, neighbour inside PSF box, saturation, fit failure, too narrow
 *      (hot pixel), per-depth-bin intensity outliers (log-intensity detrended vs depth)
 *      and shape (FWHM) outliers
 *   5. Sub-voxel centre: iterative centroid, refined by 1D Gaussian fits
 *   6. Sub-voxel re-centring by separable cubic (Keys, a = -0.5) interpolation
 *   7. Per-bead local background (median of box shell) removed, unit-sum normalisation
 *   8. Mean or median over beads, per depth bin (depth-variant PSF for thick 2p stacks)
 *   9. Optional radial symmetrisation and Richardson-Lucy bead-size correction
 *  10. Output: 32-bit unit-sum PSF stack(s) on the acquisition grid, bead table,
 *      summary table, FWHM-vs-depth plots with Zipfel 2003 2p theory, XY/XZ QC montage,
 *      overlay of accepted/rejected beads on the input image.
 *
 * Theory (Zipfel, Williams & Webb, Nat Biotechnol 21:1369, 2003; 1/e radii of the 2p
 * illumination PSF squared):  w_xy = 0.320 lambda/(sqrt2 NA)          NA <= 0.7
 *                             w_xy = 0.325 lambda/(sqrt2 NA^0.91)     NA >  0.7
 *                             w_z  = 0.532 lambda/sqrt2 * 1/(n - sqrt(n^2 - NA^2))
 *                             FWHM = 2 sqrt(ln2) w
 *
 * Install: copy PSF_Distiller_2P.jar (or this .java -> Plugins > Compile and Run) into
 * Fiji.app/plugins, restart. Menu: Plugins > PSF Tools > PSF Distiller.
 * Macro-recordable (all dialog keys are unique single words).
 *
 * Source kept Java-8 compatible.
 */

import ij.IJ;
import ij.ImagePlus;
import ij.ImageStack;
import ij.Prefs;
import ij.gui.GenericDialog;
import ij.gui.OvalRoi;
import ij.gui.Overlay;
import ij.gui.Plot;
import ij.measure.Calibration;
import ij.measure.CurveFitter;
import ij.measure.ResultsTable;
import ij.plugin.PlugIn;
import ij.plugin.filter.GaussianBlur;
import ij.process.ByteProcessor;
import ij.process.FloatProcessor;
import ij.process.ImageProcessor;

import java.awt.Color;
import java.awt.Font;
import java.io.File;
import java.io.FileWriter;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.TreeMap;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

public class PSF_Distiller_2P implements PlugIn {

    public static final String VERSION = "0.3.0";
    private static final int M = 2;                 // interpolation margin (voxels)
    private static final double SIG2FWHM = 2.0 * Math.sqrt(2.0 * Math.log(2.0));

    // ------------------------------------------------------------------ parameters
    public static class Params {
        public int channel = 1;            // 1-based; 0 = all channels
        public int frame = 1;              // 1-based
        public double pxNm = 100;          // lateral voxel size (nm)
        public double pzNm = 300;          // axial step (nm)
        public int mode = 0;               // 0 = two-photon, 1 = confocal one-photon, 2 = widefield, 3 = custom (user FWHM)
        public double customXYnm = 250;    // custom mode: expected lateral FWHM (nm)
        public double customZnm = 700;     // custom mode: expected axial FWHM (nm)
        public double lambdaNm = 920;      // excitation wavelength (nm)
        public double emissionNm = 0;      // confocal: emission wavelength (nm); 0 = 1.1 x excitation
        public double pinholeAU = 1.0;     // confocal: pinhole diameter in Airy units at the emission wavelength
        public double na = 1.0;
        public double nImm = 1.33;         // refractive index of immersion medium
        public double axialScale = 1.0;    // nominal -> physical depth (focal shift); depth only
        public double beadNm = 200;        // bead diameter (nm)
        public double boxXYum = 0;         // PSF box half width xy (um), 0 = auto (4 x FWHMxy)
        public double boxZum = 0;          // PSF box half width z (um),  0 = auto (4 x FWHMz)
        public double smoothPx = 1.0;      // detection smoothing sigma (px)
        public double kSigma = 6.0;        // detection threshold (noise SD)
        public double nmsFactor = 1.5;     // merge radius (x theoretical FWHM)
        public double neighFrac = 0.05;    // neighbour counts if amp > frac x bead amp
        public double satValue = 0;        // 0 = auto
        public double madK = 3.5;          // outlier threshold (robust SD)
        public double maxBrightPct = 100;  // keep beads up to this percentile of (depth-detrended) brightness; 100 = off
        public double binUm = 0;           // depth bin width (um), 0 = single PSF
        public int minBeads = 5;
        public boolean sliceOneIsSurface = true;
        public double surfaceUm = 0;       // depth of slice 1 below the surface (um, nominal)
        public boolean median = false;
        public boolean symmetrize = false;
        public int rlIter = 0;             // RL bead-size correction iterations (0 = off)
        public int maxBeads = 5000;
        public String outDir = "";
        public boolean show = true;
        public boolean overlay = true;
    }

    public static class Bead {
        public int id, channel;
        public int ix, iy, iz;              // integer peak (0-based)
        public double cx, cy, cz;           // sub-voxel centre (0-based voxel units)
        public double amp;                  // smoothed amplitude above background
        public double bg = Double.NaN, integ = Double.NaN, peak = Double.NaN;
        public double[] fwhmNm = {Double.NaN, Double.NaN, Double.NaN};
        public double depthUm = Double.NaN;
        public String status = "ok";
        public int bin = -1;
        float[] crop;                       // aligned, bg-subtracted, unit-sum
    }

    public static class BinResult {
        public int channel, index, n;
        public double lo, hi;
        public String label;
        public ImagePlus psf;
        public double[] fwhmNm = new double[3];          // of the output PSF
        public double[] corrNm = {Double.NaN, Double.NaN, Double.NaN}; // quadrature bead corr.
        public double[] beadMed = new double[3], beadSd = new double[3];
        public double relBright = Double.NaN;
        public boolean skipped;
    }

    public static class Result {
        public List<Bead> beads = new ArrayList<Bead>();
        public List<BinResult> bins = new ArrayList<BinResult>();
        public double[] theoryNm;
        public String theoryLabel = "theory";
        public ResultsTable beadTable, summaryTable;
        public List<ImagePlus> figures = new ArrayList<ImagePlus>();
        public Map<String, Integer> rejectCounts = new TreeMap<String, Integer>();
        public List<String> warnings = new ArrayList<String>();
    }

    // ------------------------------------------------------------------ PlugIn
    public void run(String arg) {
        ImagePlus imp = IJ.getImage();
        if (imp == null) return;
        if (imp.getBitDepth() == 24) { IJ.error("PSF Distiller", "RGB images are not supported."); return; }
        if (imp.getNSlices() < 5) {
            IJ.error("PSF Distiller", "Need a Z-stack (>= 5 slices). If Z and T are swapped,\n"
                    + "fix with Image > Properties or Image > Hyperstacks > Re-order Hyperstack.");
            return;
        }
        Params p = new Params();
        if (!dialog(imp, p)) return;
        Result r = distill(imp, p);
        if (r == null) return;
        if (p.show) showResult(imp, p, r);
        if (p.outDir != null && p.outDir.trim().length() > 0) save(imp, p, r);
    }

    private boolean dialog(ImagePlus imp, Params p) {
        Calibration cal = imp.getCalibration();
        double f = unitToNm(cal.getUnit());
        boolean calibrated = f > 0 && cal.scaled();
        p.pxNm = calibrated ? Math.abs(cal.pixelWidth) * f : Prefs.get("psfd2p.px", 100);
        p.pzNm = calibrated ? Math.abs(cal.pixelDepth) * f : Prefs.get("psfd2p.pz", 300);
        double[] meta = parseMetadata(imp);
        p.lambdaNm = Prefs.get("psfd2p.lambda", 920);
        p.na = !Double.isNaN(meta[0]) ? meta[0] : Prefs.get("psfd2p.na", 1.0);
        p.nImm = !Double.isNaN(meta[1]) ? meta[1] : Prefs.get("psfd2p.n", 1.33);

        GenericDialog gd = new GenericDialog("PSF Distiller  v" + VERSION);
        gd.addMessage(imp.getTitle() + "   [" + imp.getWidth() + " x " + imp.getHeight() + " x "
                + imp.getNSlices() + " z, " + imp.getNChannels() + " ch, " + imp.getNFrames() + " t]"
                + (calibrated ? "" : "\nWARNING: image is not spatially calibrated - enter voxel size!")
                + (Double.isNaN(meta[0]) ? "" : "\nNA " + meta[0] + " read from metadata (verify)."));
        gd.addNumericField("Channel (0 = all)", Math.min(p.channel, imp.getNChannels()), 0);
        gd.addNumericField("Frame", 1, 0);
        gd.addNumericField("Pixel_size_xy (nm)", p.pxNm, 2);
        gd.addNumericField("Z_step (nm)", p.pzNm, 2);
        gd.addChoice("Mode", MODES, !Double.isNaN(meta[2]) ? "Confocal_1P" : Prefs.get("psfd2p.mode", "Two-photon"));
        gd.addNumericField("Excitation_wavelength (nm)", p.lambdaNm, 0);
        gd.addNumericField("Emission_wavelength (nm, confocal/widefield)", Prefs.get("psfd2p.em", 0), 0);
        gd.addNumericField("Pinhole (AU at emission, confocal)", !Double.isNaN(meta[2]) ? meta[2] : Prefs.get("psfd2p.ph", 1.0), 3);
        gd.addNumericField("Custom_FWHM_xy (nm, custom mode)", Prefs.get("psfd2p.cxy", 250), 0);
        gd.addNumericField("Custom_FWHM_z (nm, custom mode)", Prefs.get("psfd2p.cz", 700), 0);
        gd.addNumericField("Objective_NA", p.na, 3);
        gd.addNumericField("Immersion_RI", p.nImm, 3);
        gd.addNumericField("Axial_scale (focal shift, depth only)", Prefs.get("psfd2p.ascale", 1.0), 3);
        gd.addNumericField("Bead_diameter (nm)", Prefs.get("psfd2p.bead", 200), 0);
        gd.addMessage("Detection / rejection");
        gd.addNumericField("Box_xy_half (um, 0 = auto)", Prefs.get("psfd2p.boxxy", 0), 2);
        gd.addNumericField("Box_z_half (um, 0 = auto)", Prefs.get("psfd2p.boxz", 0), 2);
        gd.addNumericField("Smoothing_sigma (px)", Prefs.get("psfd2p.smooth", 1.0), 2);
        gd.addNumericField("Detection_threshold (noise SD)", Prefs.get("psfd2p.k", 6.0), 1);
        gd.addNumericField("Merge_radius (x FWHM)", Prefs.get("psfd2p.nms", 1.5), 2);
        gd.addNumericField("Neighbour_fraction", Prefs.get("psfd2p.neigh", 0.05), 3);
        gd.addNumericField("Saturation_value (0 = auto)", 0, 0);
        gd.addNumericField("Outlier_MAD_factor", Prefs.get("psfd2p.mad", 3.5), 2);
        gd.addNumericField("Max_brightness_percentile (100 = off)", Prefs.get("psfd2p.bpct", 100), 0);
        gd.addNumericField("Max_beads", Prefs.get("psfd2p.maxb", 5000), 0);
        gd.addMessage("Depth (thick samples)");
        gd.addNumericField("Depth_bin (um, 0 = single PSF)", Prefs.get("psfd2p.bin", 0), 1);
        gd.addNumericField("Min_beads_per_bin", Prefs.get("psfd2p.minb", 5), 0);
        gd.addCheckbox("Slice_1_is_surface (top of sample)", Prefs.get("psfd2p.top", true));
        gd.addNumericField("Surface_offset (um)", Prefs.get("psfd2p.surf", 0), 2);
        gd.addMessage("PSF construction");
        gd.addChoice("Averaging", new String[]{"mean", "median"}, Prefs.get("psfd2p.avg", "mean"));
        gd.addCheckbox("Radial_symmetrize", Prefs.get("psfd2p.sym", false));
        gd.addNumericField("RL_bead_correction_iterations (0 = off)", Prefs.get("psfd2p.rl", 0), 0);
        gd.addCheckbox("Show_overlay on input", true);
        gd.addDirectoryField("Output_folder (empty = do not save)", Prefs.get("psfd2p.out", ""));
        gd.showDialog();
        if (gd.wasCanceled()) return false;

        p.channel = (int) gd.getNextNumber();
        p.frame = (int) gd.getNextNumber();
        p.pxNm = gd.getNextNumber();
        p.pzNm = gd.getNextNumber();
        p.mode = modeIndex(gd.getNextChoice());
        p.lambdaNm = gd.getNextNumber();
        p.emissionNm = gd.getNextNumber();
        p.pinholeAU = gd.getNextNumber();
        p.customXYnm = gd.getNextNumber();
        p.customZnm = gd.getNextNumber();
        p.na = gd.getNextNumber();
        p.nImm = gd.getNextNumber();
        p.axialScale = gd.getNextNumber();
        p.beadNm = gd.getNextNumber();
        p.boxXYum = gd.getNextNumber();
        p.boxZum = gd.getNextNumber();
        p.smoothPx = gd.getNextNumber();
        p.kSigma = gd.getNextNumber();
        p.nmsFactor = gd.getNextNumber();
        p.neighFrac = gd.getNextNumber();
        p.satValue = gd.getNextNumber();
        p.madK = gd.getNextNumber();
        p.maxBrightPct = gd.getNextNumber();
        p.maxBeads = (int) gd.getNextNumber();
        p.binUm = gd.getNextNumber();
        p.minBeads = (int) gd.getNextNumber();
        p.sliceOneIsSurface = gd.getNextBoolean();
        p.surfaceUm = gd.getNextNumber();
        p.median = gd.getNextChoice().equals("median");
        p.symmetrize = gd.getNextBoolean();
        p.rlIter = (int) gd.getNextNumber();
        p.overlay = gd.getNextBoolean();
        p.outDir = gd.getNextString();
        if (gd.invalidNumber()) { IJ.error("PSF Distiller", "Invalid number in dialog."); return false; }

        Prefs.set("psfd2p.px", p.pxNm); Prefs.set("psfd2p.pz", p.pzNm);
        Prefs.set("psfd2p.mode", MODES[p.mode]); Prefs.set("psfd2p.cxy", p.customXYnm); Prefs.set("psfd2p.cz", p.customZnm); Prefs.set("psfd2p.em", p.emissionNm); Prefs.set("psfd2p.ph", p.pinholeAU);
        Prefs.set("psfd2p.lambda", p.lambdaNm); Prefs.set("psfd2p.na", p.na); Prefs.set("psfd2p.n", p.nImm);
        Prefs.set("psfd2p.ascale", p.axialScale); Prefs.set("psfd2p.bead", p.beadNm);
        Prefs.set("psfd2p.boxxy", p.boxXYum); Prefs.set("psfd2p.boxz", p.boxZum);
        Prefs.set("psfd2p.smooth", p.smoothPx); Prefs.set("psfd2p.k", p.kSigma);
        Prefs.set("psfd2p.nms", p.nmsFactor); Prefs.set("psfd2p.neigh", p.neighFrac);
        Prefs.set("psfd2p.mad", p.madK); Prefs.set("psfd2p.bpct", p.maxBrightPct); Prefs.set("psfd2p.maxb", p.maxBeads);
        Prefs.set("psfd2p.bin", p.binUm); Prefs.set("psfd2p.minb", p.minBeads);
        Prefs.set("psfd2p.top", p.sliceOneIsSurface); Prefs.set("psfd2p.surf", p.surfaceUm);
        Prefs.set("psfd2p.avg", p.median ? "median" : "mean"); Prefs.set("psfd2p.sym", p.symmetrize);
        Prefs.set("psfd2p.rl", p.rlIter); Prefs.set("psfd2p.out", p.outDir);
        return true;
    }

    public static final String[] MODES = {"Two-photon", "Confocal_1P", "Widefield", "Custom"};
    public static String modeName(int m) { return MODES[Math.max(0, Math.min(3, m))]; }
    public static int modeIndex(String s) { for (int i = 0; i < MODES.length; i++) if (MODES[i].equals(s)) return i; return 0; }

    /** Widefield (and detection-limited) theory: 0.51 lambda/NA lateral, 0.88 lambda/(n - sqrt(n^2-NA^2)) axial, at the emission wavelength. */
    public static double[] widefieldFwhmNm(Params p) {
        double em = p.emissionNm > 0 ? p.emissionNm : 1.1 * p.lambdaNm;
        double ax = p.nImm - Math.sqrt(p.nImm * p.nImm - p.na * p.na);
        return new double[]{0.51 * em / p.na, 0.88 * em / ax};
    }

    // ------------------------------------------------------------------ public API
    /** Theoretical FWHM {lateral, axial} (nm) for the selected mode. */
    public static double[] theoryFwhmNm(Params p) {
        if (p.mode == 0) return theoryFwhmNm(p.lambdaNm, p.na, p.nImm);
        if (p.mode == 2) return widefieldFwhmNm(p);
        if (p.mode == 3) return new double[]{p.customXYnm, p.customZnm};
        double[][] b = confocalLimitsNm(p);
        double t = Math.max(0, Math.min(1, (p.pinholeAU - 0.25) / 0.75));   // linear in AU between 0.25 and 1 AU
        return new double[]{b[0][0] + t * (b[1][0] - b[0][0]), b[0][1] + t * (b[1][1] - b[0][1])};
    }

    /** Confocal limits (Wilhelm et al., Zeiss CLSM monograph): {{point pinhole lat, ax}, {wide pinhole lat, ax}} in nm. */
    public static double[][] confocalLimitsNm(Params p) {
        double em = p.emissionNm > 0 ? p.emissionNm : 1.1 * p.lambdaNm, ex = p.lambdaNm;
        double lbar = Math.sqrt(2) * ex * em / Math.sqrt(ex * ex + em * em);
        double ax = p.nImm - Math.sqrt(p.nImm * p.nImm - p.na * p.na);
        return new double[][]{{0.37 * lbar / p.na, 0.64 * lbar / ax}, {0.51 * ex / p.na, 0.88 * ex / ax}};
    }

    public static String theoryName(Params p) {
        if (p.mode == 2) return "widefield theory (0.51 lambda/NA)";
        if (p.mode == 3) return "user-specified FWHM";
        return p.mode == 0 ? "2p theory (Zipfel 2003)" : String.format(Locale.US, "confocal theory, %.2f AU (Zeiss)", p.pinholeAU);
    }

    /** Theoretical 2p FWHM {lateral, axial} in nm (Zipfel 2003). */
    public static double[] theoryFwhmNm(double lambdaNm, double na, double n) {
        double wxy = na <= 0.7 ? 0.320 * lambdaNm / (Math.sqrt(2) * na)
                               : 0.325 * lambdaNm / (Math.sqrt(2) * Math.pow(na, 0.91));
        double wz = 0.532 * lambdaNm / Math.sqrt(2) / (n - Math.sqrt(n * n - na * na));
        double f = 2.0 * Math.sqrt(Math.log(2.0));
        return new double[]{f * wxy, f * wz};
    }

    /** Runs the distiller on one channel (p.channel >= 1) or all channels (p.channel == 0). */
    public static Result distill(ImagePlus imp, Params p) {
        if (p.na >= p.nImm) { IJ.error("PSF Distiller", "NA must be smaller than the immersion RI."); return null; }
        if (p.pxNm <= 0 || p.pzNm <= 0) { IJ.error("PSF Distiller", "Voxel size must be > 0."); return null; }
        int nc = imp.getNChannels();
        p.frame = Math.max(1, Math.min(p.frame, imp.getNFrames()));
        int c0 = p.channel <= 0 ? 1 : Math.min(p.channel, nc), c1 = p.channel <= 0 ? nc : c0;
        Result r = new Result();
        r.theoryNm = theoryFwhmNm(p);
        r.theoryLabel = theoryName(p);
        IJ.log("\\n=== PSF Distiller v" + VERSION + " : " + imp.getTitle() + " ===");
        IJ.log(String.format(Locale.US, "Voxel %.1f x %.1f x %.1f nm | lambda %.0f nm | NA %.3f | n %.3f | bead %.0f nm",
                p.pxNm, p.pxNm, p.pzNm, p.lambdaNm, p.na, p.nImm, p.beadNm));
        IJ.log(String.format(Locale.US, "Mode: %s | theoretical FWHM: lateral %.0f nm, axial %.0f nm",
                modeName(p.mode), r.theoryNm[0], r.theoryNm[1]));
        if (p.mode == 1) {
            double[][] b = confocalLimitsNm(p);
            IJ.log(String.format(Locale.US, "  confocal limits: point pinhole %.0f / %.0f nm, wide pinhole (>=1 AU) %.0f / %.0f nm (lateral / axial); emission %.0f nm, pinhole %.2f AU",
                    b[0][0], b[0][1], b[1][0], b[1][1], p.emissionNm > 0 ? p.emissionNm : 1.1 * p.lambdaNm, p.pinholeAU));
        }
        if (p.mode == 2) IJ.log("NOTE: widefield PSFs have out-of-focus haze and axial side lobes; FWHMs come from Gaussian fits to the central profile (core width). Use small beads, a wide Box_z_half and consider deconvolution-grade stacks (dz <= FWHM_z/3).");
        if (p.mode == 3 && (p.customXYnm <= 0 || p.customZnm <= 0)) { IJ.error("PSF Distiller", "Custom FWHM values must be > 0."); return null; }
        samplingWarnings(p, r);
        for (int c = c0; c <= c1; c++) distillChannel(imp, p, c, r);
        r.beadTable = beadTable(r, p);
        r.summaryTable = summaryTable(r);
        for (int c = c0; c <= c1; c++) {
            ImagePlus pl = depthPlot(r, c, true); if (pl != null) r.figures.add(pl);
            pl = depthPlot(r, c, false); if (pl != null) r.figures.add(pl);
            ImagePlus qc = qcMontage(r, c, p); if (qc != null) r.figures.add(qc);
        }
        return r;
    }

    // ------------------------------------------------------------------ core
    private static void distillChannel(final ImagePlus imp, final Params p, final int c, Result r) {
        final int w = imp.getWidth(), h = imp.getHeight(), d = imp.getNSlices();
        ImageStack st = imp.getStack();
        final ImageProcessor[] ips = new ImageProcessor[d];
        double rawMax = -Double.MAX_VALUE;
        for (int z = 0; z < d; z++) {
            ips[z] = st.getProcessor(imp.getStackIndex(c, z + 1, p.frame));
            for (int i = 0, n = w * h; i < n; i++) { float v = ips[z].getf(i); if (v > rawMax) rawMax = v; }
        }
        double sat = p.satValue > 0 ? p.satValue : autoSaturation(imp.getBitDepth(), rawMax);
        IJ.log(String.format(Locale.US, "--- Channel %d: raw max %.0f, saturation level %s", c, rawMax,
                Double.isInfinite(sat) ? "none" : String.format(Locale.US, "%.0f", sat)));

        final double fxy = r.theoryNm[0] / p.pxNm, fz = r.theoryNm[1] / p.pzNm;     // theory FWHM in px
        final int hx = p.boxXYum > 0 ? (int) Math.round(p.boxXYum * 1000 / p.pxNm) : Math.max(5, (int) Math.round(4 * fxy));
        final int hz = p.boxZum > 0 ? (int) Math.round(p.boxZum * 1000 / p.pzNm) : Math.max(3, (int) Math.round(4 * fz));
        final int nx = 2 * hx + 1, nz = 2 * hz + 1;
        IJ.log(String.format(Locale.US, "PSF box %d x %d x %d voxels (%.2f x %.2f x %.2f um)",
                nx, nx, nz, nx * p.pxNm / 1000, nx * p.pxNm / 1000, nz * p.pzNm / 1000));

        // ---- streamed smoothing with LRU caches
        final Map<Integer, float[]> s2 = lru(7), zs = lru(4);
        final double[] med = new double[d], sig = new double[d];
        Arrays.fill(med, Double.NaN);
        final GaussianBlur gb = new GaussianBlur();
        class Smoother {
            float[] s(int z) {
                z = Math.max(0, Math.min(d - 1, z));
                float[] a = s2.get(z);
                if (a != null) return a;
                FloatProcessor fp = (ips[z] instanceof FloatProcessor) ? (FloatProcessor) ips[z].duplicate()
                                                                        : ips[z].convertToFloatProcessor();
                if (p.smoothPx > 0) gb.blurGaussian(fp, p.smoothPx, p.smoothPx, 0.002);
                a = (float[]) fp.getPixels();
                s2.put(z, a);
                return a;
            }
            float[] zsm(int z) {
                float[] a = zs.get(z);
                if (a != null) return a;
                float[] lo = s(z - 1), mi = s(z), hi = s(z + 1);
                a = new float[w * h];
                for (int i = 0; i < a.length; i++) a[i] = 0.25f * lo[i] + 0.5f * mi[i] + 0.25f * hi[i];
                zs.put(z, a);
                if (Double.isNaN(med[z])) {
                    int step = Math.max(1, (int) Math.sqrt(w * h / 40000.0));
                    int ns = 0; float[] smp = new float[(w / step + 1) * (h / step + 1)];
                    for (int y = 0; y < h; y += step) for (int x = 0; x < w; x += step) smp[ns++] = a[y * w + x];
                    smp = Arrays.copyOf(smp, ns);
                    double[] ms = robust(smp);
                    med[z] = ms[0]; sig[z] = ms[1];
                }
                return a;
            }
        }
        Smoother sm = new Smoother();

        // ---- 3D local maxima
        final double kw = Math.min(p.kSigma, Math.max(4.0, 0.5 * p.kSigma));
        List<Bead> cand = new ArrayList<Bead>();
        boolean capped = false;
        for (int z = 1; z < d - 1 && !capped; z++) {
            if (z % 20 == 0) IJ.showProgress(z, 2 * d);
            float[] zp = sm.zsm(z - 1), zc = sm.zsm(z), zn = sm.zsm(z + 1);
            double tl = med[z] + kw * sig[z], ts = med[z] + p.kSigma * sig[z];
            for (int y = 1; y < h - 1 && !capped; y++) {
                for (int x = 1; x < w - 1; x++) {
                    int i = y * w + x;
                    float v = zc[i];
                    if (v <= tl) continue;
                    boolean isMax = true;
                    for (int dy = -1; dy <= 1 && isMax; dy++)
                        for (int dx = -1; dx <= 1; dx++) {
                            int j = i + dy * w + dx;
                            if (zp[j] > v || zn[j] > v || (j != i && zc[j] > v)) { isMax = false; break; }
                        }
                    if (!isMax) continue;
                    Bead b = new Bead();
                    b.ix = x; b.iy = y; b.iz = z; b.amp = v - med[z]; b.channel = c;
                    b.status = v > ts ? "ok" : "weak";
                    cand.add(b);
                    if (cand.size() > 500000) { capped = true; break; }
                }
            }
        }
        if (capped) r.warnings.add("Channel " + c + ": >500k local maxima - detection threshold too low or very noisy data; scan truncated.");

        // ---- ellipsoidal NMS with spatial hashing
        final double rx = Math.max(1.0, p.nmsFactor * fxy), rz = Math.max(1.0, p.nmsFactor * fz);
        final int csx = (int) Math.ceil(Math.max(rx, hx + M)), csz = (int) Math.ceil(Math.max(rz, hz + M));
        Collections.sort(cand, new Comparator<Bead>() {
            public int compare(Bead a, Bead b) { return Double.compare(b.amp, a.amp); }
        });
        HashMap<Long, List<Bead>> grid = new HashMap<Long, List<Bead>>();
        List<Bead> kept = new ArrayList<Bead>();
        for (Bead b : cand) {
            boolean sup = false;
            int gx = b.ix / csx, gy = b.iy / csx, gz = b.iz / csz;
            outer:
            for (int a = -1; a <= 1; a++) for (int bb = -1; bb <= 1; bb++) for (int cc = -1; cc <= 1; cc++) {
                List<Bead> L = grid.get(key(gx + a, gy + bb, gz + cc));
                if (L == null) continue;
                for (Bead k : L) {
                    double ex = (k.ix - b.ix) / rx, ey = (k.iy - b.iy) / rx, ez = (k.iz - b.iz) / rz;
                    if (ex * ex + ey * ey + ez * ez <= 1.0) { sup = true; break outer; }
                }
            }
            if (sup) continue;
            kept.add(b);
            Long kk = key(gx, gy, gz);
            List<Bead> L = grid.get(kk);
            if (L == null) { L = new ArrayList<Bead>(); grid.put(kk, L); }
            L.add(b);
        }
        List<Bead> beads = new ArrayList<Bead>();
        for (Bead b : kept) if (b.status.equals("ok")) beads.add(b);
        Collections.sort(beads, new Comparator<Bead>() {
            public int compare(Bead a, Bead b) { return a.iz != b.iz ? a.iz - b.iz : (a.iy != b.iy ? a.iy - b.iy : a.ix - b.ix); }
        });
        if (beads.size() > p.maxBeads) {
            List<Bead> sub = new ArrayList<Bead>();
            double stp = beads.size() / (double) p.maxBeads;
            for (int i = 0; i < p.maxBeads; i++) sub.add(beads.get((int) (i * stp)));
            r.warnings.add("Channel " + c + ": " + beads.size() + " beads detected, sub-sampled to " + p.maxBeads + " (evenly in depth).");
            beads = sub;
        }
        IJ.log(String.format(Locale.US, "Local maxima %d -> after merging %d -> bead candidates %d", cand.size(), kept.size(), beads.size()));
        int id0 = r.beads.size();
        for (int i = 0; i < beads.size(); i++) beads.get(i).id = id0 + i + 1;

        // ---- neighbour rejection
        for (Bead b : beads) {
            int gx = b.ix / csx, gy = b.iy / csx, gz = b.iz / csz;
            outer:
            for (int a = -1; a <= 1; a++) for (int bb = -1; bb <= 1; bb++) for (int cc = -1; cc <= 1; cc++) {
                List<Bead> L = grid.get(key(gx + a, gy + bb, gz + cc));
                if (L == null) continue;
                for (Bead k : L) {
                    if (k == b) continue;
                    if (Math.abs(k.ix - b.ix) <= hx + M && Math.abs(k.iy - b.iy) <= hx + M
                            && Math.abs(k.iz - b.iz) <= hz + M && k.amp > p.neighFrac * b.amp) {
                        b.status = "neighbour"; break outer;
                    }
                }
            }
        }

        // ---- per-bead extraction
        final int wxy = Math.max(1, (int) Math.round(0.75 * fxy)), wz = Math.max(1, (int) Math.round(0.75 * fz));
        Vol vol = new Vol(ips, w, h, d);
        int cnt = 0;
        for (Bead b : beads) {
            if (++cnt % 50 == 0) IJ.showProgress(d + cnt * d / Math.max(1, beads.size()), 2 * d);
            if (!b.status.equals("ok")) continue;
            processBead(b, vol, p, r.theoryNm, hx, hz, wxy, wz, sat);
            if (b.status.equals("ok")) {
                double zpos = p.sliceOneIsSurface ? b.cz : (d - 1 - b.cz);
                b.depthUm = (zpos * p.pzNm / 1000.0 + p.surfaceUm) * p.axialScale;
            }
        }
        IJ.showProgress(1.0);

        // ---- depth bins
        double dmin = Double.MAX_VALUE, dmax = -Double.MAX_VALUE;
        for (Bead b : beads) if (b.status.equals("ok")) { dmin = Math.min(dmin, b.depthUm); dmax = Math.max(dmax, b.depthUm); }
        if (dmin > dmax) {
            r.beads.addAll(beads);
            countRejects(beads, r);
            r.warnings.add("Channel " + c + ": no usable beads.");
            IJ.log("Channel " + c + ": no usable beads.");
            return;
        }
        int nBins = 1; double lo0 = dmin, bw = Math.max(1e-9, dmax - dmin + 1e-9);
        if (p.binUm > 0) {
            bw = p.binUm;
            lo0 = Math.floor(dmin / bw) * bw;
            nBins = (int) Math.floor((dmax - lo0) / bw) + 1;
        }
        List<List<Bead>> binned = new ArrayList<List<Bead>>();
        for (int i = 0; i < nBins; i++) binned.add(new ArrayList<Bead>());
        for (Bead b : beads) if (b.status.equals("ok")) {
            int bi = p.binUm > 0 ? (int) Math.floor((b.depthUm - lo0) / bw) : 0;
            bi = Math.max(0, Math.min(nBins - 1, bi));
            b.bin = bi + 1;
            binned.get(bi).add(b);
        }
        double globalMedI = Double.NaN;
        {
            List<Double> all = new ArrayList<Double>();
            for (Bead b : beads) if (b.status.equals("ok")) all.add(b.integ);
            if (!all.isEmpty()) globalMedI = medianD(all);
        }

        for (int bi = 0; bi < nBins; bi++) {
            List<Bead> L = binned.get(bi);
            rejectOutliers(L, p);
            List<Bead> ok = new ArrayList<Bead>();
            for (Bead b : L) if (b.status.equals("ok")) ok.add(b);
            BinResult br = new BinResult();
            br.channel = c; br.index = bi + 1; br.n = ok.size();
            br.lo = p.binUm > 0 ? lo0 + bi * bw : dmin;
            br.hi = p.binUm > 0 ? lo0 + (bi + 1) * bw : dmax;
            br.label = String.format(Locale.US, "C%d_%.0f-%.0fum", c, br.lo, br.hi);
            for (int a = 0; a < 3; a++) {
                List<Double> v = new ArrayList<Double>();
                for (Bead b : ok) v.add(b.fwhmNm[a]);
                br.beadMed[a] = v.isEmpty() ? Double.NaN : medianD(v);
                br.beadSd[a] = v.size() < 2 ? Double.NaN : sdD(v);
            }
            if (!ok.isEmpty()) {
                List<Double> v = new ArrayList<Double>();
                for (Bead b : ok) v.add(b.integ);
                br.relBright = medianD(v) / globalMedI;
            }
            if (ok.size() < p.minBeads) {
                br.skipped = true;
                Arrays.fill(br.fwhmNm, Double.NaN);
                r.bins.add(br);
                IJ.log(String.format(Locale.US, "Bin %s: %d beads < min %d -> skipped", br.label, ok.size(), p.minBeads));
                continue;
            }
            float[] psf = average(ok, nx * nx * nz, p.median);
            psf = postProcess(psf, nx, nz, p);
            double[][] f = measurePsf(psf, nx, nz, hx, hz);
            for (int a = 0; a < 3; a++) br.fwhmNm[a] = f[a][0] * (a < 2 ? p.pxNm : p.pzNm);
            if (p.rlIter <= 0 && p.beadNm > 0) {
                double bq = 0.5266 * p.beadNm;   // FWHM-equivalent of a uniform sphere: 2.3548 * R/sqrt(5)
                for (int a = 0; a < 3; a++) {
                    double v = br.fwhmNm[a] * br.fwhmNm[a] - bq * bq;
                    br.corrNm[a] = v > 0 ? Math.sqrt(v) : Double.NaN;
                }
            }
            ImagePlus pi = new ImagePlus("PSF_" + stripExt(imp.getTitle()) + "_" + br.label,
                    toStack(psf, nx, nz));
            Calibration pc = new Calibration();
            pc.pixelWidth = pc.pixelHeight = p.pxNm / 1000.0; pc.pixelDepth = p.pzNm / 1000.0;
            pc.setUnit("micron");
            pc.xOrigin = hx; pc.yOrigin = hx; pc.zOrigin = hz;
            pi.setCalibration(pc);
            pi.setSlice(hz + 1);
            pi.resetDisplayRange();
            pi.setProperty("Info", provenance(imp, p, br, c, r.theoryNm));
            br.psf = pi;
            r.bins.add(br);
            IJ.log(String.format(Locale.US, "Bin %s: %d beads | PSF FWHM x %.0f  y %.0f  z %.0f nm | bead median xy %.0f z %.0f nm",
                    br.label, br.n, br.fwhmNm[0], br.fwhmNm[1], br.fwhmNm[2],
                    0.5 * (br.beadMed[0] + br.beadMed[1]), br.beadMed[2]));
        }
        r.beads.addAll(beads);
        countRejects(beads, r);
    }

    private static void countRejects(List<Bead> beads, Result r) {
        for (Bead b : beads) {
            String k = b.status;
            Integer v = r.rejectCounts.get(k);
            r.rejectCounts.put(k, v == null ? 1 : v + 1);
        }
    }

    /** Sub-voxel localisation, QC and aligned crop for one bead. */
    private static void processBead(Bead b, Vol v, Params p, double[] th, int hx, int hz, int wxy, int wz, double sat) {
        int jx = b.ix, jy = b.iy, jz = b.iz;
        if (!v.fits(jx, jy, jz, hx, hz)) { b.status = "edge"; return; }
        b.bg = shellMedian(v, jx, jy, jz, hx, hz);
        double cx = jx, cy = jy, cz = jz;
        for (int it = 0; it < 3; it++) {
            double sw = 0, sx = 0, sy = 0, sz = 0;
            for (int z = jz - wz; z <= jz + wz; z++) for (int y = jy - wxy; y <= jy + wxy; y++) for (int x = jx - wxy; x <= jx + wxy; x++) {
                double val = v.get(x, y, z) - b.bg;
                if (val <= 0) continue;
                sw += val; sx += val * x; sy += val * y; sz += val * z;
            }
            if (sw <= 0) { b.status = "no signal"; return; }
            cx = sx / sw; cy = sy / sw; cz = sz / sw;
            int nxj = (int) Math.round(cx), nyj = (int) Math.round(cy), nzj = (int) Math.round(cz);
            if (!v.fits(nxj, nyj, nzj, hx, hz)) { b.status = "edge"; return; }
            if (nxj == jx && nyj == jy && nzj == jz) break;
            jx = nxj; jy = nyj; jz = nzj;
        }
        jx = (int) Math.round(cx); jy = (int) Math.round(cy); jz = (int) Math.round(cz);
        // saturation in the core
        for (int z = jz - wz; z <= jz + wz; z++) for (int y = jy - wxy; y <= jy + wxy; y++) for (int x = jx - wxy; x <= jx + wxy; x++)
            if (v.get(x, y, z) >= sat) { b.status = "saturated"; return; }

        int nx = 2 * hx + 1, nz = 2 * hz + 1;
        float[] crop = align(v, jx, jy, jz, cx - jx, cy - jy, cz - jz, hx, hz, b.bg);
        double[][] f = measurePsf(crop, nx, nz, hx, hz);
        // refine centre with Gaussian-fit offsets (one pass)
        if (!Double.isNaN(f[0][1]) && !Double.isNaN(f[1][1]) && !Double.isNaN(f[2][1])
                && Math.abs(f[0][1]) < 1 && Math.abs(f[1][1]) < 1 && Math.abs(f[2][1]) < 1) {
            cx += f[0][1]; cy += f[1][1]; cz += f[2][1];
            jx = (int) Math.round(cx); jy = (int) Math.round(cy); jz = (int) Math.round(cz);
            if (!v.fits(jx, jy, jz, hx, hz)) { b.status = "edge"; return; }
            crop = align(v, jx, jy, jz, cx - jx, cy - jy, cz - jz, hx, hz, b.bg);
            f = measurePsf(crop, nx, nz, hx, hz);
        }
        b.cx = cx; b.cy = cy; b.cz = cz;
        b.fwhmNm[0] = f[0][0] * p.pxNm; b.fwhmNm[1] = f[1][0] * p.pxNm; b.fwhmNm[2] = f[2][0] * p.pzNm;
        double s = 0;
        for (float x : crop) s += x;
        b.integ = s;
        b.peak = crop[(hz * nx + hx) * nx + hx];
        if (s <= 0) { b.status = "no signal"; return; }
        if (Double.isNaN(b.fwhmNm[0]) || Double.isNaN(b.fwhmNm[1]) || Double.isNaN(b.fwhmNm[2])) { b.status = "fit failed"; return; }
        if (b.fwhmNm[0] < 0.5 * th[0] || b.fwhmNm[1] < 0.5 * th[0] || b.fwhmNm[2] < 0.5 * th[1]) { b.status = "too narrow"; return; }
        float inv = (float) (1.0 / s);
        for (int i = 0; i < crop.length; i++) crop[i] *= inv;
        b.crop = crop;
    }

    /** Robust per-bin rejection: log-intensity (detrended vs depth) and FWHM outliers. */
    private static void rejectOutliers(List<Bead> L, Params p) {
        List<Bead> ok = new ArrayList<Bead>();
        for (Bead b : L) if (b.status.equals("ok")) ok.add(b);
        if (ok.size() >= 4) {
            int n = ok.size();
            double mx = 0, my = 0;
            for (Bead b : ok) { mx += b.depthUm; my += Math.log(b.integ); }
            mx /= n; my /= n;
            double sxx = 0, sxy = 0;
            for (Bead b : ok) { double dx = b.depthUm - mx; sxx += dx * dx; sxy += dx * (Math.log(b.integ) - my); }
            double slope = sxx > 0 ? sxy / sxx : 0;
            float[] res = new float[n];
            for (int i = 0; i < n; i++) { Bead b = ok.get(i); res[i] = (float) (Math.log(b.integ) - my - slope * (b.depthUm - mx)); }
            double[] ms = robust(res);
            if (ms[1] > 0) for (int i = 0; i < n; i++)
                if (Math.abs(res[i] - ms[0]) > p.madK * ms[1]) ok.get(i).status = "intensity outlier";
            if (p.maxBrightPct < 100) {          // dense / aggregated samples: keep the dimmer (single-bead) population
                List<Float> keep = new ArrayList<Float>();
                for (int i = 0; i < n; i++) if (ok.get(i).status.equals("ok")) keep.add(res[i]);
                if (keep.size() >= 4) {
                    Collections.sort(keep);
                    float cut = keep.get(Math.min(keep.size() - 1, (int) Math.floor(p.maxBrightPct / 100.0 * (keep.size() - 1))));
                    for (int i = 0; i < n; i++) if (ok.get(i).status.equals("ok") && res[i] > cut) ok.get(i).status = "too bright (aggregate?)";
                }
            }
        }
        for (int a = 0; a < 3; a++) {
            List<Bead> cur = new ArrayList<Bead>();
            for (Bead b : L) if (b.status.equals("ok")) cur.add(b);
            if (cur.size() < 4) break;
            float[] v = new float[cur.size()];
            for (int i = 0; i < v.length; i++) v[i] = (float) cur.get(i).fwhmNm[a];
            double[] ms = robust(v);
            if (ms[1] > 0) for (int i = 0; i < v.length; i++)
                if (Math.abs(v[i] - ms[0]) > p.madK * ms[1]) cur.get(i).status = "shape outlier";
        }
    }

    // ------------------------------------------------------------------ volume helpers
    static class Vol {
        final ImageProcessor[] ips; final int w, h, d;
        Vol(ImageProcessor[] ips, int w, int h, int d) { this.ips = ips; this.w = w; this.h = h; this.d = d; }
        float get(int x, int y, int z) { return ips[z].getf(y * w + x); }
        float getClamped(int x, int y, int z) {
            x = x < 0 ? 0 : (x >= w ? w - 1 : x); y = y < 0 ? 0 : (y >= h ? h - 1 : y); z = z < 0 ? 0 : (z >= d ? d - 1 : z);
            return ips[z].getf(y * w + x);
        }
        boolean fits(int x, int y, int z, int mxy, int mz) {
            return x - mxy >= 0 && x + mxy < w && y - mxy >= 0 && y + mxy < h && z - mz >= 0 && z + mz < d;
        }
    }

    private static double shellMedian(Vol v, int x0, int y0, int z0, int hx, int hz) {
        int n = 0;
        float[] buf = new float[(2 * hx + 1) * (2 * hx + 1) * (2 * hz + 1)];
        for (int dz = -hz; dz <= hz; dz++) for (int dy = -hx; dy <= hx; dy++) for (int dx = -hx; dx <= hx; dx++) {
            if (Math.abs(dx) >= hx - 1 || Math.abs(dy) >= hx - 1 || Math.abs(dz) >= hz)
                buf[n++] = v.get(x0 + dx, y0 + dy, z0 + dz);
        }
        return median(Arrays.copyOf(buf, n));
    }

    private static double shellMedian(float[] a, int nx, int nz) {
        int hx = nx / 2, hz = nz / 2, n = 0;
        float[] buf = new float[a.length];
        for (int z = 0; z < nz; z++) for (int y = 0; y < nx; y++) for (int x = 0; x < nx; x++) {
            if (Math.abs(x - hx) >= hx - 1 || Math.abs(y - hx) >= hx - 1 || Math.abs(z - hz) >= hz)
                buf[n++] = a[(z * nx + y) * nx + x];
        }
        return median(Arrays.copyOf(buf, n));
    }

    /** Keys cubic convolution kernel, a = -0.5. */
    private static double keys(double t) {
        t = Math.abs(t);
        if (t <= 1) return (1.5 * t - 2.5) * t * t + 1;
        if (t < 2) return ((-0.5 * t + 2.5) * t - 4) * t + 2;
        return 0;
    }

    /** Extract a (2hx+1)^2 x (2hz+1) crop centred at (jx+fx, jy+fy, jz+fz), bg subtracted. */
    private static float[] align(Vol v, int jx, int jy, int jz, double fx, double fy, double fz, int hx, int hz, double bg) {
        int nx = 2 * hx + 1, nz = 2 * hz + 1, W = nx + 2 * M, D = nz + 2 * M;
        float[] a = new float[W * W * D];
        for (int z = 0; z < D; z++) for (int y = 0; y < W; y++) for (int x = 0; x < W; x++)
            a[(z * W + y) * W + x] = (float) (v.getClamped(jx - hx - M + x, jy - hx - M + y, jz - hz - M + z) - bg);
        double[] wxw = weights(fx), wyw = weights(fy), wzw = weights(fz);
        int ox = base(fx), oy = base(fy), oz = base(fz);
        // x pass: W x W x D -> nx x W x D
        float[] b = new float[nx * W * D];
        for (int z = 0; z < D; z++) for (int y = 0; y < W; y++) {
            int ra = (z * W + y) * W, rb = (z * W + y) * nx;
            for (int x = 0; x < nx; x++) {
                int s0 = x + M + ox - 1; double s = 0;
                for (int k = 0; k < 4; k++) s += wxw[k] * a[ra + s0 + k];
                b[rb + x] = (float) s;
            }
        }
        // y pass: nx x W x D -> nx x nx x D
        float[] c = new float[nx * nx * D];
        for (int z = 0; z < D; z++) for (int y = 0; y < nx; y++) {
            int s0 = y + M + oy - 1;
            for (int x = 0; x < nx; x++) {
                double s = 0;
                for (int k = 0; k < 4; k++) s += wyw[k] * b[(z * W + s0 + k) * nx + x];
                c[(z * nx + y) * nx + x] = (float) s;
            }
        }
        // z pass: nx x nx x D -> nx x nx x nz
        float[] o = new float[nx * nx * nz];
        int plane = nx * nx;
        for (int z = 0; z < nz; z++) {
            int s0 = z + M + oz - 1;
            for (int i = 0; i < plane; i++) {
                double s = 0;
                for (int k = 0; k < 4; k++) s += wzw[k] * c[(s0 + k) * plane + i];
                o[z * plane + i] = (float) s;
            }
        }
        return o;
    }

    private static int base(double f) { return (int) Math.floor(f); }

    private static double[] weights(double f) {
        double t = f - Math.floor(f);
        return new double[]{keys(t + 1), keys(t), keys(1 - t), keys(2 - t)};
    }

    /** Line-profile Gaussian fits through the box centre. Returns {fwhm_px, centre_px, r2} per axis. */
    private static double[][] measurePsf(float[] a, int nx, int nz, int hx, int hz) {
        double[][] out = new double[3][];
        double[] px = new double[nx], py = new double[nx], pz = new double[nz];
        for (int i = 0; i < nx; i++) { px[i] = a[(hz * nx + hx) * nx + i]; py[i] = a[(hz * nx + i) * nx + hx]; }
        for (int i = 0; i < nz; i++) pz[i] = a[(i * nx + hx) * nx + hx];
        out[0] = fitGauss(px, hx); out[1] = fitGauss(py, hx); out[2] = fitGauss(pz, hz);
        return out;
    }

    private static double[] fitGauss(double[] y, int h) {
        double[] nan = {Double.NaN, Double.NaN, Double.NaN};
        int n = y.length;
        double[] x = new double[n];
        double ymax = -Double.MAX_VALUE, ymin = Double.MAX_VALUE;
        for (int i = 0; i < n; i++) { x[i] = i - h; ymax = Math.max(ymax, y[i]); ymin = Math.min(ymin, y[i]); }
        if (!(ymax > ymin)) return nan;
        // initial width from half-max crossings
        int above = 0;
        for (int i = 0; i < n; i++) if (y[i] - ymin > 0.5 * (ymax - ymin)) above++;
        double s0 = Math.max(0.5, above / SIG2FWHM);
        try {
            CurveFitter cf = new CurveFitter(x, y);
            cf.setStatusAndEsc(null, false);
            cf.setInitialParameters(new double[]{ymin, ymax, 0, s0});
            cf.doFit(CurveFitter.GAUSSIAN);
            double[] pr = cf.getParams();
            double sgm = Math.abs(pr[3]), r2 = cf.getRSquared();
            if (Double.isNaN(sgm) || sgm < 0.2 || sgm > n || Math.abs(pr[2]) > h || r2 < 0.7 || pr[1] <= pr[0]) return nan;
            return new double[]{SIG2FWHM * sgm, pr[2], r2};
        } catch (Exception e) {
            return nan;
        }
    }

    private static float[] average(List<Bead> ok, int len, boolean useMedian) {
        float[] out = new float[len];
        int n = ok.size();
        if (!useMedian) {
            for (Bead b : ok) for (int i = 0; i < len; i++) out[i] += b.crop[i];
            for (int i = 0; i < len; i++) out[i] /= n;
        } else {
            float[] buf = new float[n];
            for (int i = 0; i < len; i++) {
                for (int k = 0; k < n; k++) buf[k] = ok.get(k).crop[i];
                out[i] = (float) median(buf.clone());
            }
        }
        return out;
    }

    private static float[] postProcess(float[] psf, int nx, int nz, Params p) {
        double bg = shellMedian(psf, nx, nz);
        for (int i = 0; i < psf.length; i++) psf[i] = (float) Math.max(0, psf[i] - bg);
        if (p.symmetrize) psf = radialSymmetrize(psf, nx, nz);
        if (p.rlIter > 0 && p.beadNm > 0) psf = rlBeadCorrection(psf, nx, nz, p);
        normalise(psf);
        return psf;
    }

    private static void normalise(float[] a) {
        double s = 0;
        for (float v : a) s += v;
        if (s > 0) for (int i = 0; i < a.length; i++) a[i] = (float) (a[i] / s);
    }

    private static float[] radialSymmetrize(float[] a, int nx, int nz) {
        int h = nx / 2;
        double step = 0.5;
        int nb = (int) Math.ceil(Math.sqrt(2) * h / step) + 2;
        float[] o = new float[a.length];
        for (int z = 0; z < nz; z++) {
            double[] sum = new double[nb]; int[] cnt = new int[nb];
            for (int y = 0; y < nx; y++) for (int x = 0; x < nx; x++) {
                double rr = Math.hypot(x - h, y - h) / step;
                int bi = (int) Math.round(rr);
                sum[bi] += a[(z * nx + y) * nx + x]; cnt[bi]++;
            }
            double[] prof = new double[nb];
            for (int i = 0; i < nb; i++) prof[i] = cnt[i] > 0 ? sum[i] / cnt[i] : Double.NaN;
            for (int i = 1; i < nb; i++) if (Double.isNaN(prof[i])) prof[i] = prof[i - 1];
            for (int y = 0; y < nx; y++) for (int x = 0; x < nx; x++) {
                double rr = Math.hypot(x - h, y - h) / step;
                int i0 = (int) Math.floor(rr); double t = rr - i0;
                double v = i0 + 1 < nb ? (1 - t) * prof[i0] + t * prof[i0 + 1] : prof[nb - 1];
                o[(z * nx + y) * nx + x] = (float) v;
            }
        }
        return o;
    }

    /** Richardson-Lucy removal of the bead (uniform sphere, partial-volume sampled) from the PSF. */
    private static float[] rlBeadCorrection(float[] obs, int nx, int nz, Params p) {
        double R = p.beadNm / 2.0;
        int kx = (int) Math.ceil(R / p.pxNm), kz = (int) Math.ceil(R / p.pzNm);
        int kxn = 2 * kx + 1, kzn = 2 * kz + 1, ss = 9;
        double[] k = new double[kxn * kxn * kzn];
        double ks = 0;
        for (int z = 0; z < kzn; z++) for (int y = 0; y < kxn; y++) for (int x = 0; x < kxn; x++) {
            int in = 0;
            for (int a = 0; a < ss; a++) for (int b = 0; b < ss; b++) for (int c = 0; c < ss; c++) {
                double X = (x - kx + (a + 0.5) / ss - 0.5) * p.pxNm, Y = (y - kx + (b + 0.5) / ss - 0.5) * p.pxNm,
                       Z = (z - kz + (c + 0.5) / ss - 0.5) * p.pzNm;
                if (X * X + Y * Y + Z * Z <= R * R) in++;
            }
            k[(z * kxn + y) * kxn + x] = in; ks += in;
        }
        if (ks <= 0) return obs;
        for (int i = 0; i < k.length; i++) k[i] /= ks;
        float[] est = new float[obs.length];
        double mean = 0;
        for (float v : obs) mean += v;
        mean /= obs.length;
        Arrays.fill(est, (float) Math.max(mean, 1e-12));
        float[] ratio = new float[obs.length];
        for (int it = 0; it < p.rlIter; it++) {
            float[] cv = conv(est, nx, nz, k, kx, kz);
            for (int i = 0; i < obs.length; i++) ratio[i] = cv[i] > 1e-20f ? obs[i] / cv[i] : 0f;
            float[] cr = conv(ratio, nx, nz, k, kx, kz);   // kernel is symmetric
            for (int i = 0; i < obs.length; i++) est[i] *= cr[i];
        }
        return est;
    }

    private static float[] conv(float[] a, int nx, int nz, double[] k, int kx, int kz) {
        float[] o = new float[a.length];
        int kxn = 2 * kx + 1;
        for (int z = 0; z < nz; z++) for (int y = 0; y < nx; y++) for (int x = 0; x < nx; x++) {
            double s = 0;
            for (int dz = -kz; dz <= kz; dz++) {
                int zz = z + dz; if (zz < 0 || zz >= nz) continue;
                for (int dy = -kx; dy <= kx; dy++) {
                    int yy = y + dy; if (yy < 0 || yy >= nx) continue;
                    for (int dx = -kx; dx <= kx; dx++) {
                        int xx = x + dx; if (xx < 0 || xx >= nx) continue;
                        s += k[((dz + kz) * kxn + dy + kx) * kxn + dx + kx] * a[(zz * nx + yy) * nx + xx];
                    }
                }
            }
            o[(z * nx + y) * nx + x] = (float) s;
        }
        return o;
    }

    private static ImageStack toStack(float[] a, int nx, int nz) {
        ImageStack s = new ImageStack(nx, nx);
        for (int z = 0; z < nz; z++) {
            float[] pl = Arrays.copyOfRange(a, z * nx * nx, (z + 1) * nx * nx);
            s.addSlice("z" + (z + 1), new FloatProcessor(nx, nx, pl));
        }
        return s;
    }

    // ------------------------------------------------------------------ tables, plots, QC
    private static ResultsTable beadTable(Result r, Params p) {
        ResultsTable t = new ResultsTable();
        t.showRowNumbers(false);
        for (Bead b : r.beads) {
            t.incrementCounter();
            t.addValue("Bead", b.id);
            t.addValue("Channel", b.channel);
            boolean loc = !Double.isNaN(b.integ);
            t.addValue("X_px", loc ? b.cx : b.ix);
            t.addValue("Y_px", loc ? b.cy : b.iy);
            t.addValue("Z_slice", (loc ? b.cz : b.iz) + 1);
            t.addValue("X_um", (loc ? b.cx : b.ix) * p.pxNm / 1000);
            t.addValue("Y_um", (loc ? b.cy : b.iy) * p.pxNm / 1000);
            t.addValue("Depth_um", b.depthUm);
            t.addValue("Background", b.bg);
            t.addValue("Integrated", b.integ);
            t.addValue("Peak", b.peak);
            t.addValue("FWHM_x_nm", b.fwhmNm[0]);
            t.addValue("FWHM_y_nm", b.fwhmNm[1]);
            t.addValue("FWHM_z_nm", b.fwhmNm[2]);
            t.addValue("Bin", b.bin);
            t.addValue("Status", b.status);
        }
        return t;
    }

    private static ResultsTable summaryTable(Result r) {
        ResultsTable t = new ResultsTable();
        t.showRowNumbers(false);
        for (BinResult b : r.bins) {
            t.incrementCounter();
            t.addValue("Channel", b.channel);
            t.addValue("Bin", b.index);
            t.addValue("Depth_from_um", b.lo);
            t.addValue("Depth_to_um", b.hi);
            t.addValue("N_beads", b.n);
            t.addValue("PSF_FWHM_x_nm", b.fwhmNm[0]);
            t.addValue("PSF_FWHM_y_nm", b.fwhmNm[1]);
            t.addValue("PSF_FWHM_z_nm", b.fwhmNm[2]);
            t.addValue("BeadCorr_FWHM_xy_nm", 0.5 * (b.corrNm[0] + b.corrNm[1]));
            t.addValue("BeadCorr_FWHM_z_nm", b.corrNm[2]);
            t.addValue("PerBead_median_FWHM_xy_nm", 0.5 * (b.beadMed[0] + b.beadMed[1]));
            t.addValue("PerBead_SD_FWHM_x_nm", b.beadSd[0]);
            t.addValue("PerBead_median_FWHM_z_nm", b.beadMed[2]);
            t.addValue("PerBead_SD_FWHM_z_nm", b.beadSd[2]);
            t.addValue("Theory_FWHM_xy_nm", r.theoryNm[0]);
            t.addValue("Theory_FWHM_z_nm", r.theoryNm[1]);
            t.addValue("Rel_brightness", b.relBright);
            t.addValue("PSF", b.skipped ? "skipped (too few beads)" : b.psf.getTitle());
        }
        return t;
    }

    private static ImagePlus depthPlot(Result r, int c, boolean lateral) {
        List<Double> bx = new ArrayList<Double>(), by = new ArrayList<Double>();
        for (Bead b : r.beads) if (b.channel == c && b.status.equals("ok")) {
            bx.add(b.depthUm);
            by.add(lateral ? 0.5 * (b.fwhmNm[0] + b.fwhmNm[1]) : b.fwhmNm[2]);
        }
        if (bx.isEmpty()) return null;
        List<Double> px = new ArrayList<Double>(), py = new ArrayList<Double>();
        for (BinResult b : r.bins) if (b.channel == c && !b.skipped) {
            px.add(0.5 * (b.lo + b.hi));
            py.add(lateral ? 0.5 * (b.fwhmNm[0] + b.fwhmNm[1]) : b.fwhmNm[2]);
        }
        String ax = lateral ? "lateral" : "axial";
        Plot pl = new Plot("FWHM_" + ax + "_vs_depth_C" + c, "Depth (um)", "FWHM " + ax + " (nm)");
        pl.setColor(new Color(120, 120, 120), new Color(120, 120, 120));
        pl.addPoints(toArr(bx), toArr(by), Plot.CIRCLE);
        pl.setColor(Color.RED, Color.RED); pl.setLineWidth(2);
        if (!px.isEmpty()) { pl.addPoints(toArr(px), toArr(py), Plot.CONNECTED_CIRCLES); }
        double xmin = Collections.min(bx), xmax = Collections.max(bx);
        double thv = lateral ? r.theoryNm[0] : r.theoryNm[1];
        pl.setColor(Color.BLUE, Color.BLUE); pl.setLineWidth(1);
        pl.addPoints(new double[]{xmin, xmax}, new double[]{thv, thv}, Plot.LINE);
        pl.addLegend("per bead\taveraged PSF per bin\t" + r.theoryLabel);
        double ymin = thv, ymax = thv;
        for (double v : by) if (!Double.isNaN(v)) { ymin = Math.min(ymin, v); ymax = Math.max(ymax, v); }
        double pad = 0.08 * (ymax - ymin + 1), xpad = 0.03 * (xmax - xmin + 1);
        pl.setLimits(xmin - xpad, xmax + xpad, Math.max(0, ymin - pad), ymax + pad);
        return pl.getImagePlus();
    }

    private static ImagePlus qcMontage(Result r, int c, Params p) {
        List<BinResult> L = new ArrayList<BinResult>();
        for (BinResult b : r.bins) if (b.channel == c && !b.skipped) L.add(b);
        if (L.isEmpty()) return null;
        ImagePlus first = L.get(0).psf;
        int nx = first.getWidth(), nz = first.getStackSize(), hz = nz / 2, hx = nx / 2;
        int nzs = Math.max(1, (int) Math.round(nz * p.pzNm / p.pxNm));
        int scale = Math.max(1, 200 / nx), gap = 6, lab = 16;
        int tw = nx * scale, th1 = nx * scale, th2 = nzs * scale;
        int W = L.size() * (tw + gap) + gap, H = lab + th1 + gap + th2 + gap;
        ByteProcessor out = new ByteProcessor(W, H);
        for (int k = 0; k < L.size(); k++) {
            ImageStack s = L.get(k).psf.getStack();
            FloatProcessor xy = (FloatProcessor) s.getProcessor(hz + 1).duplicate();
            FloatProcessor xz = new FloatProcessor(nx, nz);
            for (int z = 0; z < nz; z++) for (int x = 0; x < nx; x++) xz.setf(x, z, s.getProcessor(z + 1).getf(x, hx));
            double mx = Math.max(xy.getMax(), xz.getMax());
            ImageProcessor a = gammaByte(xy, mx).resize(tw, th1, true);
            ImageProcessor b = gammaByte(xz, mx).resize(tw, th2, true);
            int ox = gap + k * (tw + gap);
            out.insert(a, ox, lab);
            out.insert(b, ox, lab + th1 + gap);
            out.setColor(255);
            out.setFont(new Font("SansSerif", Font.PLAIN, 11));
            out.drawString(String.format(Locale.US, "%.0f-%.0f um n=%d", L.get(k).lo, L.get(k).hi, L.get(k).n), ox, lab - 2);
        }
        ImagePlus qi = new ImagePlus("PSF_QC_XY_XZ_C" + c + " (gamma 0.5, XZ at physical aspect)", out);
        return qi;
    }

    private static ByteProcessor gammaByte(FloatProcessor fp, double max) {
        ByteProcessor b = new ByteProcessor(fp.getWidth(), fp.getHeight());
        for (int i = 0; i < fp.getPixelCount(); i++) {
            double v = Math.max(0, fp.getf(i)) / max;
            b.set(i, (int) Math.round(255 * Math.sqrt(Math.min(1, v))));
        }
        return b;
    }

    // ------------------------------------------------------------------ display & saving
    public static void showResult(ImagePlus imp, Params p, Result r) {
        for (BinResult b : r.bins) if (b.psf != null) b.psf.show();
        r.beadTable.show("PSF beads");
        r.summaryTable.show("PSF summary");
        for (ImagePlus f : r.figures) f.show();
        if (p.overlay) imp.setOverlay(overlay(imp, p, r));
        logSummary(r);
    }

    public static Overlay overlay(ImagePlus imp, Params p, Result r) {
        Overlay ov = new Overlay();
        double rad = Math.max(3, 1.5 * r.theoryNm[0] / p.pxNm);
        for (Bead b : r.beads) {
            boolean loc = !Double.isNaN(b.integ);
            double x = loc ? b.cx : b.ix, y = loc ? b.cy : b.iy;
            int z = (int) Math.round(loc ? b.cz : b.iz) + 1;
            OvalRoi roi = new OvalRoi(x + 0.5 - rad, y + 0.5 - rad, 2 * rad, 2 * rad);
            roi.setStrokeColor(b.status.equals("ok") ? Color.GREEN : Color.RED);
            roi.setName("bead" + b.id + " " + b.status);
            if (imp.isHyperStack()) roi.setPosition(b.channel, z, p.frame);
            else roi.setPosition(imp.getStackIndex(b.channel, z, p.frame));
            ov.add(roi);
        }
        return ov;
    }

    public static void logSummary(Result r) {
        StringBuilder sb = new StringBuilder("Bead status counts: ");
        for (Map.Entry<String, Integer> e : r.rejectCounts.entrySet()) sb.append(e.getKey()).append('=').append(e.getValue()).append("  ");
        IJ.log(sb.toString());
        Integer nb = r.rejectCounts.get("neighbour");
        int tot = 0;
        for (int v : r.rejectCounts.values()) tot += v;
        if (nb != null && tot > 0 && nb > 0.5 * tot)
            IJ.log("HINT: >50% rejected as 'neighbour'. If beads are sparse, the PSF has side lobes/tails beyond the merge radius:\n"
                    + "      increase Merge_radius (e.g. 2.5-3) or Neighbour_fraction (e.g. 0.2).\n"
                    + "      If the 'ok' count already matches the beads you expect, ignore this: in widefield data, noise peaks in the out-of-focus haze are also counted as neighbours.");
        for (String w : r.warnings) IJ.log("WARNING: " + w);
    }

    public static void save(ImagePlus imp, Params p, Result r) {
        File dir = new File(p.outDir);
        if (!dir.exists() && !dir.mkdirs()) { IJ.log("Cannot create " + dir); return; }
        String base = stripExt(imp.getTitle()).replaceAll("[^A-Za-z0-9._-]+", "_");
        for (BinResult b : r.bins) if (b.psf != null)
            new ij.io.FileSaver(b.psf).saveAsTiffStack(new File(dir, b.psf.getTitle().replaceAll("[^A-Za-z0-9._-]+", "_") + ".tif").getPath());
        r.beadTable.save(new File(dir, base + "_PSF_beads.csv").getPath());
        r.summaryTable.save(new File(dir, base + "_PSF_summary.csv").getPath());
        for (ImagePlus f : r.figures) {
            String n = f.getTitle().replaceAll(" .*", "").replaceAll("[^A-Za-z0-9._-]+", "_");
            new ij.io.FileSaver(f).saveAsPng(new File(dir, base + "_" + n + ".png").getPath());
        }
        try {
            PrintWriter pw = new PrintWriter(new FileWriter(new File(dir, base + "_PSF_params.txt")));
            pw.println(paramText(imp, p, r.theoryNm));
            for (Map.Entry<String, Integer> e : r.rejectCounts.entrySet()) pw.println("status " + e.getKey() + " = " + e.getValue());
            for (String w : r.warnings) pw.println("WARNING: " + w);
            pw.close();
        } catch (Exception e) { IJ.log("Could not write params: " + e); }
        IJ.log("Saved outputs to " + dir.getAbsolutePath());
    }

    private static String paramText(ImagePlus imp, Params p, double[] th) {
        return String.format(Locale.US,
                "PSF Distiller v%s%nsource=%s%nframe=%d%nvoxel_nm=%.3f,%.3f,%.3f%nmode=%s emission_nm=%.1f pinhole_AU=%.3f%nlambda_nm=%.1f NA=%.3f n=%.3f axial_scale=%.3f%n"
                        + "bead_nm=%.1f box_um=%.2f,%.2f smooth_px=%.2f k=%.2f merge=%.2f neigh=%.3f sat=%.0f mad=%.2f max_bright_pct=%.0f%n"
                        + "depth_bin_um=%.2f min_beads=%d slice1_surface=%b surface_um=%.2f averaging=%s symmetrize=%b rl_iter=%d%n"
                        + "theory_fwhm_nm=%.1f,%.1f",
                VERSION, imp.getTitle(), p.frame, p.pxNm, p.pxNm, p.pzNm, modeName(p.mode), p.emissionNm, p.pinholeAU, p.lambdaNm, p.na, p.nImm, p.axialScale,
                p.beadNm, p.boxXYum, p.boxZum, p.smoothPx, p.kSigma, p.nmsFactor, p.neighFrac, p.satValue, p.madK, p.maxBrightPct,
                p.binUm, p.minBeads, p.sliceOneIsSurface, p.surfaceUm, p.median ? "median" : "mean", p.symmetrize, p.rlIter,
                th[0], th[1]);
    }

    private static String provenance(ImagePlus imp, Params p, BinResult b, int c, double[] th) {
        return paramText(imp, p, th) + String.format(Locale.US,
                "%nchannel=%d%ndepth_um=%.2f-%.2f%nn_beads=%d%nfwhm_nm=%.1f,%.1f,%.1f%nnormalisation=unit sum, 32-bit%n",
                c, b.lo, b.hi, b.n, b.fwhmNm[0], b.fwhmNm[1], b.fwhmNm[2]);
    }

    // ------------------------------------------------------------------ misc helpers
    private static void samplingWarnings(Params p, Result r) {
        double[] t = r.theoryNm;
        if (p.pxNm > t[0] / 2.0) r.warnings.add(String.format(Locale.US,
                "Lateral sampling %.0f nm > FWHM/2 (%.0f nm): PSF is undersampled laterally; acquire bead stacks at <= %.0f nm/px.",
                p.pxNm, t[0] / 2, t[0] / 2.5));
        if (p.pzNm > t[1] / 2.0) r.warnings.add(String.format(Locale.US,
                "Z step %.0f nm > axial FWHM/2 (%.0f nm): PSF is undersampled axially (typical for thick-tissue stacks); "
                        + "use a dedicated bead stack at <= %.0f nm steps for deconvolution PSFs.", p.pzNm, t[1] / 2, t[1] / 3));
        if (p.beadNm > 0.5 * t[0]) r.warnings.add(String.format(Locale.US,
                "Bead (%.0f nm) is > 50%% of the lateral FWHM; use smaller beads or enable RL bead correction.", p.beadNm));
        for (String w : r.warnings) IJ.log("WARNING: " + w);
    }

    private static double autoSaturation(int bitDepth, double rawMax) {
        if (bitDepth == 8) return 255;
        if (bitDepth == 16) {
            int[] ceilings = {1023, 4095, 16383, 65535};
            for (int cl : ceilings) if (Math.round(rawMax) == cl) return cl;
            return 65535;
        }
        return Double.POSITIVE_INFINITY;
    }

    /** Best-effort NA / immersion RI from Bio-Formats original metadata (Leica, Nikon, OME). */
    static double[] parseMetadata(ImagePlus imp) {
        double[] out = {Double.NaN, Double.NaN, Double.NaN};
        String info = imp.getInfoProperty();
        if (info == null) { Object o = imp.getProperty("Info"); info = o == null ? null : o.toString(); }
        if (info == null) return out;
        Pattern pna = Pattern.compile("(?im)^[^\\n=]*(NumericalAperture|Numerical Aperture|LensNA|dObjectiveNA|ObjectiveNA)[^\\n=]*=\\s*([0-9]*\\.?[0-9]+)");
        Matcher m = pna.matcher(info);
        while (m.find()) {
            try { double v = Double.parseDouble(m.group(2)); if (v > 0.05 && v < 1.7) { out[0] = v; break; } } catch (Exception ignored) { }
        }
        Pattern pri = Pattern.compile("(?im)^[^\\n=]*(RefractionIndex|RefractiveIndex|dRefractIndex|Refractive Index)[^\\n=]*=\\s*([0-9]*\\.?[0-9]+)");
        m = pri.matcher(info);
        while (m.find()) {
            try { double v = Double.parseDouble(m.group(2)); if (v >= 1.0 && v < 1.8) { out[1] = v; break; } } catch (Exception ignored) { }
        }
        Pattern pph = Pattern.compile("(?im)^[^\\n=]*(PinholeAiry)[^\\n=]*=\\s*([0-9]*\\.?[0-9]+)");
        m = pph.matcher(info);
        if (m.find()) { try { out[2] = Double.parseDouble(m.group(2)); } catch (Exception ignored) { } }
        return out;
    }

    private static double unitToNm(String u) {
        if (u == null) return -1;
        u = u.trim().toLowerCase(Locale.US);
        if (u.equals("nm") || u.startsWith("nano")) return 1;
        if (u.equals("um") || u.equals("\u00b5m") || u.equals("\u03bcm") || u.startsWith("micro") || u.equals("micron") || u.equals("microns")) return 1000;
        if (u.equals("mm")) return 1e6;
        return -1;
    }

    private static <V> Map<Integer, V> lru(final int n) {
        return new LinkedHashMap<Integer, V>(16, 0.75f, true) {
            protected boolean removeEldestEntry(Map.Entry<Integer, V> e) { return size() > n; }
        };
    }

    private static Long key(int x, int y, int z) { return ((long) z * 1000003L + y) * 1000003L + x; }

    /** {median, 1.4826*MAD}, with a fallback to the SD of the lower 99% if MAD == 0. */
    static double[] robust(float[] v) {
        float[] s = v.clone();
        Arrays.sort(s);
        double med = med(s);
        float[] dev = new float[s.length];
        for (int i = 0; i < s.length; i++) dev[i] = (float) Math.abs(s[i] - med);
        Arrays.sort(dev);
        double sig = 1.4826 * med(dev);
        if (sig <= 1e-9) {
            int n = Math.max(2, (int) (0.99 * s.length));
            double m = 0, q = 0;
            for (int i = 0; i < n && i < s.length; i++) m += s[i];
            m /= n;
            for (int i = 0; i < n && i < s.length; i++) q += (s[i] - m) * (s[i] - m);
            sig = Math.max(Math.sqrt(q / (n - 1)), 1e-6);
        }
        return new double[]{med, sig};
    }

    private static double med(float[] sorted) {
        int n = sorted.length;
        if (n == 0) return Double.NaN;
        return (n % 2 == 1) ? sorted[n / 2] : 0.5 * (sorted[n / 2 - 1] + sorted[n / 2]);
    }

    private static double median(float[] a) { Arrays.sort(a); return med(a); }

    private static double medianD(List<Double> v) {
        float[] a = new float[v.size()];
        for (int i = 0; i < a.length; i++) a[i] = v.get(i).floatValue();
        return median(a);
    }

    private static double sdD(List<Double> v) {
        double m = 0;
        for (double x : v) m += x;
        m /= v.size();
        double q = 0;
        for (double x : v) q += (x - m) * (x - m);
        return Math.sqrt(q / (v.size() - 1));
    }

    private static double[] toArr(List<Double> l) {
        double[] a = new double[l.size()];
        for (int i = 0; i < a.length; i++) a[i] = l.get(i);
        return a;
    }

    private static String stripExt(String t) {
        int i = t.lastIndexOf('.');
        return i > 0 && t.length() - i <= 5 ? t.substring(0, i) : t;
    }
}
