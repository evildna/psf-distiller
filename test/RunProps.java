import ij.*; import java.io.*; import java.util.*; import java.lang.reflect.*;
/** Headless runner: java RunProps image.tif params.properties  (keys = PSF_Distiller_2P.Params field names) */
public class RunProps {
  public static void main(String[] a) throws Exception {
    ImagePlus imp = IJ.openImage(a[0]);
    PSF_Distiller_2P.Params p = new PSF_Distiller_2P.Params();
    ij.measure.Calibration c = imp.getCalibration();
    p.pxNm = c.pixelWidth * 1000; p.pzNm = c.pixelDepth * 1000;
    Properties pr = new Properties(); pr.load(new FileReader(a[1]));
    for (String k : pr.stringPropertyNames()) {
      Field f = PSF_Distiller_2P.Params.class.getField(k); String v = pr.getProperty(k).trim();
      if (f.getType() == double.class) f.setDouble(p, Double.parseDouble(v));
      else if (f.getType() == int.class) f.setInt(p, Integer.parseInt(v));
      else if (f.getType() == boolean.class) f.setBoolean(p, Boolean.parseBoolean(v));
      else f.set(p, v);
    }
    p.show = false;
    long t0 = System.currentTimeMillis();
    PSF_Distiller_2P.Result r = PSF_Distiller_2P.distill(imp, p);
    System.out.println("runtime_s " + (System.currentTimeMillis() - t0) / 1000.0);
    PSF_Distiller_2P.logSummary(r);
    if (p.outDir.length() > 0) PSF_Distiller_2P.save(imp, p, r);
    System.exit(0);
  }
}
