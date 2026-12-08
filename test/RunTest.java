import ij.*; import ij.measure.*;
public class RunTest {
  public static void main(String[] a) throws Exception {
    ImagePlus imp = IJ.openImage(a[0]);
    Calibration c = imp.getCalibration();
    System.out.println("dims "+imp.getWidth()+"x"+imp.getHeight()+" z="+imp.getNSlices()+" c="+imp.getNChannels()+" cal="+c.pixelWidth+","+c.pixelDepth+" "+c.getUnit());
    PSF_Distiller_2P.Params p = new PSF_Distiller_2P.Params();
    p.pxNm = c.pixelWidth*1000; p.pzNm = c.pixelDepth*1000;
    p.lambdaNm=920; p.na=1.0; p.nImm=1.33; p.beadNm=200;
    p.binUm = Double.parseDouble(a[2]); p.rlIter = Integer.parseInt(a[3]);
    p.outDir = a[1]; p.show=false;
    long t0=System.currentTimeMillis();
    PSF_Distiller_2P.Result r = PSF_Distiller_2P.distill(imp, p);
    System.out.println("runtime_s "+(System.currentTimeMillis()-t0)/1000.0);
    PSF_Distiller_2P.logSummary(r);
    PSF_Distiller_2P.save(imp, p, r);
    imp.setOverlay(PSF_Distiller_2P.overlay(imp,p,r));
    System.out.println("overlay rois "+imp.getOverlay().size()); System.exit(0);
  }
}
