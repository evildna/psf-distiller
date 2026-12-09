// Batch_PSF_Distiller_2P.ijm  -  run PSF Distiller on every series of every Leica/Nikon/other Bio-Formats file in a folder (any mode: add mode=Widefield etc. to the options).
// Requires Fiji (Bio-Formats) and PSF_Distiller_2P.jar in Fiji.app/plugins.
// Voxel sizes are taken from the Bio-Formats calibration of each series (omit pixel_size_xy / z_step).
// Checkboxes in macro options: present = ON, absent = OFF (e.g. remove "slice_1_is_surface" if slice 1 is the deepest).
#@ File (label="Folder with bead stacks", style="directory") inDir
#@ File (label="Output folder", style="directory") outDir
#@ String (label="File extension", choices={".lif", ".nd2", ".lof", ".xlef", ".czi", ".tif"}) ext
#@ String (label="Series name must contain (empty = all)", value="") nameFilter
#@ String (label="Distiller options", value="mode=Two-photon channel=1 frame=1 excitation_wavelength=920 objective_na=1.00 immersion_ri=1.33 axial_scale=1 bead_diameter=200 box_xy_half=0 box_z_half=0 smoothing_sigma=1 detection_threshold=6 merge_radius=1.5 neighbour_fraction=0.05 saturation_value=0 outlier_mad_factor=3.5 max_beads=5000 depth_bin=50 min_beads_per_bin=5 slice_1_is_surface surface_offset=0 averaging=mean rl_bead_correction_iterations=0") opts

setBatchMode(true);
run("Bio-Formats Macro Extensions");
list = getFileList(inDir);
for (i = 0; i < list.length; i++) {
    if (!endsWith(toLowerCase(list[i]), ext)) continue;
    path = inDir + File.separator + list[i];
    Ext.setId(path);
    Ext.getSeriesCount(nSeries);
    for (s = 0; s < nSeries; s++) {
        Ext.setSeries(s);
        Ext.getSeriesName(sName);
        Ext.getSizeZ(sz);
        if (sz < 5) continue;                                   // skip overviews / single planes
        if (nameFilter != "" && indexOf(sName, nameFilter) < 0) continue;
        run("Bio-Formats Importer", "open=[" + path + "] color_mode=Default view=Hyperstack stack_order=XYCZT series_" + (s + 1));
        base = replace(File.getNameWithoutExtension(path) + "_S" + (s + 1) + "_" + sName, "[^A-Za-z0-9._-]+", "_");
        sub = outDir + File.separator + base;
        File.makeDirectory(sub);
        print("Processing " + base);
        run("PSF Distiller", opts + " output_folder=[" + sub + "]");
        close("*");
    }
}
Ext.close();
setBatchMode(false);
print("Batch done.");
