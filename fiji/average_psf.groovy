#@ File (label = "Acquisition", style = "open") input
#@ Integer (label = "Series", value = 0) series
#@ File (label = "Spots CSV (x_um, y_um, z_um, visible)", style = "open") spots_csv
#@ File (label = "TrackMate XML to write", style = "save") trackmate_file
#@ File (label = "Output folder", style = "directory") output_dir
#@ Integer (label = "PSF size X", value = 128) psf_size_x
#@ Integer (label = "PSF size Y", value = 128) psf_size_y
#@ Integer (label = "PSF size Z", value = 128) psf_size_z
#@ Double (label = "Output voxel X (0 = input)", value = 0) voxel_size_x
#@ Double (label = "Output voxel Y (0 = input)", value = 0) voxel_size_y
#@ Double (label = "Output voxel Z (0 = input)", value = 0) voxel_size_z
#@ Integer (label = "Threads", value = 8) n_threads
#@ CommandService cs
#@ sc.fiji.bdvpg.scijava.service.SourceService sourceService
#@output String written

// Averages the selected beads of one acquisition into one PSF per channel, with
// bigdataviewer-biop-tools' AveragePSFFromSpotsCommand.
// The bead list comes from the Python selection as a CSV; it is turned here into a TrackMate XML,
// the input the command expects, with the rejected beads kept but invisible so the file is also
// a record of the selection. Each PSF is saved as psf_c<index>.tif (float, calibrated).
import ij.IJ
import ij.ImagePlus
import fiji.plugin.trackmate.Model
import fiji.plugin.trackmate.Settings
import fiji.plugin.trackmate.Spot
import fiji.plugin.trackmate.SpotCollection
import fiji.plugin.trackmate.io.TmXmlWriter
import net.imglib2.img.display.imagej.ImageJFunctions
import ch.epfl.biop.bdv.img.bioformats.command.DatasetFromBioFormatsCreateCommand
import ch.epfl.biop.bdv.img.bioformats.entity.SeriesIndex
import ch.epfl.biop.command.process.deconvolve.AveragePSFFromSpotsCommand
import sc.fiji.bdvpg.scijava.service.SourceService

def runCommand(cs, Class command, Map inputs) {
    def declared = cs.getCommand(command).inputs().collect { it.name } as Set
    def unknown = inputs.keySet() - declared
    if (unknown) throw new IllegalArgumentException("${command.simpleName} has no input(s) $unknown")
    def module = cs.run(command, true, inputs).get()
    if (module.isCanceled()) throw new IllegalStateException("${command.simpleName} canceled: ${module.cancelReason}")
    return module
}

// --- Open the acquisition as BDV sources, one per channel ---
def spimdata = runCommand(cs, DatasetFromBioFormatsCreateCommand, [
        datasetname: input.name, unit: "MICROMETER", files: [input] as File[],
        split_rgb_channels: false, auto_pyramidize: true, plane_origin_convention: "TOP LEFT",
        disable_memo: false]).getOutput("spimdata")
def all = sourceService.getSourcesFromDataset(spimdata)
// Keep the setups of the requested series only, in setup (= channel) order.
def setupOf = { sac -> sourceService.getMetadata(sac, SourceService.SPIM_DATA_INFO).setupId }
def seriesOf = { sac -> spimdata.sequenceDescription.viewSetups.get(setupOf(sac)).getAttribute(SeriesIndex).id }
def sources = all.findAll { seriesOf(it) == series }.sort { setupOf(it) }
def nChannels = sources.size()
IJ.log("Sources: " + sources.collect { it.spimSource.name })

// --- Grid of the bead image, for the TrackMate <ImageData> element ---
def src0 = sources[0].spimSource
long[] dims = src0.getSource(0, 0).dimensionsAsLongArray()
def vd = src0.voxelDimensions
def imp = IJ.createImage("beads", "8-bit black", (int) dims[0], (int) dims[1], (int) dims[2])
imp.calibration.pixelWidth = vd.dimension(0)
imp.calibration.pixelHeight = vd.dimension(1)
imp.calibration.pixelDepth = vd.dimension(2)
imp.calibration.unit = "micron"

// --- Spots ---
def model = new Model()
model.setPhysicalUnits("micron", "s")
def spots = new SpotCollection()
def visible = [:]
spots_csv.readLines().drop(1).findAll { it.trim() }.each { line ->
    def f = line.split(",")
    def s = new Spot(f[0] as double, f[1] as double, f[2] as double, 0.25d, f[4] as double)
    spots.add(s, 0)
    visible[s] = (f[3].trim() == "1")
}
visible.each { s, v -> s.putFeature(SpotCollection.VISIBILITY, v ? 1d : 0d) }
model.setSpots(spots, false)
def writer = new TmXmlWriter(trackmate_file)
writer.appendModel(model)
writer.appendSettings(new Settings(imp))
writer.writeToFile()
imp.close()
IJ.log("TrackMate file: ${spots.getNSpots(false)} spots, ${spots.getNSpots(true)} visible")

// --- Average ---
def psfs = runCommand(cs, AveragePSFFromSpotsCommand, [
        beads: sources as bdv.viewer.SourceAndConverter[], trackmate_file: trackmate_file,
        visible_spots_only: true, psf_size_x: psf_size_x, psf_size_y: psf_size_y, psf_size_z: psf_size_z,
        voxel_size_x: voxel_size_x, voxel_size_y: voxel_size_y, voxel_size_z: voxel_size_z,
        background_percentile: 50d, n_threads: n_threads, name: "psf"]).getOutput("psf_out")

output_dir.mkdirs()
def out = []
psfs.eachWithIndex { sac, c ->
    def s = sac.spimSource
    def v = s.voxelDimensions
    def wrapped = ImageJFunctions.wrapFloat(s.getSource(0, 0), "psf_c$c")
    def psf = wrapped.duplicate()
    psf.title = "psf_c$c"
    psf.setDimensions(1, (int) s.getSource(0, 0).dimension(2), 1)
    psf.calibration.pixelWidth = v.dimension(0)
    psf.calibration.pixelHeight = v.dimension(1)
    psf.calibration.pixelDepth = v.dimension(2)
    psf.calibration.unit = "micron"
    def f = new File(output_dir, "psf_c${c}.tif")
    IJ.saveAsTiff(psf, f.absolutePath)
    out << f.absolutePath
}
written = out.join(";")
