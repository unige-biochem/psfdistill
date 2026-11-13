#@ File (label = "Acquisition", style = "open") input
#@ Integer (label = "Series", value = 0) series
#@ File (label = "Output TIFF", style = "save") output
#@ Double (label = "Z spacing, um (0 = from the file)", value = 0) z_step_um
#@output String metadata

// Opens one series of an acquisition with Bio-Formats and saves it as an ImageJ hyperstack TIFF,
// so that the Python side can read the pixels without a Bio-Formats of its own.
// Returns, as JSON, the grid and the channel metadata.
// A z spacing given here replaces the file's, in the TIFF and in the metadata: some readers give none
// (Bio-Formats' MetaXpress HTD reader).
import ij.IJ
import loci.plugins.BF
import loci.plugins.in.ImporterOptions
import loci.formats.ImageReader
import loci.formats.MetadataTools
import ome.units.UNITS
import groovy.json.JsonOutput

def opts = new ImporterOptions()
opts.setId(input.absolutePath)
opts.setSeriesOn(series, true)
opts.setVirtual(false)
def imp = BF.openImagePlus(opts)[0]
if (z_step_um > 0) imp.calibration.pixelDepth = z_step_um
output.parentFile.mkdirs()
IJ.saveAsTiff(imp, output.absolutePath)

def r = new ImageReader()
def meta = MetadataTools.createOMEXMLMetadata()
r.setMetadataStore(meta)
r.setId(input.absolutePath)
r.series = series
def um = { q -> q?.value(UNITS.MICROMETER)?.doubleValue() }
def nm = { q -> q?.value(UNITS.NANOMETER)?.doubleValue() }
def channels = (0..<meta.getChannelCount(series)).collect { c ->
    [index: c, name: meta.getChannelName(series, c), fluor: meta.getChannelFluor(series, c),
     excitation_nm: nm(meta.getChannelExcitationWavelength(series, c)),
     emission_nm: nm(meta.getChannelEmissionWavelength(series, c))]
}
def objective = [:]
try {
    objective = [model: meta.getObjectiveModel(0, 0), na: meta.getObjectiveLensNA(0, 0),
                 magnification: meta.getObjectiveNominalMagnification(0, 0),
                 immersion: meta.getObjectiveImmersion(0, 0)?.toString()]
} catch (ignored) {}
metadata = JsonOutput.toJson([
        file: input.absolutePath, series: series, image_name: meta.getImageName(series),
        size: [r.sizeX, r.sizeY, r.sizeZ, r.sizeC, r.sizeT],
        voxel_um: [um(meta.getPixelsPhysicalSizeX(series)), um(meta.getPixelsPhysicalSizeY(series)),
                   z_step_um > 0 ? z_step_um : um(meta.getPixelsPhysicalSizeZ(series))],
        z_step_um: z_step_um > 0 ? z_step_um : null,
        pixel_type: r.pixelType, acquisition_date: meta.getImageAcquisitionDate(series)?.value,
        channels: channels, objective: objective, tiff: output.absolutePath])
r.close()
imp.close()
