#@ File (label = "Acquisition", style = "open") input
#@output String report

// Prints series, dimensions, voxel size and channel metadata of a microscopy file (Bio-Formats).
import loci.formats.ImageReader
import loci.formats.MetadataTools
import ome.units.UNITS

def r = new ImageReader()
def meta = MetadataTools.createOMEXMLMetadata()
r.setMetadataStore(meta)
r.setId(input.absolutePath)
def sb = new StringBuilder()
sb << "reader: ${r.reader.class.simpleName}, series: ${r.seriesCount}\n"
for (int s = 0; s < r.seriesCount; s++) {
    r.series = s
    def px = meta.getPixelsPhysicalSizeX(s), pz = meta.getPixelsPhysicalSizeZ(s)
    sb << "series $s '${meta.getImageName(s)}': X${r.sizeX} Y${r.sizeY} Z${r.sizeZ} C${r.sizeC} T${r.sizeT} ${r.pixelType} order ${r.dimensionOrder}"
    sb << " voxel ${px?.value(UNITS.MICROMETER)} x ${meta.getPixelsPhysicalSizeY(s)?.value(UNITS.MICROMETER)} x ${pz?.value(UNITS.MICROMETER)} um\n"
    for (int c = 0; c < meta.getChannelCount(s); c++) {
        sb << "  ch $c name=${meta.getChannelName(s, c)} ex=${meta.getChannelExcitationWavelength(s, c)?.value(UNITS.NANOMETER)} em=${meta.getChannelEmissionWavelength(s, c)?.value(UNITS.NANOMETER)} fluor=${meta.getChannelFluor(s, c)}\n"
    }
}
try {
    sb << "objective: ${meta.getObjectiveModel(0, 0)} NA ${meta.getObjectiveLensNA(0, 0)} mag ${meta.getObjectiveNominalMagnification(0, 0)} immersion ${meta.getObjectiveImmersion(0, 0)}\n"
    sb << "date: ${meta.getImageAcquisitionDate(0)}\n"
} catch (e) { sb << "objective: n/a ($e)\n" }
r.close()
report = sb.toString()
