// Adapted from STEP/Segmentation/nucleifeatures.groovy (Apache-2.0).
import qupath.ext.stardist.StarDist2D
import qupath.lib.objects.PathObjects
import qupath.lib.regions.ImagePlane
import qupath.lib.roi.ROIs

setImageType('BRIGHTFIELD_H_E')
setColorDeconvolutionStains('{"Name":"H&E default","Stain 1":"Hematoxylin","Values 1":"0.60968 0.65246 0.4501","Stain 2":"Eosin","Values 2":"0.21306 0.87722 0.43022","Background":"243 243 243"}')
def server = getCurrentServer()
def calibration = server.getPixelCalibration()
if (!calibration.hasPixelSizeMicrons())
    throw new IllegalStateException('The ROI TIFF needs calibrated pixel sizes')
println "Pixel calibration: ${calibration.getAveragedPixelSize()} um/px"
def annotation = PathObjects.createAnnotationObject(
    ROIs.createRectangleROI(0, 0, server.getWidth(), server.getHeight(), ImagePlane.getDefaultPlane()))
addObject(annotation)
def stardist = StarDist2D.builder(args[0])
    .threshold(0.5)
    .normalizePercentiles(1, 99)
    .pixelSize(calibration.getAveragedPixelSize() * 2)
    .cellExpansion(3.0)
    .cellConstrainScale(1.0)
    .measureShape()
    .measureIntensity()
    .includeProbability(true)
    .nThreads(4)
    .build()
try {
    stardist.detectObjects(getCurrentImageData(), [annotation])
} finally {
    stardist.close()
}
runObjectClassifier(args[1])
def cells = getCellObjects()
if (cells.size() < 2)
    throw new IllegalStateException('No usable cell segmentation')
exportObjectsToGeoJson(cells, args[2], 'FEATURE_COLLECTION')
println "Cells exported: ${cells.size()}"
