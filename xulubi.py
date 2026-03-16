from ij import IJ
from ij.measure import ResultsTable
from ij.plugin.filter import ParticleAnalyzer
from ij.plugin.frame import RoiManager
from ij.gui import PointRoi, Overlay,OvalRoi,GenericDialog,DialogListener
from java.awt import Color
from ij.plugin import ChannelSplitter
from ij.io import DirectoryChooser
import math
import os
import re

# Settings
PIXEL_SIZE =0.2028254
ASC_SPECK_MIN_SIZE=0.6
ASC_SPECK_MAX_SIZE=15
ASC_SPECK_ROLLING_BALL_RADIUS=8
ASC_SIGMA=0.1
MTOC_MIN_SIZE=2
MTOC_MAX_SIZE=30
MTOC_ROLLING_BALL_RADIUS=8
MTOC_SIGMA=1.5
NUCLEUS_MIN_SIZE=50
NUCLEUS_MAX_SIZE=250
NUCLEUS_ROLLING_BALL_RADIUS=50
NUCLEUS_SIGMA=1
SPECK_MTOC_ASSOCIATION_DISTANCE=20


DEBUG = False
def distance(p1,p2):
	return math.sqrt((p1.x-p2.x)**2+(p1.y-p2.y)**2)
def get_particle_roi(img,minSize,maxSize):
	rt = ResultsTable()

	pa = ParticleAnalyzer(
    ParticleAnalyzer.ADD_TO_MANAGER,
    ParticleAnalyzer.AREA |
    ParticleAnalyzer.MEAN,
    rt,
    round(minSize/PIXEL_SIZE),
    round(maxSize/PIXEL_SIZE)
    )

	pa.analyze(img)
	rm = RoiManager.getInstance()
	rm.visible=False
	if rm is None:
	    rm = RoiManager()
	rois = list(rm)
	rm.reset()
	return rois
def polygons_to_centroid(polygons):
	roi_points=PointRoi()
	for roi in polygons:
		print(roi.getContourCentroid())
		roi_points.addPoint(roi.getContourCentroid()[0],roi.getContourCentroid()[1])
	return roi_points
def polygons_to_radius_of_interest(polygons,radius):
	roi_overlay=Overlay()
	for roi in polygons:
		roi_overlay.add(OvalRoi(roi.getContourCentroid()[0]-radius,roi.getContourCentroid()[1]-radius,2*radius,2*radius))
	return roi_overlay
def segmentation(img,rolling_radius=20,gauss_sigma=1,tresh_method="Yen"):
	IJ.run(img, "Subtract Background...", "rolling={} disable".format(rolling_radius))
	IJ.run(img, "Gaussian Blur...", "sigma={}".format(gauss_sigma))
	IJ.run(img, "Auto Threshold", "method={} white".format(tresh_method))

	IJ.run(img, "Convert to Mask", "")
	IJ.run(img, "Watershed", "")

def segment_speck(asc_stain):
	#asc_stain.show()
	IJ.run(asc_stain, "8-bit", "");
	IJ.run(asc_stain, "Convolve...", "text1=[1 1 1\n1 1 1\n1 1 1\n] normalize");
	segmentation(asc_stain,8,0.1,"Yen")
	pt = get_particle_roi(asc_stain,0.6,15)
	asc_stain.changes=False


	return polygons_to_centroid(pt)
def segment_mtoc(mtoc_stain):
	#mtoc_stain.show()
	IJ.run(mtoc_stain, "8-bit", "");
	IJ.run(mtoc_stain, "Convolve...", "text1=[1 1 1\n1 1 1\n1 1 1\n] normalize");
	segmentation(mtoc_stain,8,1.5,"Yen")
	pt = get_particle_roi(mtoc_stain,2,30)
	mtoc_stain.changes=False

	return polygons_to_centroid(pt)
def segment_nuclei(nuc_stain,activation_treshold=600):
	nuc_stain_orig = nuc_stain.duplicate()
	#nuc_stain.show()
	segmentation(nuc_stain,50,1,"Huang2")

	pt = get_particle_roi(nuc_stain,50,250)

	activated_nuclei = []
	overlay = Overlay()
	for roi in pt:
		nuc_stain_orig.setRoi(roi)
		stats = nuc_stain_orig.getRawStatistics()
		meanInt = stats.mean
		if meanInt > activation_treshold:
			activated_nuclei.append(roi)
			overlay.add(roi)


	nucleus_radius = polygons_to_radius_of_interest(activated_nuclei,30)
	nuc_stain.changes =False

	return pt,activated_nuclei,nucleus_radius


def find_mtoc_dependent_specks(max_mtoc_speck_distance,specks,mtocs,activated_nuclei):
	dependent_specks = PointRoi()
	for speck in specks:
		for nuc in activated_nuclei:
			if nuc.contains(speck.x,speck.y):

				for mtoc in mtocs:
					if distance(speck,mtoc) < max_mtoc_speck_distance:
						dependent_specks.addPoint(speck.x,speck.y)
						break
				break
	return dependent_specks
def create_result_overlays(asc_roi,mtoc_roi,nuc_roi,dependent_specks):
	result_overlay = Overlay()


	asc_roi.setSize(3)
	asc_roi.setStrokeColor(Color.white)
	asc_roi.setPointType(1)

	mtoc_roi.setSize(3)
	mtoc_roi.setStrokeColor(Color.green)
	mtoc_roi.setPointType(1)


	dependent_specks.setStrokeColor(Color.red)
	dependent_specks.setSize(3)
	dependent_specks.setPointType(1)

	result_overlay.add(asc_roi)
	result_overlay.add(mtoc_roi)
	result_overlay.add(nuc_roi)
	result_overlay.add(dependent_specks)
	return result_overlay
def count_specks_in_nuclei(imp):
	channels=ChannelSplitter.split(imp)
	asc = channels[0]
	peri = channels[1]
	nuc = channels[2]

	nuclei,activated_nuclei,act_nuc_radius = segment_nuclei(nuc.duplicate())
	asc_roi =segment_speck(asc.duplicate())



	specks_in_nuclei = PointRoi()
	for speck in asc_roi:
		for nucleus in nuclei:
			if nucleus.contains(speck.x,speck.y):
				specks_in_nuclei.addPoint(speck.x,speck.y)
	overlay = Overlay()
	overlay.add(specks_in_nuclei)
	for nuc in nuclei:
		overlay.add(nuc)
	imp.updateAndDraw()
	imp.setOverlay(overlay)
	return specks_in_nuclei
def run_mtoc_speck_count_analysis(imp,max_mtoc_speck_distance):
	channels=ChannelSplitter.split(imp)
	asc = channels[0]
	peri = channels[1]
	nuc = channels[2]

	nuclei,activated_nuclei,act_nuc_radius = segment_nuclei(nuc.duplicate())
	asc_roi =segment_speck(asc.duplicate())
	mtoc_roi = segment_mtoc(peri.duplicate())


	dependent_specks = find_mtoc_dependent_specks(max_mtoc_speck_distance,asc_roi,mtoc_roi,act_nuc_radius)
	img_results = {
	"ASC-Specks":asc_roi.getCount(0),
	"MTOCS": mtoc_roi.getCount(0),
	"Nuclei": len(activated_nuclei),
	"ASC-Specks in MTOC":dependent_specks.getCount(0),
	"ASC-Specks in MTOC %":float(dependent_specks.getCount(0))/float(asc_roi.getCount(0))*100
	}
	result_overlay =create_result_overlays(asc_roi,mtoc_roi,act_nuc_radius,dependent_specks)
	return result_overlay,img_results
def run_and_save_analysis(imp,output_path):
	overlay,table = run_mtoc_speck_count_analysis(imp,SPECK_MTOC_ASSOCIATION_DISTANCE)
	imp.setOverlay(overlay)
	imp.updateAndDraw()
	IJ.run(imp, "Flatten", "")
	IJ.saveAs(imp, "PNG", output_path)
	return table
def analyze_current_image()
	imp = IJ.getImage()
	overlay,table = run_mtoc_speck_count_analysis(imp,SPECK_MTOC_ASSOCIATION_DISTANCE)
	imp.setOverlay(overlay)
	imp.updateAndDraw()
	IJ.log("Processed Current Image. Results: \n".format(table))

def analyze_folder():

	# regex to extract groups and conditions from filename
	GROUP_REGEX = r".*-(WT|DeltaExon3)-.*"
	CL_REGEX = r".*-(cLF12|cEX260)-.*"
	COND_REGEX = r".*([0-9]h)-TILES.*"
	output_dir = r"."
	# Allowed image extensions
	IMAGE_EXTS = (".tif", ".tiff", ".png", ".jpg")

	dc = DirectoryChooser("Choose input folder")
	inputDir = dc.getDirectory()
	if inputDir is None:
	    raise RuntimeError("No folder selected")

	rt = ResultsTable()
	row = 0

	for fname in sorted(os.listdir(inputDir)):

	    if not fname.lower().endswith(IMAGE_EXTS):
	        continue

	    path = os.path.join(inputDir, fname)
	    imp = IJ.openImage(path)
	    if imp is None:
	        continue

	    IJ.log("Processing: " + fname)

	    # extract group from filename
	    match = re.match(GROUP_REGEX, fname)
	    group = match.group(1) if match else "Unknown"

		# extract condition
	    match = re.match(COND_REGEX, fname)
	    cond = match.group(1) if match else "Unknown"

	    match = re.match(CL_REGEX, fname)
	    cl = match.group(1) if match else "Unknown"
	    # run user pipeline
	    results = run_and_save_analysis(imp,output_path = os.path.join(output_dir,os.path.basename(path)))

	    # ---- write results ----
	    rt.setValue("Filename", row, fname)
	    rt.setValue("Group", row, group)
	    rt.setValue("Nigericin", row, cond)
	    rt.setValue("CellLine", row, cl)

	    for key, value in results.items():
	        rt.setValue(key, row, value)

	    row += 1
    	imp.close()

	rt.show("Batch Results")

	IJ.log("Done. Processed {} images.".format(row))






analyze_folder()
#imp = IJ.getImage()
#run_and_save_analysis(imp,"")
#count_specks_in_nuclei(imp)







