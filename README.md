# Tibial Fracture Displacement Estimation in Pixels

MATLAB medical image processing pipeline developed for the **Medical Image Processing** (*Processamento de Imagem Médica*) course (MSc in Biomedical Engineering, NOVA FCT). The script segments bone fragments from a grayscale lower-leg X-ray showing a tibial fracture, estimates fragment displacement in pixels across multiple vertical heights, and compares the automated measurement against manual point selection (`ginput`).

## Overview & Methodology
- **Preprocessing:** Applied a `3x3` median filter (`medfilt2`) to reduce contour noise, followed by **CLAHE** (`adapthisteq`) to enhance local contrast and bone boundaries compared to global histogram equalization (`histeq`).
- **Binarization & Watershed Segmentation:** Compared Otsu thresholding (`imbinarize`) and manual intensity thresholds, selecting a manual threshold (`> 120`) to isolate bone structures. Applied an inverted Euclidean distance transform (`bwdist`) with extended-minima marker imposition (`imextendedmin`, `imimposemin`) and `watershed` to separate connected bone regions without over-segmentation.
- **Fragment Selection & Displacement Calculation:** Filtered regions intersecting a fracture-zone ROI (`y = [1200, 1700]`, `x = [450, 800]`), selected the two largest valid fragments, extracted contour points (`bwboundaries`), and computed Euclidean distances across vertical heights (`y = 1250:2:1500`).
- **Validation & Findings:** Compared automated multi-pair displacement estimates against manual measurements (`ginput`), reporting mean displacement, standard deviation, and relative error (%). Key limitations noted in the project report include fixed/manual ROI and threshold parameters, single-image scope, and limited detection in upper fracture regions.

## Repository Contents
- `tibia_fracture_displacement.m` — Main MATLAB image processing, segmentation, and displacement calculation script.
- `03_lower-leg-diaphyseal-spiral-fractures.jpg` — Lower-leg X-ray test image.
- `Projeto_PIM_70616_70328_relatório.pdf` — Project report with methodology, comparison tables, plots, and discussion (in Portuguese).
