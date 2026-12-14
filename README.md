# Cryo-FLM-aberrations

This toolbox is distributed as accompanying software for manuscript: Hongjia Li, Lauren Ann Metskas and Fang Huang, "Systematic Characterization of Optical Aberrations Reveals Cryo-FLM Localization Fidelity "


# Abstract

Cryo-correlative light and electron microscopy (cryo-CLEM) facilitates in situ imaging and structural analysis by combining the molecular specificity of fluorescence microscopy with the ultrastructural resolution of cryo-electron microscopy. By further combining single-molecule localization with cryo-CLEM, molecular positions of individual emitters can be revealed in the context of the electron density map of a cell, providing unique insights into profound questions in cell biology and virology. However, cryogenic fluorescence light microscopy (cryo-FLM) suffers from severe and spatially heterogeneous optical aberrations that distort the point spread function, limiting the accuracy of molecular localizations as well as downstream cryo-transmission electron microscopy workflows. Here, we present a systematic and quantitative analysis of optical aberrations in three cryo-FLM systems, arising from system imperfections, refractive index mismatch and sample-induced heterogeneities. Cryogenic imaging increased the wavefront error by more than an order of magnitude compared with room temperature, and the aberrations varied several-fold within and across fields of view, differing substantially even between neighboring positions. Critically, point spread function models calibrated at one position led to localization errors of about 100 nm at another, challenging the feasibility of precise molecular positioning within the vitrified specimen. Our findings show that aberration calibrations cannot be reliably transferred across positions and highlight the necessity of in situ point spread function estimation directly from the fluorescent molecules to achieve nanometer-scale localization in cryo-FLM. The experimental pipeline developed in this work establishes a tool to assess optical performance in cryo-CLEM and cryogenic focused ion beam milling workflows as the field strives toward accurate and precise molecular localization.



# Codes

We provide three MATLAB toolboxes as supplementary software for this manuscript:

1. MLE-based Phase Retrieval Algorithm - For retrieving point spread function (PSF) models from bead image stacks.
2. Data Simulation for Biplane Setup - For generating simulated biplane datasets.
3. 3D Localization for Biplane Setup - For high-precision single-molecule localization in biplane microscopy.



# Installation Requirements

* Operating System: Windows 7 or later (64-bit).
* MATLAB: R2023b (64-bit) or newer. Download from MathWorks.
* GPU \& Drivers: CUDA 12-compatible graphics driver. Download from NVIDIA CUDA 12.0 Archive.
* DIPimage Toolbox: Version 3.5.2. Download from MATLAB File Exchange.
* MATLAB Statistics and Machine Learning Toolbox (poissrnd, used by the data simulation and the localization error evaluation).

The localization MEX file (mex\_loc\_spline\_biplane\_32x.mexw64) requires 64-bit Windows and an NVIDIA GPU. Phase retrieval and data simulation run on any operating system. Step-by-step instructions are given in User Manual.pdf.



# Dataset and source codes

1\. Demonstration Datasets

   We provide example datasets for testing and demonstration:

* 1\. Phase Retrieval\\3. Test Data\\1. Bead Stack RT\\Beads\_stack.mat: Bead image stack collected under room-temperature conditions.
* 1\. Phase Retrieval\\3. Test Data\\2. Bead Stack Cryo\\Beads\_stack.mat: Bead image stack collected under cryogenic-temperature conditions.

   Each dataset folder also contains the cropped subregions (subregion\_ch1\_s.mat, subregion\_ch1\_n.mat) and example phase retrieval results (Results). Select the dataset with `dataset = 'RT'` or `'Cryo'` at the top of the scripts; all paths are set relative to the scripts.



2\. Phase Retrieval Source Codes

   Folder: 1. Crop Single Beads

* Crop\_single\_beads\_1p.m – Crops subregions (64 × 64 × n) containing a single bead stack for phase retrieval.
* Crop\_single\_noise\_1p.m – Crops subregions (64 × 64 × n) containing only background regions for noise estimation.

   Folder: 2. Phase Retrieval

* main.m – Main script for running MLE-based phase retrieval. Supports a scalar (default, used in the manuscript) or vectorial PSF model (`PSFmode`) and an optional drift-correction matrix (`drift_file`) applied to the bead stack before phase retrieval.
* visualize\_all\_results.m – Visualizes the retrieved results, including measured vs. fitted PSFs, pupil phase, and evaluation metrics.
* calc\_nLogLikelihood.m – Calculates the negative log-likelihood used in phase retrieval optimization.
* Support Folder – Contains all auxiliary functions, including PSF generation, pupil modeling, and other helper utilities. apply\_drift\_correction.m performs the optional drift correction.



3\. Data Simulation Source Codes

   Folder: 2. Data Simulation Biplane

* gen\_simuPSFs\_biplane\_cryofm\_multiphotons.m – Generates biplane simulated datasets with specified photon numbers and aberrations.



4\. 3D Localization Source Codes

   Folder: 3. 3D Localization Biplane

* main.m – Performs GPU-based 3D localization for simulated PSFs.
* genIniguess.m – Estimates initial lateral positions.
* geniniBiplane\_z\_mat\_parfor.m – Estimates initial axial positions.
* genpsf\_biplane\_real.m – Generates PSF models directly from pupil functions.
* gensamplepsf\_biplane.m – Pre-generates channel-specific PSF models.
* cc2.m – Calculates 2D cross-correlation.
* catstruct.m – Concatenates results from the two biplane channels.
* genpsfstruct.m – Computes first-order partial derivatives of a 3D PSF for MLE-based optimization.
* evaluate\_localization\_error.m – Localization error for a matched, aberration-free or mismatched PSF model: predicted RMSE = sqrt(bias² + CRLB²) from noise-free images, and simulated RMSE from images with Poisson noise, versus photon number.
* make\_psf\_model.m – Builds a PSF model from a phase retrieval result.
* simulate\_biplane\_images.m – Generates noise-free biplane images.
* localize\_biplane.m – MLE localization of biplane images (steps 3–7 of main.m).



# Citation



# Acknowledgments

The authors thank Louise Bertrand (Leica Microsystems, Inc.) for technical and applications support and Thomas Klose (Cryo-EM Facility, Purdue University) for assistance with cryo-ET tilt-series collection. For support with cryo-confocal microscopy, we thank the Structural Biology Laboratory and the Cryo-Electron Microscopy Facility at UT Southwestern Medical Center, which are partially supported by grant RP220582 from the Cancer Prevention & Research Institute of Texas (CPRIT). This work was supported by NIAID award 1DP2AI164293-01 to L.A.M. and NIGMS MIRA award R35GM119785 to F.H.

# Copyrights
Users agree to use the script package as is.

This package is provided under Creative Commons copyright license Attribution-NonCommercial-ShareAlike 4.0 International (https://creativecommons.org/licenses/by-nc-sa/4.0/).

This copyright license allows use for noncommercial use only, with attribution to the original package and sharing of all changes under the same license as the original. 
