# Cryo-FLM-aberrations

This toolbox is distributed as accompanying software for manuscript: Hongjia Li, Lauren Ann Metskas and Fang Huang, "Systematic Characterization of Optical Aberrations Reveals Cryo-FLM Localization Fidelity "


# Abstract

Cryo-correlative light and electron microscopy (cryo-CLEM) facilitates in situ imaging and structural analysis by combining the molecular specificity of fluorescence microscopy with the ultrastructural resolution of cryo-electron microscopy. By further combining single-molecule localization with cryo-CLEM, molecular positions of individual emitters can be revealed in the context of the electron density map of a cell, providing unique insights into profound questions in cell biology and virology. However, cryogenic fluorescence light microscopy (cryo-FLM) suffers from severe and spatially heterogeneous optical aberrations that distort the point spread function, limiting the accuracy of molecular localizations as well as downstream cryo-transmission electron microscopy workflows. Here, we present a systematic and quantitative analysis of optical aberrations in three cryo-FLM systems, arising from system imperfections, refractive index mismatch and sample-induced heterogeneities. Cryogenic imaging increased the wavefront error by more than an order of magnitude compared with room temperature, and the aberrations varied several-fold within and across fields of view, differing substantially even between neighboring positions. Critically, point spread function models calibrated at one position led to localization errors of about 100 nm at another, challenging the feasibility of precise molecular positioning within the vitrified specimen. Our findings show that aberration calibrations cannot be reliably transferred across positions and highlight the necessity of in situ point spread function estimation directly from the fluorescent molecules to achieve nanometer-scale localization in cryo-FLM. The experimental pipeline developed in this work establishes a tool to assess optical performance in cryo-CLEM and cryogenic focused ion beam milling workflows as the field strives toward accurate and precise molecular localization.



# Codes

We provide three MATLAB toolboxes as supplementary software for this manuscript:

1. MLE-based Phase Retrieval Algorithm - For retrieving point spread function (PSF) models from bead image stacks.
2. Data Simulation for Biplane Setup - For generating simulated biplane datasets.
3. 3D Localization for Biplane Setup - For high-precision single-molecule localization in biplane microscopy.



# System Requirements

* Operating System: Windows 7 or later (64-bit).
* MATLAB: R2023b (64-bit) or newer. Download from MathWorks.
* GPU \& Drivers: CUDA 12-compatible graphics driver. Download from NVIDIA CUDA 12.0 Archive.
* DIPimage Toolbox: Version 2.9. Download from https://diplib.org.
* MATLAB Statistics and Machine Learning Toolbox (poissrnd, used by the data simulation and the localization error evaluation).

The localization MEX file (mex\_loc\_spline\_biplane\_32x.mexw64) requires 64-bit Windows and an NVIDIA GPU. Phase retrieval and data simulation run on any operating system. Tested on Windows 11 (64-bit) with MATLAB R2023b, DIPimage 2.9 and an NVIDIA GeForce RTX 3090 (CUDA 12). Step-by-step instructions are given in User Manual.pdf.

# Installation Guide

1. Install MATLAB R2023b or newer with the Statistics and Machine Learning Toolbox, and DIPimage 2.9.
2. For 3D localization, install an NVIDIA driver compatible with CUDA 12.
3. Download or clone this repository. No compilation is needed; all scripts add the required folders to the MATLAB path themselves.
4. In 1. Phase Retrieval/1. Crop Single Beads, set dipimage\_dir at the top of the two crop scripts to your DIPimage installation.

Typical install time on a normal desktop computer: about 5 minutes (excluding MATLAB).



# Demo

All demos use the example data in this repository and run without changing any parameter. Run times depend on the parameters (for example, the number of planes, photon numbers, frames and iterations); the run time below is for the default settings on a desktop computer with an NVIDIA GeForce RTX 3090.

1. Phase retrieval: run 1. Phase Retrieval/2. Phase Retrieval/main.m (dataset = 'RT' or 'Cryo'), then visualize\_all\_results.m.
   Expected output in 3. Test Data/<dataset>/Results: PR-PSF\_iteration\_1.mat (retrieved PSF model, pupil function and Zernike coefficients), figures of the measured and fitted PSFs (XY and XZ), the retrieved pupil phase, and the NCC, MSE and log-likelihood during optimization. Example results are included for comparison.
   Expected run time: about 200 s (one iteration).
2. Data simulation: run 2. Data Simulation Biplane/gen\_simuPSFs\_biplane\_cryofm\_multiphotons.m.
   Expected output: one folder per photon number in test\_data\_simulation, each containing subregions\_beads1.mat (32 × 32 × 1,500 images per plane).
3. 3D localization: run 3. 3D Localization Biplane/main.m.
   Expected output in loc\_results: the fitted x, y, z positions (.mat) and a plot of z localization versus frame, which follows the simulated staircase from −0.7 to 0.7 µm. An example result is included.
4. Localization error: run 3. 3D Localization Biplane/evaluate\_localization\_error.m.
   Expected output in loc\_results/localization\_error: a table and figure of the bias, CRLB, predicted RMSE and simulated RMSE versus photon number. With fit\_model = 'matched', the predicted RMSE equals the CRLB.



# Instructions for Use

To analyze your own data:
1. Save the bead z-stack as Beads\_stack.mat (variable ims) in a new folder, crop the bead and background subregions with the scripts in 1. Crop Single Beads, and set data\_dir and Zpos\_plane1 in main.m.
2. Set the camera (CCDoffset, Gain) and optical parameters (NA, Lambda, RefractiveIndex, Pixelsize) of your system in main.m and visualize\_all\_results.m. Optionally, supply a drift-correction matrix (drift\_file).
3. Use the resulting PR-PSF\_iteration\_#.mat as the PSF model (aberration\_file or true\_model\_file) in the simulation, localization and localization error scripts.

Detailed parameter descriptions are given in User Manual.pdf, and step-by-step protocols for evaluating aberrations on other cryo-FLM systems are given in Supplementary Note 5 of the manuscript.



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
