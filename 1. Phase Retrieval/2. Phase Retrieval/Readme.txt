Supplementary Software 1: MLE-based phase retrieval
====================================================

Requirements
------------
MATLAB with the Optimization Toolbox and the
Image Processing Toolbox.

Files
-----
main.m                   Phase retrieval of one bead z-stack.
visualize_all_results.m  Plots of the measured and retrieved PSFs, the pupil
                         phase and the optimization metrics (NCC, MSE,
                         log-likelihood).
calc_nLogLikelihood.m    Poisson negative log-likelihood used as the cost
                         function.
Support/.../apply_drift_correction.m
                         Optional drift correction of the bead stack before
                         phase retrieval.
measured_psf.mat         Example measured PSF (16 x 16 x 11).
no_aberration_psf.mat    Corresponding aberration-free PSF.
Support/                 PSF toolbox (PRPSF class and Zernike polynomials).

Usage
-----
The three folders form one workflow and should be kept side by side:
  1. Crop Single Beads   crop a bead and a background region
  2. Phase Retrieval     this folder
  3. Test Data           raw bead stacks (Beads_stack.mat) and results

1. Run the two scripts in '1. Crop Single Beads' (see its Readme). They
   save subregion_ch1_s.mat and subregion_ch1_n.mat in the dataset folder.
   The RT example already contains both files.
2. In main.m, set
     dataset              'RT' or 'Cryo'; this also sets Zpos_plane1
                          (RT, -1.0:0.2:1.0; Cryo, -1.4:0.2:1.4 um)
     camera parameters    CCDoffset, Gain
     optical parameters   NA, Lambda (emission wavelength, microns),
                          RefractiveIndex (immersion medium, 1.0 for air),
                          Pixelsize (microns at the sample)
     PSFmode              'scalar' (used for all analyses in the paper) or
                          'vectorial' (two-layer dipole model, ice to air)
   drift_file           optional; a .mat file with drift_matrix (Nz x 2
                          or Nz x 3; dx, dy in pixels and optionally dz in
                          microns, one row per plane). Leave empty to skip.
                          See apply_drift_correction.m in Support.
3. Run main.m. Results are saved in '3. Test Data/<dataset>/Results' as
   PR-PSF_iteration_N.mat and contain the retrieved PSF
   (probj.PSFstruct.PRpsf), the pupil phase (probj.PRstruct.Pupil.phase) and
   the Zernike coefficients (probj.phase_coefficients, Noll 1-36 for
   ZernikeorderN = 7).
4. Run visualize_all_results.m with the same dataset to generate the
   figures in the same Results folder.

The step-by-step protocol, including bead selection and the choice of
parameters, is given in Supplementary Note 5.
