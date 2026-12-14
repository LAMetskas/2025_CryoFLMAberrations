Input: biplane dataset (32*32 pixel, 4D); PSF model;

Run : main.m

Change the initial guess for your case, including intensity (signal photon number) + background 

Localization error (bias, CRLB and RMSE)

Run : evaluate_localization_error.m

Simulates biplane images from the true PSF model of an emitter and fits them
with a matched, aberration-free or mismatched model (fit_model). It reports
  - the predicted RMSE = sqrt(bias^2 + CRLB^2), with the bias from noise-free
    images (as in Fig. 5 of the manuscript), and
  - the simulated RMSE from images with Poisson noise (as in Supplementary
    Figs. 11, 12c and 13b),
for each photon number. Results are saved as a .csv table and a figure in
loc_results/localization_error.
Helper functions: make_psf_model.m, simulate_biplane_images.m,
localize_biplane.m.
