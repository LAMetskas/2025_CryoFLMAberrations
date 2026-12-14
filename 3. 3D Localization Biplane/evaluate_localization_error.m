% =========================================================================
%  Project: Cryo-FLM Phase Retrieval and Localization Toolboxes
%
%  Description:
%    Evaluates the 3D localization error caused by a PSF model mismatch.
%    Biplane images are simulated from the TRUE PSF model of an emitter
%    and fitted with a FITTING model (matched, aberration-free or the
%    model from another position). Two estimates of the RMSE are given:
%
%    1. Predicted RMSE (Fig. 5 of the manuscript)
%         RMSE = sqrt(bias^2 + CRLB^2)
%       The bias is obtained by fitting noise-free images, and the CRLB is
%       that of the true model. The RMSE of the matched model equals the
%       CRLB.
%    2. Simulated RMSE (Supplementary Figs. 11, 12c and 13b)
%       Images with Poisson noise (n_noise realizations per z position)
%       are fitted, and the RMSE is computed from the fitted positions.
%
%    Lateral RMSE = sqrt(mean(dx^2 + dy^2)), axial RMSE = sqrt(mean(dz^2)),
%    3D RMSE = sqrt(lateral^2 + axial^2), averaged over all z positions
%    (and noise realizations).
%
%  Copyright (c) 2026 The Huang Lab
%  All Rights Reserved.
%
%  Laboratory:
%    The Huang Lab
%    Weldon School of Biomedical Engineering
%    Purdue University
%    West Lafayette, Indiana, USA
%
%  Author: Hongjia Li
%  Version: 1.0
%  Date: 2026-12-13
% =========================================================================

clc; close all;

%% ========================== 1. PARAMETERS ===============================
rootdir = fileparts(mfilename('fullpath'));
addpath(rootdir);
addpath(fullfile(rootdir, 'toolbox', 'tag', 'RC1', 'PSF Toolbox'));

% --- PSF models (phase retrieval results, PR-PSF_iteration_*.mat) ---
% True model: the emitter that is imaged.
true_model_file = fullfile(rootdir, '..', '1. Phase Retrieval', '3. Test Data', ...
    '1. Bead Stack RT', 'Results', 'PR-PSF_iteration_1.mat');
% Fitting model:
%   'matched'         - the true model itself
%   'aberration-free' - all Zernike phase coefficients set to zero
%   a file name       - the model retrieved at another position
fit_model = 'aberration-free';

% --- Simulation ---
photons      = [1000 2000 5000 10000 20000 50000 100000]; % Total signal photons (both planes)
bg           = 200;              % Background photons per pixel per plane
zpos         = -0.7:0.1:0.7;     % Axial positions (µm)
dist_biplane = 1;                % Plane separation (µm)
imsz         = 32;               % Image size (pixels)
n_noise      = 100;              % Poisson noise realizations per z position
seed         = 1;                % Random seed (reproducible noise)

% --- Output ---
save_dir = fullfile(rootdir, 'loc_results', 'localization_error');
if ~exist(save_dir, 'dir'); mkdir(save_dir); end

%% ========================== 2. LOAD MODELS ==============================
T = load(true_model_file);
probj = T.probj;
coef_true = probj.phase_coefficients(1:end-2);   % remove intensity/background terms

if ischar(fit_model) && strcmp(fit_model, 'matched')
    coef_fit = coef_true;  fit_name = 'matched';
elseif ischar(fit_model) && strcmp(fit_model, 'aberration-free')
    coef_fit = zeros(size(coef_true));  fit_name = 'aberration-free';
else
    F = load(fit_model);
    coef_fit = F.probj.phase_coefficients(1:end-2);
    [~, fit_name] = fileparts(fit_model);
    if abs(F.probj.Pixelsize - probj.Pixelsize) > 1e-6
        warning('The two models have different pixel sizes.');
    end
end

px_nm = probj.Pixelsize * 1000;
zpos = zpos(:);
Nz = numel(zpos);
xy_center = imsz / 2 + 0.5;      % Initial x, y guess (pixels), as in main.m

%% ========================== 3. EVALUATION ===============================
nP = numel(photons);
R = nan(nP, 12);
rng(seed);
for ip = 1:nP
    N = photons(ip);
    fprintf('Photons: %d\n', N);

    % Noise-free images from the true model
    [mu1, mu2] = simulate_biplane_images(make_psf_model(probj, coef_true, imsz), ...
        zpos, N, bg, dist_biplane);
    % Initial guess at the image center and the true z, as in main.m
    x0 = [repmat(xy_center, Nz, 2), zpos, repmat([N/2, N/2, bg, bg], Nz, 1)];

    % (a) Matched fit of noise-free images: reference position and CRLB
    [loc_m, crlb_m] = localize_biplane(mu1, mu2, ...
        make_psf_model(probj, coef_true, imsz), dist_biplane, x0);
    origin = mean(loc_m(:, 1:2), 1);              % true x, y in fitting coordinates (pixels)
    crlb_xy = sqrt(mean(crlb_m(:, 1) + crlb_m(:, 2))) * px_nm;
    crlb_z  = sqrt(mean(crlb_m(:, 3))) * 1000;

    % (b) Bias: fit noise-free images with the fitting model
    loc_0 = localize_biplane(mu1, mu2, ...
        make_psf_model(probj, coef_fit, imsz), dist_biplane, x0);
    [bias_xy, bias_z] = rmse_xyz(loc_0, origin, zpos, px_nm);

    % (c) Predicted RMSE
    pred_xy = sqrt(bias_xy^2 + crlb_xy^2);
    pred_z  = sqrt(bias_z^2 + crlb_z^2);

    % (d) Simulated RMSE: fit images with Poisson noise
    d1 = poissrnd(repmat(mu1, 1, 1, n_noise));
    d2 = poissrnd(repmat(mu2, 1, 1, n_noise));
    loc_n = localize_biplane(d1, d2, ...
        make_psf_model(probj, coef_fit, imsz), dist_biplane, repmat(x0, n_noise, 1));
    [meas_xy, meas_z] = rmse_xyz(loc_n, origin, repmat(zpos, n_noise, 1), px_nm);

    R(ip, :) = [bias_xy, bias_z, hypot(bias_xy, bias_z), ...
                crlb_xy, crlb_z, hypot(crlb_xy, crlb_z), ...
                pred_xy, pred_z, hypot(pred_xy, pred_z), ...
                meas_xy, meas_z, hypot(meas_xy, meas_z)];
end

%% ========================== 4. SAVE AND PLOT ============================
Tres = array2table([photons(:), R], 'VariableNames', {'Photons', ...
    'BiasXY_nm', 'BiasZ_nm', 'Bias3D_nm', 'CRLBxy_nm', 'CRLBz_nm', 'CRLB3D_nm', ...
    'PredXY_nm', 'PredZ_nm', 'Pred3D_nm', 'SimXY_nm', 'SimZ_nm', 'Sim3D_nm'});
disp(Tres);
writetable(Tres, fullfile(save_dir, sprintf('localization_error_%s.csv', fit_name)));

f = figure('Position', [100 100 900 320]);
ttl = {'Lateral', 'Axial', '3D'};
for k = 1:3
    subplot(1, 3, k);
    loglog(photons, R(:, 6 + k), 'k-', 'LineWidth', 1.2); hold on;
    loglog(photons, R(:, 9 + k), 'ko', 'MarkerFaceColor', [0.6 0.6 0.6]);
    loglog(photons, R(:, 3 + k), 'k--');
    xlabel('Photon number'); ylabel(sprintf('%s RMSE (nm)', ttl{k}));
    title(sprintf('%s (%s model)', ttl{k}, fit_name));
    if k == 1, legend({'Predicted', 'Simulated (Poisson)', 'CRLB'}, 'Location', 'southwest'); end
end
saveas(f, fullfile(save_dir, sprintf('localization_error_%s.png', fit_name)));
saveas(f, fullfile(save_dir, sprintf('localization_error_%s.fig', fit_name)));

disp('Finished!');

%% ========================== LOCAL FUNCTION ==============================
function [e_xy, e_z] = rmse_xyz(loc, origin, z_true, px_nm)
% Lateral and axial RMSE (nm) of fitted positions; failed fits are excluded.
    ok = all(isfinite(loc(:, 1:3)), 2);
    dx = (loc(ok, 1) - origin(1)) * px_nm;
    dy = (loc(ok, 2) - origin(2)) * px_nm;
    dz = (loc(ok, 3) - z_true(ok)) * 1000;
    e_xy = sqrt(mean(dx.^2 + dy.^2));
    e_z  = sqrt(mean(dz.^2));
end
