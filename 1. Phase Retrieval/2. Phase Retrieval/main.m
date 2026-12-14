% =========================================================================
%  Project: Cryo-FLM Phase Retrieval and Localization Toolboxes
%
%  Description:
%    This script retrieves the pupil function and the Zernike coefficients
%    of the wavefront from a single-bead z-stack using MLE-based phase
%    retrieval (Supplementary Software 1). The retrieved PSF model can be
%    used for 3D localization (Supplementary Software 3).
%
%  Copyright (c) 2025 The Huang Lab
%  All Rights Reserved.
%
%  Laboratory:
%    The Huang Lab
%    Weldon School of Biomedical Engineering
%    Purdue University
%    West Lafayette, Indiana, USA
%
%  Author: Hongjia Li
%  Version: 1.1
%  Date: 2026-12-13
% =========================================================================


clc;
close all;

%% ------------------------------------------------------------------------
% Add Required Paths
% -------------------------------------------------------------------------
rootdir = fileparts(mfilename('fullpath'));
addpath(fullfile(rootdir, 'Support', 'tag', 'RC1', 'PSF Toolbox'));

%% ------------------------------------------------------------------------
% Select the dataset (same as in '1. Crop Single Beads')
% -------------------------------------------------------------------------
% 'RT'   : 3. Test Data/1. Bead Stack RT   (11 planes, -1.0 to 1.0 um)
% 'Cryo' : 3. Test Data/2. Bead Stack Cryo (15 planes, -1.4 to 1.4 um)
dataset = 'RT';

switch dataset
    case 'RT'
        data_dir = fullfile(rootdir, '..', '3. Test Data', '1. Bead Stack RT');
        Zpos_plane1 = -1.0:0.2:1.0;
    case 'Cryo'
        data_dir = fullfile(rootdir, '..', '3. Test Data', '2. Bead Stack Cryo');
        Zpos_plane1 = -1.4:0.2:1.4;
    otherwise
        error('dataset must be ''RT'' or ''Cryo''.');
end

%% ------------------------------------------------------------------------
% Output Directory Configuration
% -------------------------------------------------------------------------
save_dir = fullfile(data_dir, 'Results');


%% ------------------------------------------------------------------------
% Initialize PRPSF Object and Set Parameters
% -------------------------------------------------------------------------
disp('Generating pupil function and estimating aberration using Phase Retrieval');

probj = PRPSF();

% CCD camera properties
probj.CCDoffset = 100;
probj.Gain = 7;

% Optical system configuration
probj.PRstruct.NA = 0.9;
probj.PRstruct.Lambda = 0.525;  % Wavelength in µm
probj.PRstruct.RefractiveIndex = 1;
probj.Pixelsize = 0.130;        % µm/pixel

% PSF model: 'scalar' (used for all analyses in the paper) or 'vectorial'
probj.PSFmode = 'scalar';
probj.RefractiveIndexSample = 1.33;   % vitreous ice, used by the vectorial model

% Phase retrieval and PSF settings
probj.PSFsize = 256;
probj.SubroiSize = 40;
probj.ZernikeorderN = 7;
probj.PSF_size_forMLE = 16;
probj.resizeFactor = 1;

%% ------------------------------------------------------------------------
% Set Z positions (in microns) for the focal stack
% -------------------------------------------------------------------------
% Zpos_plane1 is set with the dataset above (axial positions in um,
% relative to the focal plane of the bead). Adjust it for your own data.
% (probj.Zpos is set after the optional drift correction below)
probj.Zindstart = 1;
probj.Zindend = numel(Zpos_plane1);
probj.Zindstep = 1;

%% ------------------------------------------------------------------------
% Load Bead Data and Noise Data
% -------------------------------------------------------------------------
% Sub-regions cropped in '1. Crop Single Beads' (Y x X x Z, in ADU):
%   subregion_ch1_s.mat : single bead (signal)
%   subregion_ch1_n.mat : bead-free region (background)
% The number of planes must match numel(Zpos_plane1).
file_s = fullfile(data_dir, 'subregion_ch1_s.mat');
file_n = fullfile(data_dir, 'subregion_ch1_n.mat');
if ~exist(file_s, 'file') || ~exist(file_n, 'file')
    error(['Cropped sub-regions not found in %s.\n' ...
           'Run the scripts in ''1. Crop Single Beads'' first.'], data_dir);
end
S = load(file_s, 'subregion_ch1_s');
N = load(file_n, 'subregion_ch1_n');
input_beadData = double(S.subregion_ch1_s);   % Signal
input_noiseData = double(N.subregion_ch1_n);  % Background
if size(input_beadData, 3) ~= numel(Zpos_plane1)
    error('The bead stack has %d planes, but Zpos_plane1 has %d positions.', ...
        size(input_beadData, 3), numel(Zpos_plane1));
end

%% ------------------------------------------------------------------------
% Optional Drift Correction (Supplementary Note 2.3)
% -------------------------------------------------------------------------
% Leave drift_file empty to skip. Otherwise, drift_file must contain a
% variable drift_matrix with one row per plane (Nz x 2 or Nz x 3):
%   [dx dy] in pixels, and optionally dz in microns, giving the displacement
%   of the bead in each plane relative to its drift-free position.
% The bead stack is shifted back by -[dx dy], and dz is added to the
% nominal axial positions. The background stack is not changed.
drift_file = '';   % e.g. fullfile(data_dir, 'drift_matrix.mat')

if ~isempty(drift_file)
    D = load(drift_file, 'drift_matrix');
    [input_beadData, Zpos_plane1] = apply_drift_correction( ...
        input_beadData, D.drift_matrix, Zpos_plane1);
    disp('Drift correction applied to the bead stack.');
end
probj.Zpos = Zpos_plane1;

probj.BeadData = input_beadData;
probj.NoiseData = input_noiseData;

%% ------------------------------------------------------------------------
% Set Initial Phase Coefficients
% -------------------------------------------------------------------------
num_terms=(probj.ZernikeorderN + 1) * (probj.ZernikeorderN + 2) / 2+2; %aberrations and Intensity&bg
probj.phase_coefficients = zeros(1, num_terms);
probj.phase_coefficients(end-1) = 0.2;
probj.phase_coefficients(end) = 0.1;


%% ------------------------------------------------------------------------
% Preprocessing Steps
% -------------------------------------------------------------------------
probj.prepdata();          % Normalize and format input data
probj.precomputeParam();   % Precompute Fourier and Zernike bases
probj.findXYshift();       % Estimate XY shift between frames
probj.datapreprocess();    % Apply shift correction and cropping

%% ------------------------------------------------------------------------
% Generate Model PSF and Estimate Initial Phase
% -------------------------------------------------------------------------
probj.genMpsf();
probj.estdata();


switch dataset
    case 'RT'
        probj.precalsigma();
    case 'Cryo'
        probj.gBlur = 1;
end
disp(['Gaussian blur kernel size: [', num2str(probj.gBlur), ']']);


if ~exist(save_dir, 'dir')
    mkdir(save_dir);
    disp('Folder created successfully!');
else
    disp('Folder already exists.');
end

%% ------------------------------------------------------------------------
% Phase Retrieval Loop (Iterative Optimization)
% -------------------------------------------------------------------------
max_iterations = 1;
% The initial Zernike coefficients are drawn at random (phaseretrieve.m).
% Fix the seed so that the results are reproducible. Each iteration uses a
% different seed (rng_seed + iteration - 1), i.e. a different starting point.
rng_seed = 1;

for iteration = 1:max_iterations
    disp(['Iteration ', num2str(iteration), ' of ', num2str(max_iterations)]);
    rng(rng_seed + iteration, 'twister');

    % Clear previous iteration metrics
    probj.ncc_values = [];
    probj.mse_values = [];
    probj.loglikelihood_values = [];
    
    tic;                            % start timing
    % Perform phase retrieval update
    probj.phaseretrieve();
    elapsedTime = toc;              % stop and store elapsed time

    fprintf("Phase retrieval took %.3f seconds.\n", elapsedTime);

    % Save intermediate results
    save(fullfile(save_dir, ['PR-PSF_iteration_', num2str(iteration), '.mat']), 'probj');

    % Optional: Generate diagnostic plots
    % probj.generate_pm();
    % probj.genPRfigs('PSF');
    % probj.genPRfigs('pupil');
    % probj.plot_similarity(probj.ncc_values, 'Normalized Cross Correlation');
    % probj.plot_similarity(probj.mse_values, 'Mean Square Estimation');
    % probj.plot_similarity(probj.loglikelihood_values, 'Likelihood');
end

disp('Phase-retrieval process completed.');
