function [loc, crlb] = localize_biplane(sub1, sub2, psfobj, dist_biplane, x0)
% LOCALIZE_BIPLANE - MLE 3D localization of biplane images with a
% spline-interpolated PSF model (GPU, CUDA MEX).
%
%   [loc, crlb] = localize_biplane(sub1, sub2, psfobj, dist_biplane, x0)
%
% Inputs:
%   sub1, sub2   - imsz x imsz x Nfit images of plane 1 and plane 2 (photons)
%   psfobj       - PSF model used for fitting (from make_psf_model).
%                  It is modified here, so build a new one for each call.
%   dist_biplane - plane separation (µm)
%   x0           - Nfit x 7 initial guess [x y z I1 I2 bg1 bg2]
%                  (x, y in pixels, z in µm)
%
% Outputs:
%   loc  - Nfit x 7 fitted parameters [x y z I1 I2 bg1 bg2]
%   crlb - Nfit x 7 Cramér–Rao lower bound (variance) of each parameter,
%          evaluated with the fitting model at the fitted position
%
% This function contains steps 3–7 of main.m.
%
% Hongjia Li, The Huang Lab, Purdue University, 2026

    bin = 4;            % Binning factor of the sampled PSF
    Nzs = 601;          % Number of axial samples of the spline model
    iterateN = 400;     % Number of iterations
    lambda_reg = 0;     % Regularization parameter

    bxsz = size(sub1, 1);
    pxsz = psfobj.Pixelsize;
    psf_size = psfobj.PSFsize;

    % Sampled biplane PSF and spline coefficients
    [samplepsf, startx, starty, startz, dz, dx] = ...
        gensamplepsf_biplane(psfobj, pxsz, psf_size * bin, bxsz, bin, Nzs, dist_biplane);

    samplepsf_cuda = [];
    samplepsf_4d = [];
    for ii = 1:2
        reshaped = permute(reshape(samplepsf{ii}, bxsz * bin, bxsz * bin, Nzs), [2, 1, 3, 4]);
        samplepsf_cuda = cat(3, samplepsf_cuda, reshaped);
        samplepsf_4d = cat(4, samplepsf_4d, reshaped);
    end
    samplepsf_cuda = single(samplepsf_cuda);
    st1 = genpsfstruct(samplepsf_4d(:, :, :, 1), dx, dz, 'matrix');
    st2 = genpsfstruct(samplepsf_4d(:, :, :, 2), dx, dz, 'matrix');
    st = catstruct(st1, st2, 3);

    % Data and initial guess
    Nfit = size(sub1, 3);
    data_cuda = single(reshape(cat(4, double(sub1), double(sub2)), [], 1));
    coords_cuda = single(reshape(repmat([1; 1; 0], 1, Nfit), [], 1));
    x0i = single(reshape(x0', Nfit * 7, 1));

    [P_cuda, ~, crlb_cuda, ~, ~] = mex_loc_spline_biplane_32x( ...
        data_cuda, coords_cuda, samplepsf_cuda, ...
        dx, dz, startx, starty, startz, ...
        iterateN, Nfit, lambda_reg, x0i, ...
        single(st.Fx), single(st.Fy), single(st.Fz), ...
        single(st.Fxy), single(st.Fxz), single(st.Fyz), single(st.Fxyz));
    clear mex_loc_spline_biplane_32x;

    loc = double(reshape(P_cuda, 7, Nfit)');
    crlb = double(reshape(crlb_cuda, 7, Nfit)');
end
