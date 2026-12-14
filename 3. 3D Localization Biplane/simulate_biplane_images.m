function [mu1, mu2] = simulate_biplane_images(psfobj, zpos, photons, bg, dist_biplane)
% SIMULATE_BIPLANE_IMAGES - Noise-free (expected) biplane images of an
% emitter at the image center.
%
%   [mu1, mu2] = simulate_biplane_images(psfobj, zpos, photons, bg, dist_biplane)
%
% Inputs:
%   psfobj       - PSF model from make_psf_model (true model of the emitter)
%   zpos         - axial positions of the emitter (µm), vector of length Nz
%   photons      - total signal photons (both planes together)
%   bg           - background photons per pixel per plane
%   dist_biplane - plane separation (µm); plane 1 at z - d/2, plane 2 at z + d/2
%
% Outputs:
%   mu1, mu2     - imsz x imsz x Nz expected photon counts of the two planes.
%                  Poisson noise can be added with poissrnd(mu1).
%
% Hongjia Li, The Huang Lab, Purdue University, 2026

    zpos = zpos(:);
    Nz = numel(zpos);
    imsz = psfobj.Boxsize;
    mu = zeros(imsz, imsz, Nz, 2);
    offset = [-dist_biplane/2, dist_biplane/2];
    for ch = 1:2
        psfobj.Xpos = zeros(Nz, 1);
        psfobj.Ypos = zeros(Nz, 1);
        psfobj.Zpos = zpos + offset(ch);
        psfobj.genPSF_2();
        psfobj.scalePSF('normal');
        psf = psfobj.ScaledPSFs;
        psf = psf ./ sum(sum(psf, 1), 2);        % normalize each plane
        mu(:, :, :, ch) = psf * (photons / 2) + bg;
    end
    mu1 = mu(:, :, :, 1);
    mu2 = mu(:, :, :, 2);
end
