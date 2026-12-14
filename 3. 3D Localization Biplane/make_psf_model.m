function psfobj = make_psf_model(probj, phase_coefficients, imsz)
% MAKE_PSF_MODEL - Build a PSF_zernike_cryoFM object from a phase retrieval
% result.
%
%   psfobj = make_psf_model(probj, phase_coefficients, imsz)
%
% Inputs:
%   probj              - PRPSF object saved by phase retrieval (PR-PSF_*.mat)
%   phase_coefficients - Zernike phase coefficients (without the two
%                        intensity/background terms). Use
%                        probj.phase_coefficients(1:end-2) for the retrieved
%                        model, or zeros(...) for an aberration-free model.
%   imsz               - image size (pixels)
%
% Hongjia Li, The Huang Lab, Purdue University, 2026

    PRstruct = probj.PRstruct;
    PRstruct.Lambda = 0.525;                     % Wavelength (µm)

    psfobj = PSF_zernike_cryoFM(PRstruct);
    psfobj.ZernikeorderN = probj.ZernikeorderN;
    psfobj.Boxsize = imsz;
    psfobj.Pixelsize = probj.Pixelsize;
    psfobj.PSFsize = 128;
    psfobj.nMed = PRstruct.RefractiveIndex;
    psfobj.PRstruct.SigmaX = 2;
    psfobj.PRstruct.SigmaY = 2;
    psfobj.phase_coefficients = phase_coefficients;
    psfobj.precomputeParam();
    psfobj.genZernike();
    psfobj.genPupil();
end
