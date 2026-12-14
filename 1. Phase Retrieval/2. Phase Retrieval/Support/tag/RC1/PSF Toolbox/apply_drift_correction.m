function [stack_out, zpos_out] = apply_drift_correction(stack, drift, zpos)
% APPLY_DRIFT_CORRECTION - Correct a bead z-stack for stage drift before
% phase retrieval.
%
%   [stack_out, zpos_out] = apply_drift_correction(stack, drift, zpos)
%
% Inputs:
%   stack - Y x X x Nz image stack (one image per axial position)
%   drift - Nz x 2 or Nz x 3 drift-correction matrix, one row per plane,
%           in the same order as the planes of stack:
%             column 1: lateral drift in x (pixels)
%             column 2: lateral drift in y (pixels)
%             column 3: axial drift in z (microns), optional
%           Each row is the displacement of the bead in that plane
%           relative to the reference (drift-free) position. Positive x
%           points to increasing column index, positive y to increasing
%           row index.
%   zpos  - 1 x Nz nominal axial positions (microns)
%
% Outputs:
%   stack_out - drift-corrected stack. Each plane is shifted by -drift
%               using a sub-pixel Fourier shift.
%   zpos_out  - axial positions corrected by the axial drift
%               (zpos + drift(:,3)'); equal to zpos if drift has 2 columns.
%
% Hongjia Li, The Huang Lab, Purdue University, 2026

    [ny, nx, nz] = size(stack);
    if size(drift, 1) ~= nz || ~ismember(size(drift, 2), [2 3])
        error('apply_drift_correction:size', ...
            'drift must be an Nz x 2 or Nz x 3 matrix with Nz = %d rows.', nz);
    end
    if numel(zpos) ~= nz
        error('apply_drift_correction:zpos', ...
            'zpos must have %d elements, one per plane.', nz);
    end

    % Spatial frequency grids (cycles per pixel), in FFT order
    fx = ifftshift((-floor(nx/2):ceil(nx/2)-1) / nx);
    fy = ifftshift((-floor(ny/2):ceil(ny/2)-1) / ny);
    [FX, FY] = meshgrid(fx, fy);

    stack = double(stack);
    stack_out = zeros(ny, nx, nz);
    for k = 1:nz
        dx = drift(k, 1);
        dy = drift(k, 2);
        % Shift by (-dx, -dy) to move the bead back to the reference position
        phase_ramp = exp(2i * pi * (FX * dx + FY * dy));
        stack_out(:, :, k) = real(ifft2(fft2(stack(:, :, k)) .* phase_ramp));
    end

    zpos_out = zpos(:)';
    if size(drift, 2) == 3
        zpos_out = zpos_out + drift(:, 3)';
    end
end
