function [hr, Hr] = extsources(A, B, Ls, downfac)
% EXTSOURCES - Extracts sources from matrix blocks and applies downsampling if needed.
%
% This function computes the product of block matrices A and B, extracts
% Hankel matrices from the results, and applies downsampling with a low-pass
% filter if specified. It returns both the Hankel matrices and the original 
% block matrix products.
%
% Inputs:
%   A       - Matrix representing one set of source components.
%   B       - Matrix representing another set of source components.
%   Ls      - A vector specifying the block sizes of A and B.
%   downfac - Downsampling factor (if downfac > 1, downsampling is applied).
%
% Outputs:
%   hr - Cell array containing the Hankel matrices (possibly downsampled).
%   Hr - Cell array containing the original block matrix products.
%
% Note: The function assumes that 'filter_FIR_downsample10.mat' contains
% a low-pass filter 'h' for use in downsampling.

% Load low-pass filter from a MAT file (used when downsampling)
lpfilt = load('filter_FIR_downsample10.mat', 'h');

% R is the number of blocks, determined by the length of the Ls vector
R = length(Ls);

% Preallocate cell arrays for Hr (matrix products) and hr (Hankel matrices)
Hr = cell(1, R);  % Cell array to store matrix products
hr = cell(1, R);  % Cell array to store Hankel matrices

% Calculate the delay caused by the low-pass filter if downsampling is applied
if downfac == 1
    t0_delay = 0; % No delay if no downsampling
else
    % Calculate delay based on filter length
    t0_delay = floor(length(lpfilt.h) / 2) - 1;
end

% Loop over each block in A and B as specified by Ls
for r = 1:R
    % Determine the range of indices for the current block based on Ls
    iir = sum(Ls(1:r-1)) + 1 : sum(Ls(1:r));
    
    % Compute the block matrix product for the current block
    Hr{r} = A(:, iir) * B(:, iir).';
    
    % Extract the Hankel matrix from the product using lshankel function
    hr{r} = lshankel(Hr{r});
    %hr{r} = hr{r} + mean(fit0);

    % Apply downsampling if downfac > 1
    if downfac > 1
        hr{r} = interp(hr{r}, downfac);  % Interpolate the signal for downsampling
    end
    
    %hr{r} = hr{r}(t0_delay+1:end);
    %hr{r} = hr{r} - mean(fit0)
end