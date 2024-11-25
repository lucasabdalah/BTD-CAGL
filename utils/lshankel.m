function [h, H] = lshankel(H)
% LSHANKEL - Computes the lower triangular Hankel vector and optionally reconstructs the Hankel matrix.
%
% This function takes a Hankel matrix `H` and computes a lower triangular 
% Hankel vector `h` by averaging the diagonals of the matrix. It can also 
% reconstruct the Hankel matrix from the computed vector if requested.
%
% Input:
%   H - Input Hankel matrix from which the vector will be extracted.
%
% Outputs:
%   h - Lower triangular Hankel vector computed from the matrix `H`.
%   H - Reconstructed Hankel matrix (optional output).
%

% Initialize the Hankel vector h with zeros, with a size equal to 
% the sum of dimensions of H minus 1
h = zeros(sum(size(H)) - 1, 1);

% Flip the Hankel matrix H left to right to prepare for diagonal extraction
H = fliplr(H);

% Loop through each possible diagonal of the flipped Hankel matrix
for i = 1:length(h)
    % Calculate the mean of the diagonal elements at the current index
    h(i) = mean(diag(H, i - size(H, 1))); 
    % The offset (i - size(H, 1)) adjusts the diagonal to the correct position
end

% Flip the Hankel vector h upside down to restore the original order
h = flipud(h);

% If a second output is requested
if nargout == 2
    % Reconstruct the Hankel matrix from the lower triangular vector h
    H = hankel(h(1:size(H, 1)), h(size(H, 1):end)); 
    % The first part of h forms the first column, and the second part forms the first row
end
end