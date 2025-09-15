function T = mfold(T, dims, irow, icol)
%MFOLD Fold a matrix back into a tensor of specified dimensions
%
%   T = mfold(T, dims, irow, icol)
%
%   This function reconstructs (or "folds") a multidimensional tensor
%   from its matricized form. It is the inverse operation of unfolding:
%
%       X_(irow, icol)  →  X
%
%   where:
%       - irow defines the modes assigned to matrix rows
%       - icol defines the modes assigned to matrix columns
%       - dims specifies the full tensor dimensions
%
%   INPUTS:
%     T     - Input matrix (already unfolded along modes [irow, icol])
%     dims  - Vector with target tensor dimensions [d1, d2, ..., dN]
%     irow  - Vector of modes corresponding to matrix rows
%     icol  - Vector of modes corresponding to matrix columns
%
%   OUTPUT:
%     T     - Reconstructed tensor of size dims
%
%   EXAMPLE:
%     % Suppose we unfold a tensor X (size 3x4x5) along modes 1 and 2
%     X = rand(3,4,5);
%     X12 = reshape(X, [3*4, 5]);   % unfold along (1,2) vs (3)
%
%     % Fold back into the original tensor:
%     X_rec = mfold(X12, [3 4 5], [1 2], 3);
%     norm(X(:) - X_rec(:))  % should be ~0
%
%   See also: munfold, permute, reshape
%
% -------------------------------------------------------------------------

% Ensure mode lists are row vectors, reversed (important for reshape order)
irow = fliplr(irow(:)');  
icol = fliplr(icol(:)');

% Reshape the matrix into a tensor of dimensions dims([irow, icol])
T = reshape(T, dims([irow icol]));

% Restore the original mode ordering
[~, pos] = sort([irow icol]);
T = permute(T, pos);

end