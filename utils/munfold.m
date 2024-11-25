function T = munfold(T, irow, icol, dims)
% MUNFOLD - Matrix unfolding (reshaping) based on specified row and column dimensions.
%
% This function takes a multi-dimensional array `T` and reshapes (unfolds)
% it into a matrix based on the row and column dimensions specified by 
% `irow` and `icol`. The final matrix will have dimensions corresponding to 
% the product of the sizes of the dimensions specified by `irow` (for rows) 
% and `icol` (for columns).
%
% Inputs:
%   T     - Input multi-dimensional array to be unfolded.
%   irow  - Indices specifying which dimensions of `T` should be treated as rows.
%   icol  - Indices specifying which dimensions of `T` should be treated as columns.
%   dims  - (Optional) The size of the input array `T`. If not provided, it defaults to size(T).
%
% Output:
%   T     - The reshaped (unfolded) matrix.

% Check if the 'dims' argument is provided, if not, use the size of T
if nargin < 4
    dims = size(T); % Default dimensions are the size of T if dims not provided
end

% Ensure irow and icol are row vectors, flipping their order
irow = fliplr(irow(:)'); % Convert irow to a row vector and reverse the order
icol = fliplr(icol(:)'); % Convert icol to a row vector and reverse the order

% P is the total number of dimensions in T
P = length(dims); 

% Check if the total number of row and column dimensions equals the number of dimensions in T
if length(irow) + length(icol) ~= P
    error('[mfold] Incorrect specification of matrix dimensions!'); 
    % Throw an error if the total dimensions do not match the number of dimensions in T
end

% Verify that irow and icol specify all the dimensions of T correctly
if any((sort([irow icol])) - (1:P) ~= 0)
    error('[mfold] Incorrect specification of matrix dimensions!'); 
    % Throw an error if irow and icol don't contain all the dimensions from 1 to P
end    

% Permute (rearrange) the dimensions of T so that the row dimensions come first
T = permute(T, [irow icol]); 

% Reshape the permuted array into a 2D matrix where the number of rows is the product of
% the dimensions specified by irow, and the number of columns is the product of the dimensions specified by icol
T = reshape(T, [prod(dims(irow)) prod(dims(icol))]);

end