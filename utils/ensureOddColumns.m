function Gu = ensureOddColumns(X)
% ENSUREODDCOLUMNS - Ensures that the matrix `X` has an odd number of columns.
%
% This function checks if the input matrix `X` has an even number of columns.
% If it does, the function removes the last column to make the number of 
% columns odd.
%
% Input:
%   X - Input matrix whose number of columns is to be adjusted.
%
% Output:
%   Gu - The adjusted matrix, guaranteed to have an odd number of columns.

    % Check if the number of columns in X is even using the mod function
    if mod(size(X, 2), 2) == 0
        % If the number of columns is even, remove the last column
        Gu = X(:, 1:end-1); 
    else
        Gu = X;
    end
end