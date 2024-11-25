function Hx = Hankelize(x)
% HANKELIZE - Transforms a vector signal into a Hankel matrix.
%
% This function takes a vector `x` and creates a Hankel matrix `Hx`.
% A Hankel matrix is a square matrix in which each ascending skew diagonal
% from left to right is constant. The size of the Hankel matrix is determined
% by the length of the input vector.
%
% Input:
%   x - Input vector signal to be transformed.
%
% Output:
%   Hx - The resulting Hankel matrix created from the vector `x`.

    % Create a Hankel matrix from the input vector x using MATLAB's hankel function
    H = hankel(x);
    
    % Get the number of columns in the Hankel matrix
    N = size(H, 2);
    
    % Determine the dimensions for the output Hankel matrix based on N
    if mod(N, 2) == 0
        % If N is even, set the dimensions I and J accordingly
        I = N / 2;         % Number of rows for the Hankel matrix
        J = N / 2 + 1;     % Number of columns for the Hankel matrix
    else
        % If N is odd, set both dimensions to be the same
        I = (N + 1) / 2;   % Number of rows for the Hankel matrix
        J = I;             % Number of columns for the Hankel matrix
    end

    % Extract the relevant portion of the Hankel matrix to form Hx
    Hx = H(1:I, 1:J);
end