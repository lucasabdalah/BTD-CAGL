% function C = kr_prod(A, B)    
%     N = size(A,2);
%     if N == size(B,2)
%         P = reshape(A,1,[],N);
%         Q = reshape(B,[],1,N);
%         C = P.*Q;
%         C = reshape(C,[],N);
%     else
%         error('number of columns should be equal')
%     end
% end

function C = kr_prod(varargin)
% EXAMPLE
%   A = rand(3, 2); % 3x2 matrix
%   B = rand(4, 2); % 4x2 matrix
%   C = rand(5, 2); % 5x2 matrix
%   result = kr_prod(A, B, C); % Computes the Kronecker product of A, B, and C

% Check if there are at least two inputs
if length(varargin) < 2
    error('kr_prod requires at least two input matrices.');
end

% Ensure all input matrices have the same number of columns
[J, K] = size(varargin{1});
for n = 2:length(varargin)
    [~, k] = size(varargin{n});
    if k ~= K
        error('All input matrices should have the same number of columns.');
    end
end

% Initialize the result with the last matrix
C = reshape(varargin{end}, [size(varargin{end}, 1) 1 K]);

% Iteratively compute the Kronecker product
for n = length(varargin)-1:-1:1
    I = size(varargin{n}, 1);
    A = reshape(varargin{n}, [1 I K]);
    C = reshape(bsxfun(@times, A, C), [I * size(C, 1), 1, K]);
end

% Final reshape to obtain the desired output shape
C = reshape(C, [size(C, 1), K]);
end