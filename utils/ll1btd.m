function [Y, Yb, A, B, C, M, lambdas] = ll1btd(A, B, C, Ls, lambdas)
%LL1BTD Construct a tensor from its Block Term Decomposition (LL1 structure)
%
%   This function builds a 3-way tensor using a Block Term Decomposition (BTD)
%   with LL1 blocks. Each block is modeled as:
%
%       Y_r = sum_{r=1}^R  ( A_r * B_r^T ) ⊗ C_r
%
%   where:
%       - A_r ∈ R^{I1 × Ls(r)} is the mode-1 factor matrix of block r
%       - B_r ∈ R^{I2 × Ls(r)} ir the mode-2 factor matrix of block r
%       - C_r ∈ R^{I3 × 1} is the mode-3 factor vector of block r
%       - Ls(r) is the block rank of block r
%       - ⊗ denotes the tensor (outer) product
%
%   The total tensor is:
%
%       Y = sum_{r=1}^R Y_r
%
%   Usage:
%     % Standard usage with factors
%     [Y, Yb, A, B, C, M, lambdas] = ll1btd(A, B, C, Ls);
%
%     % Alternative: single-cell input with blocks
%     Blocks = { {A1, B1, C1}, {A2, B2, C2}, ... };
%     Y = ll1btd(Blocks);
%
%   INPUTS:
%     A        - Factor matrix A (I1 × totalRank) or cell array of blocks
%     B        - Factor matrix B (I2 × totalRank) or cell array of blocks
%     C        - Factor matrix C (I3 × R) or cell array of vectors
%     Ls       - Block rank sizes [L1, L2, ..., LS] (1 × R vector)
%     lambdas  - Optional weights for each block (1 × R vector, default = ones)
%
%   OUTPUTS:
%     Y        - Reconstructed tensor (I1 × I2 × I3)
%     Yb       - Cell array with contribution of each block (I1 × I2 × I3 per block)
%     A, B, C  - Factor matrices after concatenation/normalization
%     M        - Cell array with rank-(L,L) matrices A_r*B_r^T
%     lambdas  - Updated block weights (after normalization, if requested)
%
%   INTERNAL:
%     bkron    - Helper function for blockwise Kronecker products
%
%   See also: mfold, kron

%% ------------------------------------------------------------------------
% 1) Parse input format
% -------------------------------------------------------------------------

% Case: input is a single cell with {A,B,C} blocks
if nargin == 1
    Blocks = A;
    A = cell(1, length(Blocks));
    B = cell(1, length(Blocks));
    C = zeros(size(Blocks{1}{3},1), length(Blocks));
    for r = 1:length(Blocks)
        A{r} = Blocks{r}{1};
        B{r} = Blocks{r}{2};
        C(:,r) = Blocks{r}{3};
    end
end

% Case: input is cell arrays of A and B (convert to matrix form)
if nargin < 4 && iscell(A) && iscell(B)
    % Block ranks = number of columns in each A_s
    Ls = cellfun(@(x) size(x,2), A, 'UniformOutput', true);
    % Concatenate all A_s and B_s horizontally
    A = cell2mat(A);
    B = cell2mat(B);
    % Concatenate C if provided as cell
    if iscell(C)
        C = cell2mat(C);
    end
end

R = length(Ls); % number of blocks

%% ------------------------------------------------------------------------
% 2) Handle optional weights
% -------------------------------------------------------------------------
if nargin < 5
    lambdas = ones(1, R); % default = uniform weights
end

% Dimensions of target tensor
dims = [size(A,1), size(B,1), size(C,1)];

% Apply block weights on C
C = C * diag(lambdas);

%% ------------------------------------------------------------------------
% 3) Fast reconstruction if only Y is needed
% -------------------------------------------------------------------------
if nargout == 1
    % Efficient blockwise contraction using Kronecker
    Y = A * bkron(C, B, Ls).';
    % Reshape vectorized representation back to tensor
    Y = mfold(Y, dims, 1, [3 2]);

%% ------------------------------------------------------------------------
% 4) Full blockwise reconstruction (if multiple outputs requested)
% -------------------------------------------------------------------------
else
    Yb = cell(1, R);  % each block contribution
    M = cell(1, R);   % each A_s * B_s^T
    Y = zeros(dims);  % total tensor

    for r = 1:R
        % Column indices of block r
        inds = sum(Ls(1:r-1))+1 : sum(Ls(1:r));

        % Block bilinear component
        M{r} = A(:,inds) * B(:,inds).';  

        % Contribution of block r
        Yb{r} = kron(C(:,r).', M{r});
        Yb{r} = mfold(Yb{r}, dims, 1, [3 2]);

        % Accumulate into global tensor
        Y = Y + Yb{r};
    end

    % Optional: normalize blocks and update lambdas
    if nargout == 7
        for r = 1:R
            lambdas(r) = norm(M{r}(:)) * norm(C(:,r));
            M{r} = M{r} / norm(M{r}(:));
            C(:,r) = C(:,r) / norm(C(:,r));
        end
    end
end

end % end main function

%% ------------------------------------------------------------------------
% Helper: blockwise Kronecker product
% -------------------------------------------------------------------------
function Z = bkron(X, B, Ls)
    % Constructs blockwise Kronecker products between columns of X and blocks of B
    Z = zeros(size(X,1) * size(B,1), size(B,2));
    c = 0;
    for r = 1:length(Ls)
        % For each block, expand X(:,r) with B(:, block range)
        Z(:, c+1 : c+Ls(r)) = kron(X(:, r), B(:, c+1 : c+Ls(r)));
        c = c + Ls(r);
    end
end
