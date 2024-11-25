function [H, A, B] = cadzowh(H, r, tol, maxit)
% CADZOWH Perform Cadzow's algorithm for Hankel matrix rank reduction.
% The function aims to approximate a given Hankel matrix H with a
% low-rank matrix of rank r, using iterative projections between low-rank
% matrices and Hankel matrices.
%
% INPUTS:
% - H: Input matrix (Hankel matrix).
% - r: Desired rank of the approximation.
% - tol: Tolerance for convergence (optional, default is 1e-8).
% - maxit: Maximum number of iterations (optional, default is 1000).
%
% OUTPUTS:
% - H: The approximated Hankel matrix with rank r.
% - A: The left singular vectors (low-rank factor).
% - B: The right singular vectors (low-rank factor).
%
% Please, report any bugs, comments or suggestions to: lucas.abdalah@gtel.ufc.br, zarzoso@i3s.univ-cotedazur.fr
%
% HISTORY:
%
%    <Please add modification date here>: - <please add modification details here>
%               
% -- YYYY/MM/DD: Version 1 release ----------------------------------------------------------------
%
%    2024/09/19: - adapted by Lucas Abdalah (I3S, University Cote d'Azur - Sophia Antipolis, France).

% If rank r is zero, return zero matrices A and B with appropriate dimensions
if r == 0
    A = zeros(size(H,1), r);
    B = A;
    return
end

% Set default value for maxit if not provided
if nargin < 4
    maxit = 1e3;
end

% Set default value for tol if not provided
if nargin < 3
    tol = 1e-8;
end

% Main iterative loop, up to a maximum of maxit iterations
for it = 1:maxit
    % Save the current state of H for convergence check
    Hp = H;
    
    % Low-rank projection: Perform SVD (Singular Value Decomposition)
    try
        [U, S, V] = svd(H, 'econ');  % Full SVD, economical version
    catch e
        try
            [U, S, V] = svds(H, r);  % Fallback to sparse SVD if needed
        catch
            break  % Exit if SVD fails
        end
    end
    
    % Keep only the first r singular values and vectors
    S = repmat(diag(S(1:r,1:r)), [1 size(H,1)])';
    A = (U(:,1:r) .* S);  % Form the low-rank factor A
    B = V(:,1:r);  % Form the low-rank factor B
    H = A * B';  % Reconstruct the low-rank approximation
    
    % Project onto the Hankel matrix subspace
    H = projhankel(H);
    
    % Check for convergence: relative change in the matrix
    if norm(Hp(:) - H(:)) / norm(Hp(:)) < tol
        break;
    end
end

end