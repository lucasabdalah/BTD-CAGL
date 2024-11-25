function [A, B, X, Ls, outinfo] = caglbtd(Y, R, L, Pu, gamma, tau, opts)
% CAGLBTD(Y, R, L, Pu, gamma, tau, opts) computes an approximate third-order 
% block-term tensor decomposition. This problem is solved via a regularized
% formulation which is capable of estimating the ranks of the blocks 
% (possibly choosing zero, effectively eliminating a block).
% Furthermore, the blocks are constrained to lie in a matrix subspace 
% specified by the user (via an orthogonal projection function). 
%
% Solved problem:
% min 0.5*||Y - \sum_r (A_r B_r.') \otimes X(:,r) ||_F^2
%    + gamma * (||A||_{2,1} + ||B||_{2,1} + ||X||_{2,1})
% with respect to A (Is(1) by R L), B (Is(2) by R L), X (Is(3) by R)
% subject to A_r B_r.' \in U (a chosen matrix subspace) for all r
% where A_r = A(:,(r-1)*L+1:r*L), B_r = B(:,(r-1)*L+1:r*L)
% and ||A||_{2,1} = sum(sqrt(abs(A).^2))
%
% Alternatively, one may regularize each of A, B and X with the l1-norm
% instead of the mixed (2,1)-norm. To do so, simply set opts.lassoA,
% opts.lassoB and/or opts.lassoX to true (by default, they are all false).
%
% Performs repeated projection after estimation of A and B in order to
% approximately satisfy the subspace constraint, while still preserving the 
% estimated rank (uses Cadzow's algorithm). A function for the orthogonal
% projection onto U must be specified by the user
%
% INPUTS: 
%   - Y: Is(1) by Is(2) by Is(3) data tensor
%   - R: maximum number of blocks
%   - L: maximum rank of each block
%   - Pu: function that takes a Is(1) by Is(2) matrix as argument and
%          returns its orthogonal projection onto subspace U
%   - gamma: positive regularization constant
%   - tau: positive weight of proximal term which guarantees that 
%           subproblems have unique solutions
%   - opts (optional): struct defining options, with the following fields:
%       opts.verbose : whether to display progress info (default = true)
%       opts.dispfac : how many iterations to skip when displaying progress
%                      (default = 1)    
%       opts.maxit : maximum number of iterations (default = 5e2)
%       opts.tol : tolerance with respect to relative change in objective
%                  function value (stopping criterion) (default = 1e-6)
%       opts.checkconv : whether to stop algorithm if tolerance criterion
%                        is met (default : true)
%       opts.nonnegative : vector with 3 logical componets, indicating 
%                          whether A, B and X, resp., should be negative
%                          (default = [0 0 0])
%       opts.lassoA : whether to use lasso regularization for A, instead of
%                     group lasso (default = false)
%       opts.lassoB and opts.lassoX (same as opts.lassoA)
%       opts.optsgl.maxit : maximum number of interations for FISTA
%                           algorithm used to solve subproblems
%                           (default = 5e3)
%       opts.optsgl.tol : tolerance used for FISTA algorithm 
%                        (default = 1e-5)
%       opts.maxitProj : maximum number of iterations used in Cadzow's
%                        scheme to enforce subspace constraint (default=20)
%       opts.tolProj : tolerance used to stop Cadzow's algorithm 
%                      (default=1e-3)
%       opts.reduce : whether to reduce blocks at convergence, according to
%                     the final numbers of nonzero columns (default = true)
%       opts.A0 : initial estimate of A (default = [], randomly generated)
%       opts.B0 : initial estimate of B (default = [], randomly generated)
%       opts.X0 : initial estimate of X (default = [], randomly generated)
%
% OUTPUT:
%   - A, B and X : estimated model components
%   - Ls : vector containing the R estimated block ranks
%   - outinfo : structure containing iteration information:
%       outinfo.fvals : objective function value at each iteration
%       outinfo.err : least-squares error at each iteration
%       outinfo.A0 : initial estimate of A, returned when opts.A0 == []
%       outinfo.B0 : initial estimate of B, returned when opts.B0 == []
%       outinfo.X0 : initial estimate of X, returned when opts.X0 == []
%
%   See also AGLBTD.
%
% REFERENCES:
% [1] J. H. de M. Goulart, P. M. R. de Oliveira, R. C. Farias, V. Zarzoso, 
%   and P. Comon, “Alternating Group Lasso for Block-Term Tensor Decomposition 
%   and Application to ECG Source Separation,” IEEE Transactions on Signal 
%   Processing, vol. 68, pp. 2682–2696, 2020, doi: 10.1109/TSP.2020.2985591.
% 
% Please, report any bugs, comments or suggestions to: lucas.abdalah@gtel.ufc.br,
% zarzoso@i3s.univ-cotedazur.fr
% 
% HISTORY: 
%
%    <Please add modification date here>: - <please add modification details here>
%               
% -- 2024/09/DD: Version 1 release: CAPES-COFECUB Project ---------------------
% 
% 2024/09/19: adapted by Lucas Abdalah (I3S lab, UCA, Sophia Antipolis, France)
% - Format the description; 
% - Add References, Email and History to the description.
% 
% -- 2019/08/23: No release: BISET project - I3S lab -------------------
% 
% 2019/08/23 - created by J. H. de M. Goulartt
% 
% -- 2018/07/30: No release: DeCoDa project - Gipsa-Lab ----------------
% 
% 2018/07/30 - created by J. H. de M. Goulartt
%

%%%  Default parameters ===================================================

% Display options
defopts.verbose = true;     % Verbose mode
defopts.dispfac = 1;        % Displays info only at multiples of this number

% Stopping criteria
defopts.maxit = 5e2;           % Maximum number of iterations
defopts.tol = 1e-6;            % Tolerance for declaring convergence
defopts.checkconv = true;      % Whether to stop algorithm if tolerance 
                               % criterion is met

% Nonnegativity of A, B and X
defopts.nonnegative = [0 0 0];

% These options allow switching to lasso subproblems instead of group lasso
% ones
defopts.lassoA = false;
defopts.lassoB = false;
defopts.lassoX = false;

% Group lasso options
defopts.optsgl.maxit = 5e3;
defopts.optsgl.tol = 1e-5;
  
% Cadzow algorithm options
defopts.maxitProj = 20;
defopts.tolProj = 1e-3;

% Reduce blocks according to estimated rank?
defopts.reduce = true;

% Initial solution (default: random initialization)
defopts.A0 = [];
defopts.B0 = [];
defopts.X0 = [];

% Obtaning parameters
if nargin < 7 || isempty(opts)
    opts = defopts;
else                       
    % Copies default parameters
    fields = fieldnames(defopts);
    for f=1:length(fields)
        name = fields{f};
        if ~isfield(opts,name)
            opts.(name) = defopts.(name);
        end
    end    
end

%%%  Initialization =======================================================

Is = size(Y);

if ~isempty(opts.A0)
    A = opts.A0;
else
    A = randn(Is(1), R*L);
end

if ~isempty(opts.B0)
    B = opts.B0;
else
    B = randn(Is(2), R*L);
end

if ~isempty(opts.X0)
    X = opts.X0;
else
    X = randn(Is(3), R);
end

% Variables containing iteration information
outinfo.fvals = zeros(1,opts.maxit);
outinfo.err = zeros(1,opts.maxit);

% Output structure contains used initial estimates that were randomly
% generated
if isempty(opts.A0)
    outinfo.A0 = A;
end
if isempty(opts.B0)
    outinfo.B0 = B;
end
if isempty(opts.X0)
    outinfo.X0 = X;
end

if opts.lassoA
    typeA = 'lasso';
    stra = '  ||A||_1  ';
else
    typeA = 'group-lasso';
    stra = '||A||_{2,1}';
end
if opts.lassoB
    typeB = 'lasso';
    strb = '  ||B||_1  ';
else
    typeB = 'group-lasso';
    strb = '||B||_{2,1}';
end
if opts.lassoX
    typeX = 'lasso';
    strx = '  ||X||_1  ';
else
    typeX = 'group-lasso';
    strx = '||X||_{2,1}';
end

%%%  Main loop ============================================================

% Information display preparation
if opts.verbose
    plines = 0;
    str_header = ['   It       LS Error   ' stra '  ' strb '  ' strx '  Fvals         Relerr          Inner it.'];
    pstr = ['   %4d     %8.2e    %8.2e     %8.2e     %8.2e   %8.2e      %8.2e    %5d %5d %5d   | ' repmat('%3d ',[1 R]) ' | Feasibility: ' repmat('%4.2e ',[1 R])];
    str_subheader = [sprintf('(max=%4d)',opts.maxit) repmat(' ',[1 2])  ...
                repmat(' ',[1 60]) sprintf('(tol=%8.2e) ',opts.tol) '   A     B     X' repmat(' ',[1 8]) 'Ranks'];    
    disp(repmat('-',[1 length(str_subheader)+4*R]))
    disp(str_header);
    disp(str_subheader);
    disp(repmat('-',[1 length(str_subheader)+4*R]))
end

% Initializing conditions
it = 1;
conv = false;
Xb = cell2mat(cellfun(@(x,y) repmat(x,[1 y]), num2cell(X,1), num2cell(L*ones(1,R)), 'UniformOutput', false));
while (it <= opts.maxit) && ~conv
    
    % Auxiliary computations -------------------------------------------
    
    % Expanded X matrix (with repeated columns)
    XbXb = cell2mat(arrayfun(@(x) repmat(x,[L L]), X'*X, 'UniformOutput', false));
    
    % (i) Solve for A -------------------------------------------
    
    % Lipschitz constant of the gradient
    XB = (XbXb) .* (B'*B);
    Lip = max(eig(XB)) + tau;    
    
    % Setting type of regularization (lasso or group lasso)
    opts.optsgl.type = typeA;
    
    [A, it_a] = glfista(munfold(Y, 1, [3 2]) * kr(Xb, B), XB, Lip, A, ...
        gamma, tau, opts.nonnegative(1), opts.optsgl);
    
    if opts.lassoA
        [~,nA] = sum(abs(A));
    else
        [~,nA] = normcol(A);
    end

    % (ii) Solve for B -------------------------------------------
    
    % Lipschitz constant of the gradient
    XA = (XbXb) .* (A'*A);
    Lip = max(eig(XA)) + tau;
    
    % Setting type of regularization (lasso or group lasso)
    opts.optsgl.type = typeB;
    
    [B, it_b] = glfista(munfold(Y, 2, [3 1]) * kr(Xb, A), XA, Lip, B, ...
        gamma, tau, opts.nonnegative(2), opts.optsgl);
    
    if opts.lassoB
        [~,nB] = sum(abs(B));
    else
        [~,nB] = normcol(B);
    end
    
    % (iii) Enforce subspace constraint using Cadzow's algorithm ----------
    
    if opts.verbose
        feas = zeros(1,R);  % feasibility vector
    end
    for r = 1:R
        
        ii = (r-1)*L+1:r*L;
        Lr = nnz(nA(ii) .* nB(ii));
        
        if Lr > 0
        
            it_cadzow = 1;
            conv_cadzow = false;
            
            Hr = A(:,ii) * B(:,ii).';
            while (it_cadzow <= opts.maxitProj) && ~conv_cadzow

                % Projects current block onto subspace U
                Hrp = Pu( Hr );
                % And then projects Hrp onto set of matrices with rank <= Lr
                try
                    [Ar, Sr, Br] = svd(Hrp, 'econ');
                catch 
                    % To be used as an alternative when svd does not converge
                    [Ar, Sr, Br] = svds(Hrp, Lr);
                end
                % Stores result into corresponding columns of A and B
                Sr = sqrt(diag(Sr(1:Lr,1:Lr)));
                Ar = [Ar(:,1:Lr) .* repmat(Sr(:).',[Is(1) 1]) zeros(Is(1), L - Lr)];
                Br = [Br(:,1:Lr) .* repmat(Sr(:).',[Is(2) 1]) zeros(Is(2), L - Lr)];
                
                % Constructing new block
                Hr = Ar * Br.';
                
                % Checks for convergence of block Hr
                conv_cadzow = norm(Hrp(:) - Hr(:)) / norm(Hrp(:)) < opts.tolProj;
                
                it_cadzow = it_cadzow + 1;
            end
            A(:,ii) = Ar;
            B(:,ii) = Br;

            if opts.verbose
                feas(r) = norm(Hr - Pu(Hr), 'fro');
            end
        end
    end        
    
    % (iv) Solve for X -------------------------------------------
    
    % Lipschitz constant of the gradient
    BA = squeeze(sum(reshape(squeeze(sum(reshape((B'*B) .* (A'*A), [L*R L R]), 2))', [R L R]), 2))';
    Lip = max(eig(BA)) + tau;
    
    % Setting type of regularization (lasso or group lasso)
    opts.optsgl.type = typeX;
    
    [X, it_x] = glfista(munfold(Y, 3, [2 1]) * squeeze(sum(reshape(kr(B, A), [Is(1)*Is(2) L R]), 2)), ...
        BA, Lip, X, gamma, tau, opts.nonnegative(3), opts.optsgl);
    
    if opts.lassoX
        [~,nX] = sum(abs(X));
    else
        [~,nX] = normcol(X);
    end
    
    Xb = cell2mat(cellfun(@(x,y) repmat(x,[1 y]), num2cell(X,1), num2cell(L*ones(1,R)), 'UniformOutput', false));    

    %--- Assess convergence and display progress -------------------
    
    % Estimated ranks
    Ls = zeros(1,R);
    for r = 1:R
        Ls(r) = nnz(nA((r-1)*L+1:r*L) .* nB((r-1)*L+1:r*L));
    end
    Ls = Ls .* sign(nX);

    % Compute objective fn value
    outinfo.err(it) = sum((Y(:) - sum(kr(Xb,B,A),2)).^2);
    outinfo.fvals(it) = 0.5*outinfo.err(it) + gamma*(sum(nX) + sum(nA) + sum(nB));
   
    if it > 1
        relerr = abs(outinfo.fvals(it) - outinfo.fvals(it-1))/outinfo.fvals(it-1);
        conv = relerr < opts.tol;
    else
        relerr = inf;
    end
    
    % Displaying iteration info

    if mod(it,opts.dispfac)==0 && opts.verbose
        pmsg = sprintf(pstr, it, outinfo.err(it),  sum(nA), sum(nB), sum(nX), outinfo.fvals(it), relerr, ...
            it_a, it_b, it_x, Ls, feas);
        disp(pmsg);
        plines = plines + 1;
        if plines == 20
            disp(repmat('-',[1 max([length(str_header) length(pmsg)])]))
            disp(str_header)            
            disp(str_subheader)
            disp(repmat('-',[1 max([length(str_header) length(pmsg)])]))
            plines = 0;
        end
    end
    
    % Incrementing iteration count    
    it = it + 1;
end

%%%  Preparing outputs ====================================================

outinfo.fvals = outinfo.fvals(1:it-1);
outinfo.err = outinfo.err(1:it-1);

% Keeping only noonzero blocks
if opts.reduce
    nzblocks = find((Ls .* nX) > 0);
    colinds = cell(1,length(nzblocks));
    X = X(:,nzblocks);
    Ls = Ls(nzblocks);

    % Keeping only nonzero rank-one terms of each block
    for s = 1:length(colinds)
        i0 = (nzblocks(s)-1)*L;
        icols = i0+1:i0+L;
        colinds{s} = icols(nA(icols) .* nB(icols) > 0);
    end
    A = A(:,cell2mat(colinds));
    B = B(:,cell2mat(colinds));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Auxiliary functions %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Normalizes matrix columns
function [Xn, ns] = normcol(Xn)
ns = sqrt(sum(abs(Xn).^2));
i0 = (ns == 0);
ns(i0) = 1;
Xn = Xn ./ repmat( ns, [size(Xn,1) 1] );
ns(i0) = 0;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% FISTA solver
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [X, it] = glfista(Y, BA, Lip, X, gamma, tau, isnn, opts)

%  Initialization 
X0 = X;
Xp = X;

% Step size and proximal operator threshold
step = 1/Lip;
gammaL = gamma/Lip;

switch opts.type
    case 'group-lasso'
        proxfn = @(x) proxglnnb(x, gammaL, isnn);
    case 'lasso'
        proxfn = @(x) proxlnnb(x, gammaL, isnn);
end 

%  Main loop ------------------------------------------------------

% Initializing conditions
t = 1;
conv = false;
it = 1;
while (it <= opts.maxit) && ~conv
    
    % Acceleration scheme
    tp = t;
    t = 0.5 * (1 + sqrt(1 + 4*tp^2));
    a = (tp - 1)/t;
    XX = X + a*(X - Xp);
    
    % Computing gradient
    grad = XX*BA - Y + tau * (XX - X0);
    
    % Performing update
    Xp = X;
    X = proxfn(XX - step * grad);
    
    % Checking for convergence
    relerr = norm(X(:) - Xp(:)) / norm(Xp(:));
    conv = relerr < opts.tol;    
    
    % Determining whether to restart acceleration scheme
    if (XX(:) - X(:))'*(X(:) - Xp(:)) > 0
        t = 1;
        Xp = X;
    end
    
    it = it + 1;
end
it = it - 1;

% Auxiliary functions for FISTA solver %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Proximal operator for group lasso
function X = proxglnnb(X, gamma, isnn)
if isnn
    X(X(:) < 0) = 0;
end
[X, nX] = normcol(X);
nX = nX - gamma;
nX(nX < 0) = 0;
X = repmat(nX, [size(X,1) 1]) .* X;

% Proximal operator for lasso
function X = proxlnnb(X, gamma, isnn)
X(abs(X) < gamma) = 0;
if isnn
    X(X < 0) = 0;
end
X = sign(X) .* (abs(X) - gamma);
