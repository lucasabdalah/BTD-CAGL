function [A, B, X, Ls, outinfo] = aglbtdl(Y, delta, R, L, gamma, tau, opts)
% AGLBTDL computes an approximate third-order block-term tensor 
% decomposition with blocks having Löwner structure. This problem is solved
% via a regularized formulation which is capable of estimating the ranks of
% the blocks (possibly choosing zero, effectively eliminating a block).
%
% Arguments: 
%           -> Y: I x I x K data tensor
%           -> R: maximum number of blocks
%           -> L: maximum rank of each block
%           -> gamma: regularization paramter
%           -> tau: weight of proximal term which guarantees subproblems 
%              have unique solutions
%           -> opts (optional): structure defining parameters
%
% min 0.5*||Y - sum_r (A_r B_r.') \otimes x_r ||_F^2
%    + gamma * (||A||_{2,1} + ||B||_{2,1} + ||X||_{2,1})
% with respect to A, B, X
% where A_r B_r.' is Hankel for every r
%
% Uses SLEP toolbox to solve group lasso subproblems, with implicit 
% matrix-vector products, saving memory.
%
% Performs repeated projection after estimation of A and B in order to
% approximately satisfy the Löwner constraint, while still preserving the 
% estimated rank
%
%   See also AGLBTD.
% 06/05/2019  -- Löwner Projections        Pedro Marinho R. de Oliveira
% 30/07/2018  --  v1.0       J. H. de M. Goulart
%


%%%  Default parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Display options
defopts.verbose = true;      % Verbose mode
defopts.dispfac = 1;         % Displays info only at multiples of this number
defopts.plotblocks = false;  % Plot signals during iterations?

% Stopping criteria
defopts.maxit = 3e3;          % Maximum number of iterations
defopts.tol = 1e-8;           % Tolerance for declaring convergence
defopts.checkconv = true;     % Whether to stop algorithm if conv. is detected

% Normalization options
defopts.normX = false;
                          
% Cadzow algorithm options
defopts.maxitProj = 1e2;
defopts.tolProj = 1e-2;

% Group lasso options
defopts.optsgl.maxIter = inf;
defopts.optsgl.tol = 1e-6;

% Initial solution
defopts.A0 = [];
defopts.B0 = [];
defopts.X0 = [];

% After stopping, reduce blocks according to estimated rank?
defopts.reduce = true;

% Obtaning parameters
if nargin < 6 || isempty(opts)
    opts = defopts;
else                       % copies only undefined params
    opts = completestruct(opts,defopts);
    opts.optsgl = completestruct(opts.optsgl,defopts.optsgl);
    opts.optsgl.verbose = opts.verbose;
end

%%%  Initialization %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Is = size(Y);
I = Is(1);

if ~isempty(opts.A0)
    A = opts.A0;
else
    A = randn(Is(1), R*L);
    A(1:3,1:3);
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

% Initializing auxiliary variables
dims_Wa = [numel(Y)+numel(A) numel(A)];
dims_Wb = [numel(Y)+numel(B) numel(B)];
dims_Wx = [numel(Y)+numel(X) numel(X)];

% Auxiliary indices
iib = cell(1,R);
for r = 1:R
    iib{r} = (r-1)*L+1 : r*L;
end

% Group indices for subproblems in A and B
indsgl_AB = zeros(1, R*L+1);
i = 1;
for r = 1:R
    for l = 1:L
        indsgl_AB(i) = (i-1)*I;
        i = i+1;
    end
end
indsgl_AB(end) = R*L*I;

% Group indices for subproblem in X
indsgl_X = zeros(1, R+1);
i = 1;
for r = 1:R
    indsgl_X(i) = (i-1)*Is(3);
    i = i+1;
end
indsgl_X(end) = R*Is(3);

% Tensor unfoldings
Y1 = munfold(Y,1,[3 2]);
Y2 = munfold(Y,2,[3 1]);
Y3 = munfold(Y,3,[2 1]);

% Proximal parameter
sqt = sqrt(tau);

% Variables containing iteration information
outinfo.fvals = zeros(1,opts.maxit);
outinfo.err = zeros(1,opts.maxit);
outinfo.A0 = A;
outinfo.B0 = B;
outinfo.X0 = X;

%%%  Main loop %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Initializing conditions
it = 1;
conv = false;
if opts.verbose
    plines = 0;
end

while (it <= opts.maxit) && ~conv
    
    % Auxiliary computations -------------------------------------------
    
    % Expanded X matrix (with repeated columns)
    Xb = cell2mat(cellfun(@(x,y) repmat(x,[1 y]), num2cell(X,1), num2cell(L*ones(1,R)), 'UniformOutput', false));
    
    % (i) Solve for A -------------------------------------------
    XB = khatrirao(Xb, B);
    Wcell{1} = @(a) Wa(reshape(a,size(A)), XB, sqt);
    Wcell{2} = @(y) WaT(y, [I R*L], XB, sqt);
    Wcell{3} = dims_Wa;
    
    A = sglasso(Wcell, [Y1(:); sqt*A(:)], A, gamma, indsgl_AB, opts.optsgl);
    
    [~,nA] = normcol(A);
    
%     for r = 1:R
%         
%         La = nnz(nA(iib{r}));
% 
%         if La > 0
% 
%             itA = 1;
%             convA = false;
%             Ar = A(:,iib{r});
%             Br = B(:,iib{r});
%             while (itA <= opts.maxitProj) && ~convA
% 
%                 Lr = Ar * Br.';
%                 Lrp = projlowner(Lr, delta);
%                 try
%                     [Ar, Sr, Br] = svd(Lrp, 'econ');
%                 catch
%                     [Ar, Sr, Br] = svds(Lrp, La);
%                 end
%                 Sr = repmat(sqrt(diag(Sr(1:La,1:La))), [1 I])';
%                 Ar = [Ar(:,1:La) .* Sr zeros(I, L - La)];
%                 Br = [Br(:,1:La) .* Sr zeros(I, L - La)];
% 
%                 convA = norm(Lrp(:) - Lr(:)) / norm(Lr(:)) < opts.tolProj;
% 
%                 itA = itA + 1;
%             end
%             A(:,iib{r}) =  Ar;
%             B(:,iib{r}) =  Br;
%         end
%     end
% 
%     [~,nA] = normcol(A);
    
    % (ii) Solve for B -------------------------------------------
    XA = khatrirao(Xb, A);
    Wcell{1} = @(b) Wb(reshape(b,size(B)), XA, sqt);
    Wcell{2} = @(y) WbT(y, [I R*L], XA, sqt);
    Wcell{3} = dims_Wb;

    B = sglasso(Wcell, [Y2(:); sqt*B(:)], B, gamma, indsgl_AB, opts.optsgl);
    
    [~,nB] = normcol(B);
    
    feas = zeros(1,R);
    for r = 1:R
        
        Lb = nnz(nB(iib{r}));
        
        if Lb > 0
        
            itB = 1;
            convB = false;
            Ar = A(:,iib{r});
            Br = B(:,iib{r});
            while (itB <= opts.maxitProj) && ~convB

                Lr = Ar * Br.';
                Lrp = projlowner(Lr, delta);
                try
                    [Ar, Sr, Br] = svd(Lrp, 'econ');
                catch
                    [Ar, Sr, Br] = svds(Lrp, Lb);
                end
                Sr = repmat(sqrt(diag(Sr(1:Lb,1:Lb))), [1 I])';
                Ar = [Ar(:,1:Lb) .* Sr zeros(I, L - Lb)];
                Br = [Br(:,1:Lb) .* Sr zeros(I, L - Lb)];

                convB = norm(Lrp(:) - Lr(:)) / norm(Lr(:)) < opts.tolProj;

                itB = itB + 1;
            end
            A(:,iib{r}) = Ar;
            B(:,iib{r}) = Br;

            feas(r) = errlowner((Ar * Br.'), delta);            
        end
    end    
        
    [~,nB] = normcol(B);
    
    % (iii) Solve for X -------------------------------------------
    
    BA = khatrirao(B,A);
    BAs = zeros(Is(1)*Is(2), R);
    for r = 1:R
        BAs(:,r) = sum(BA(:,iib{r}),2);
    end
    Wcell{1} = @(x) [vec(reshape(x,[Is(3) R]) * BAs.'); sqt*x];
    Wcell{2} = @(y) vec(reshape(y(1:numel(Y)),[Is(3) size(BAs,1)]) * BAs) ...
        + sqt*y(numel(Y)+1:end);
    Wcell{3} = dims_Wx;
    X = sglasso(Wcell, [Y3(:); sqt*X(:)], X, gamma, indsgl_X, opts.optsgl);
    [~,nX] = normcol(X);
       
    %--- Assess convergence and display progress -------------------
    
    % Estimated ranks
    Ls = zeros(1,R);
    for r = 1:R
        Ls(r) = nnz(nA((r-1)*L+1:r*L) .* nB((r-1)*L+1:r*L));
    end
    Ls = Ls .* sign(nX);
    
    [outinfo.fvals(it), outinfo.err(it)] = objfun(Y, A, B, X, gamma);
   
    if it > 1
        relerr = abs(outinfo.fvals(it) - outinfo.fvals(it-1))/outinfo.fvals(it-1);
        conv = relerr < opts.tol;
    else
        relerr = inf;
    end
    
    % Displaying iteration info

    if mod(it,opts.dispfac)==0 && opts.verbose
        pmsg = sprintf(['   %4d         %8.2e   %8.2e      %8.2e       %8.2e         ' repmat('%2d  ',[1 R])],...
            it, outinfo.err(it), outinfo.fvals(it), relerr , max(feas), Ls);
        if it == opts.dispfac
            disp(repmat('=',[1 length(pmsg)]))
            disp('   It             Error     Fvals         Relerr          Feasib.         Block ranks')            
            disp([sprintf('(max = %4d)',opts.maxit) repmat(' ',[1 25]) sprintf('(tol = %8.2e) ',opts.tol)  ...
                repmat(' ',[1 19]) sprintf(repmat('%2d  ',[1 R]),1:R)])
            disp(repmat('=',[1 length(pmsg)]))
        end        
        disp(pmsg);
        plines = plines + 1;
        if plines == 20
            disp(repmat('-',[1 length(pmsg)]))
            disp('   It             Error     Fvals         Relerr          Feasib.         Block ranks')            
            disp([sprintf('(max = %4d)',opts.maxit) repmat(' ',[1 25]) sprintf('(tol = %8.2e) ',opts.tol)  ...
                repmat(' ',[1 19]) sprintf(repmat('%2d  ',[1 R]),1:R)])
            disp(repmat('-',[1 length(pmsg)]))
            plines = 0;
        end
    end
    
    
    % Incrementing iteration count    
    it = it + 1;
end

% Normalizing X
if opts.normX
    [X, nX] = normcol(X);
    B = B .* repmat(vec(repmat(nX, [L 1]))', [Is(2) 1]);
end

%%%  Preparing outputs %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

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

% Computes the objective function value
function [f,err] = objfun(Y, A, B, X, gamma)

R = size(X,2);
L = size(A,2)/R;

[~,nX] = normcol(X);
X = cell2mat(cellfun(@(x,y) repmat(x,[1 y]), num2cell(X,1), ...
    num2cell(L*ones(1,R)), 'UniformOutput', false));

err = 0.5 * sum((Y(:) - sum(kr(X,B,A),2)).^2);

[~,nA] = normcol(A);
[~,nB] = normcol(B);

g_val = gamma * ( sum(nX) + sum(nA) + sum(nB) );

f = err + g_val;

% Projection onto Hankel subspace ----------------------------------------
function L = projlowner(L, delta)
[~,L] = lslowner(L, delta);

% SLEP --------------------------------------------------------------

function ye = Wa(A, XB, sqt)
ye1 = A * XB.';
ye2 = sqt * A(:);
ye = [ye1(:); ye2];

function ye = WaT(y, dimsb, XB, sqt)
I = dimsb(1);
ye1 = reshape(y(1 : size(XB,1)*I),[I size(XB,1)]) * XB;
ye2 = sqt * y(size(XB,1)*I+1 : size(XB,1)*I+prod(dimsb));
ye = ye1(:) + ye2;


function ye = Wb(B, XA, sqt)
ye1 = B * XA.';
ye2 = sqt * B(:);
ye = [ye1(:); ye2];

function ye = WbT(y, dimsb, XA, sqt)
I = dimsb(1);
ye1 = reshape(y(1 : size(XA,1)*I),[I size(XA,1)]) * XA;
ye2 = sqt * y(size(XA,1)*I+1 : size(XA,1)*I+prod(dimsb));
ye = ye1(:) + ye2;


function [M, sgfvals] = sglasso(Wcell, y, M, gamma, indsgl, opts)

dims = size(M);

opts.ind = indsgl;
opts.init = 1;
opts.rFlag = 0;
opts.x0 = M(:);
opts.q = 2;

[M, sgfvals] = glLeastR_impl(Wcell, y(:), gamma, opts);

if length(sgfvals) == opts.maxIter
    warning('sgLeastR did not converge');
end

M = reshape(M, dims);
