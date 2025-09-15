function [Y, Yb, A, B, C, M, lambdas] = ll1btd(A, B, C, Ls, lambdas)

% If a single cell is passed, convert to multiple cell format
if nargin == 1
    Blocks = A;
    A = cell(1, length(A));
    B = cell(1, length(A));
    C = zeros(size(Blocks{1}{3},1), length(A));
    for s = 1:length(A)
        A{s} = Blocks{s}{1};
        B{s} = Blocks{s}{2};
        C(:,s) = Blocks{s}{3};
    end
end

% Converts from cell
if nargin < 4 && iscell(A) && iscell(B)
    Ls = cellfun(@(x) size(x,2), A, 'UniformOutput', true);
    A = cell2mat(A);
    B = cell2mat(B);
    if iscell(C)
        C = cell2mat(C);
    end
end

S = length(Ls);

% Standard weights
if nargin < 5
    lambdas = ones(1, S);
end

% Extracts dimensions of Y
dims = [size(A,1) size(B,1) size(C,1)];

C = C * diag(lambdas);
    
% If a single output is requested, we don't have to compute partial results
if nargout == 1

    Y = A * bkron(C, B, Ls).';
    Y = mfold(Y,dims,1,[3 2]);

% If Yb is needed, computes each blocks separately and then sums them up    
else

    Yb = cell(1,S);
    M = cell(1,S);
    Y = zeros(dims);

    for s = 1:S
        inds = sum(Ls(1:s-1))+1:sum(Ls(1:s));
        M{s} = A(:,inds)*B(:,inds).';
        Yb{s} = kron(C(:,s).', M{s});
        Yb{s} = mfold(Yb{s}, dims, 1, [3 2]);
        Y = Y + Yb{s};
    end

    if nargout == 7
        for s = 1:S
            lambdas(s) = norm(M{s}(:)) * norm(C(:,s));
            M{s} = M{s} / norm(M{s}(:));
            C(:,s) = C(:,s) / norm(C(:,s));
        end
    end
end
    

function Z = bkron(X, B, Ls)
Z = zeros(size(X,1) * size(B,1), size(B,2));
c = 0;
for s = 1:length(Ls)
    Z(:, c+1 : c+Ls(s)) = kron( X(:, s), B(:, c+1 : c+Ls(s)) );
    c = c + Ls(s);
end

% normAB = zeros(1,Numb);
% normC = zeros(1,Numb);
% for s = 1:length(Ls)
%     inds = sum(Ls(1:s-1))+1:sum(Ls(1:s));
%     normAB(s) = norm(vec(A(:,inds)*B(:,inds).'));
%     normC(s) = norm(C(:,s)); 
% end