%------------------------------------------------------------------------------
% TEST_CAGL_BTD builds a Block Term Decomposition (BTD) model and estimates 
% its factors using the Constrained Alternating Group Lasso (CAGL) algorithm.
% 
% Parameters used in the optimization process:
%  - tau: Regularization parameter.
%  - gamma: Step size for the optimization.
%
% Please, report any bugs, comments or suggestions to: lucas.abdalah@gtel.ufc.br,
% zarzoso@i3s.univ-cotedazur.fr
% 
% HISTORY: 
%               
% 2025/07/25: adapted by Lucas Abdalah (I3S lab, UCA, Sophia Antipolis, France)
% 

clear
clc

% Model structure
Ls = [8 6 4];
L = sum(Ls);
R = length(Ls);
Is = [20 20 10];

% Model components
A = randn(Is(1), L);
B = randn(Is(2), L);
X = randn(Is(3), R);

for r = 1 :R
    ii = sum(Ls(1:r-1))+1:sum(Ls(1:r));
    [~,A(:,ii),B(:,ii)] = cadzowh(A(:,ii) * B(:,ii).', Ls(r));
end

% X with repeated colums
Xb = cell2mat(cellfun(@(x,y) repmat(x,[1 y]), num2cell(X,1), num2cell(Ls), 'UniformOutput', false));

% BTD model
Y = A * kr(Xb, B).';
Y = reshape(Y, Is);
nY = norm(Y(:));

% Testing function
tau = 1e-6;
gamma = 2e-4;
opts.maxit = 1e3;
opts.tol = 1e-5;
opts.dispfac = 20;
[Ae, Be, Xe, Lse, outinfo] = caglbtd(Y/nY, R, max(Ls), @(x) projhankel(x), gamma, tau, opts);