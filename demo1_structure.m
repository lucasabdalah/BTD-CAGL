%------------------------------------------------------------------------------
% DEMO1_STRUCTURE builds a Block Term Decomposition (BTD) model and estimates 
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
%    <Please add modification date here>: - <please add modification details here>
%               
% -- 2024/09/20: Version 1 release: CAPES-COFECUB Project ---------------------
% 
% 2024/09/19: adapted by Lucas Abdalah (I3S lab, UCA, Sophia Antipolis, France)
% 

clearvars; close all; clc;   % Prepare ambient
addpath("utils");            % Add function's path 

%% Define model structure
Ls = [8 6 4];                % Block sizes
L = sum(Ls);                 % Total size
R = length(Ls);              % Number of blocks (rank)
Is = [20 20 10];             % Dimensions of the input tensor

%% Initialize model components
A = randn(Is(1), L);         % Random matrix A
B = randn(Is(2), L);         % Random matrix B
X = randn(Is(3), R);         % Random core tensor X

% Apply Cadzow denoising for each block
for r = 1:R
    ii = sum(Ls(1:r-1)) + 1 : sum(Ls(1:r));
    [~, A(:,ii), B(:,ii)] = cadzowh(A(:,ii) * B(:,ii).', Ls(r));
end

% Construct tensor Xb by repeating columns of X based on Ls
Xb = cell2mat(cellfun(@(x,y) repmat(x, [1 y]), num2cell(X, 1), num2cell(Ls), 'UniformOutput', false));

%% Construct BTD model
Y = A * kr(Xb, B).';         % Compute tensor Y using Kronecker product
Y = reshape(Y, Is);          % Reshape Y to match the desired dimensions
nY = norm(Y(:));             % Compute the norm of Y

%% Set optimization parameters and run BTD algorithm
tau = 1e-6;                  % Regularization parameter
gamma = 2e-4;                % Step size for optimization
opts.maxit = 1e3;            % Maximum iterations
opts.tol = 1e-5;             % Tolerance for stopping criteria
opts.dispfac = 20;           % Display factor for intermediate results

% Run the BTD algorithm and get estimated factors
[Ae, Be, Xe, Lse, outinfo] = caglbtd(Y/nY, R, max(Ls), @(x) projhankel(x), gamma, tau, opts);

% Pad with zeros to match the expected number of columns (if fewer blocks are 
% estimated than the length of Ls), in case CAGL discards a block
if numel(Lse) < length(Ls)
    Lse = [Lse, zeros(1, length(Ls) - numel(Lse))];
end

%% Provide guidance to the user on interpreting the results
fprintf('\n.\n.\n-- The original structure has Ranks: %s.\n', num2str(Ls));

if isequal(sort(Lse, 'descend'), Ls)
    fprintf('\n-- The ranks were successfully estimated.\n');
else
    fprintf('\n\t-- Estimation: %s. The result may differ, as the algorithm can fail to obtain the correct estimation in a single run.\n', num2str(Lse));
end
