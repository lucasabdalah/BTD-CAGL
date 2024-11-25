%------------------------------------------------------------------------------
% DEMO2_STRUCTURE builds a Block Term Decomposition (BTD) model and estimates 
% its factors using the Constrained Alternating Group Lasso (CAGL) algorithm.
% It is based on DEMO1_STRUCTURE, but modified to perform the estimation 
% multiple times (as specified by the RMC variable). The script plots the 
% relative frequency of the true L_s rank estimation of each block.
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
gamma = 2e-5;                % Step size for optimization
% gamma = 2e-4;                % Step size for optimization
opts.maxit = 1e3;            % Maximum iterations
opts.tol = 1e-5;             % Tolerance for stopping criteria
opts.dispfac = 100;          % Display factor for intermediate results

% Run the BTD algorithm and get estimated factors
RMC = 100;                    % Number of iterations
results(RMC) = struct();     % Initialize a structure array to store results

for rmc = 1:RMC
    fprintf('\n.\n.\n>>> Monte Carlo Round: %d \n.\n.\n', rmc)
    
    % Store the results directly in the structure on the same line
    [results(rmc).Ae, results(rmc).Be, results(rmc).Xe, results(rmc).Lse, results(rmc).outinfo] = ...
        caglbtd(Y/nY, R, max(Ls), @(x) projhankel(x), gamma, tau, opts);

    % Pad with zeros to meet the expected number of columns (if it estimates less blocks than 3)
    if numel(results(rmc).Lse) < length(Ls)
        results(rmc).Lse = [results(rmc).Lse, zeros(1, length(Ls) - numel(results(rmc).Lse))];
    end
end

%% Prepare Results
all_Lse = reshape([results.Lse], 3, [])';           % Concatenate all Lse vectors from results into a single array
bool_matrix = false(size(all_Lse, 1), 3);           % Boolean matrix to store results

% Use vectorized operations to fill the boolean matrix
for col_idx = 1:length(Ls)
    bool_matrix(:, col_idx) = any(all_Lse == Ls(col_idx), 2);
end

all_positive = sum(all(bool_matrix, 2));            % Create a boolean matrix indicating if all columns in each row are true
rel_freq = (sum(bool_matrix)/size(bool_matrix, 1)); % Calculate the percentage of good estimation in each column

%% Figure: bar chart to show relative frequency
figure('name', 'Correct estimation relative frequency for each block');
bar(rel_freq);
title(cellstr(['True Structure Relative Frequency: ', num2str(all_positive/RMC)]));
xlabel('L_s');
ylabel('Relative Frequency (per block)');
xticks(1:length(rel_freq));  % Ensure x-axis ticks are labeled correctly
xticklabels(cellstr(num2str(Ls'))');
ylim([0 1]);
grid on;

%% Provide guidance to the user on interpreting the results
fprintf('\n.\n.\n-- Original structure has Ranks: %s.', num2str(Ls));
fprintf('\n-- Relative frequency of structure Ranks: %s.', num2str(rel_freq));
fprintf('\n-- Relative frequency of true structure find: %s.\n', num2str(all_positive/RMC));

