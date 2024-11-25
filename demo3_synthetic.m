%------------------------------------------------------------------------------
% DEMO3_SYNTHETIC builds a Block Term Decomposition (BTD) model and estimates 
% its factors from a synthetic ECG signal using the Constrained Alternating 
% Group Lasso (CAGL) algorithm. It performs CAGL as presented in [1], with 
% $\gamma$-sweeping procedure,for this simple case, only 10 gammas iterations.
% It uses the file: 'ecg_synthetic.mat'
% The script plots:
%  - Synthetic ECG data downsampled
%  - Original sources vs estimated sources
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

%% Import Synthetic Data Observation
load('ecg_synthetic.mat')
y = sources_.Y;
t = sources_.t;

% Preprocess: downsample to reduce tensor size
dsfactor = 10; % Downsample factor 
Gu = [];
[nRows, ~] = size(y);

% Downsample each row
for r = 1:nRows
    Gu(r,:) = downsample(y(r,:), dsfactor);
end

Gu = ensureOddColumns(Gu);
%% Build Tensor Model
G = Tensorization_Hankel(Gu);
nG = sqrt(sum(G(:).^2));        % Storing tensor norm
G = G/nG;                       % Rescaling tensor (normalize)

%% Define model structure: Number of blocks and initial ranks
Re = 4;
Le = 20;
Lep = min([Le size(G,1)]);

%% Algorithm options
warmstart = true;
opts.verbose = true;
opts.plotblocks = true;
opts.dispfac = 50;
opts.tol = 3e-5;
opts.tolfeas = 1e-2;
opts.maxit = 4e3;
opts.optsgl.maxit = 2e2;
opts.optsgl.maxIter = opts.optsgl.maxit;
opts.optsgl.tol = 1e-4;
opts.tolProj = 1e-3;
opts.eta = 1e-2;
opts.psi = 1;
opts.regtype = 'sum';

% Constant for proximal term
tau = 1e-6;

% Regularization constants
Ngammas = 10;
gammas = linspace(8e-5, 5e-3, Ngammas);

totaltimer = tic;

%% CAGL
for ig = 1:length(gammas)

  % Warm start - using previous solution for next gamma
  if warmstart && ig > 1
    opts.A0 = zeros(size(G,1), Lep*Re);
    opts.B0 = zeros(size(G,2), Lep*Re);
    opts.X0 = zeros(size(G,3), Re);

    for r = 1:min([Re length(Lse)])
      inds = sum(Lse(1:r-1))+1:sum(Lse(1:r));
      opts.A0(:,(r-1)*Lep+1:r*Lep) = [Ae0(:, inds) zeros(size(G,1), Lep - Lse(r))];
      opts.B0(:,(r-1)*Lep+1:r*Lep) = [Be0(:, inds) zeros(size(G,2), Lep - Lse(r))];
      opts.X0(:,r) = Xe0(:,r);
    end

  else

    try
      opts = rmfield(opts,{'A0','B0','X0'});
    catch
    end
  end

    gamma = gammas(ig);

    disp(['gamma(' num2str(ig) ') = ' num2str(gamma) '............................... '])

    % Running algorithm and storing outputs
    exttimer = tic;
    [Ae0, Be0, Xe0, Lse, outinfo] = caglbtd(G, Re, Lep, @(x) projhankel(x), gamma, tau, opts); 
    exectime = toc(exttimer);

    % Computing blocks in original space
    Ae = Ae0;
    Be = nG * Be0;
    Xe = Xe0;

    disp('----------------------------- Results ------------------------')
    disp(['Final normalized error = ' num2str(outinfo.err(end))]);
    disp(['Execution time = ' num2str(exectime) ' sec']);
end

disp('+ + + + + + + + + + + + + + + + + + + + + + + + + + + + + + ')

disp(['Total time = ' num2str(toc(totaltimer)) ' sec']);

%% Plot resulting signal
figure("Name", "Downsampled y")
dst = downsample(t, dsfactor);
for i = 1:12
    subplot(6,2,i)
    plot(dst, Gu(i,:))
    title(['Synthetic ECG Lead ', num2str(i)]);
end 

% Extract and normalize the AA source
AA = sources_.AA_source;
AA = AA / norm(AA); % Normalize AA by its Euclidean norm

% Extract and normalize the VA source
VA = sources_.VA_source;
VA = VA / norm(VA); % Normalize VA by its Euclidean norm

% Extract external sources and reshape the result
[hr, Hr] = extsources(Ae, Be, Lse, dsfactor); % hr: external sources
S = cell2mat(hr)'; % Convert cell array to matrix and transpose

% Determine the minimum length between AA, VA, and S for trimming
trim_e = min([length(AA), length(VA), length(S)]);
AA = AA(1:trim_e); % Trim AA to the minimum length
VA = VA(1:trim_e); % Trim VA to the minimum length
S = S(:, 1:trim_e); % Trim S (keeping all rows, up to trim_e columns)

% Normalize each row of S by its respective Euclidean norm
S = S ./ vecnorm(S, 2, 2); % vecnorm computes the norm for each row

% Initialize polarity correlation arrays
polarity_AA = zeros(1, size(S, 1)); % Preallocate for AA correlation
polarity_VA = zeros(1, size(S, 1)); % Preallocate for VA correlation

% Loop through each row of S and calculate correlation with AA and VA
for ii = 1:size(S, 1)
    % Calculate the correlation of AA with each row of S
    polarity_AA(ii) = mean(diag(fliplr(corrcoef(AA, S(ii,:)))));
    % Calculate the correlation of VA with each row of S
    polarity_VA(ii) = mean(diag(fliplr(corrcoef(VA, S(ii,:)))));
end

% Find the row of S that is most correlated with AA
[~, AA_index] = max(abs(polarity_AA));
% Find the row of S that is most correlated with VA
[~, VA_index] = max(abs(polarity_VA));

% Extract the estimated signals based on maximum correlation
AAe = S(AA_index, :); % Estimated AA source
VAe = S(VA_index, :); % Estimated VA source

% Check if the estimation is inverted (negative correlation)
if polarity_AA(AA_index) < 0
    AAe = -AAe; % Flip the signal if correlation is negative
end
if polarity_VA(VA_index) < 0
    VAe = -VAe; % Flip the signal if correlation is negative
end

% Plot the original AA source and its estimation
figure('Name', 'Atrial Activity');
subplot(2,1,1); % Create first subplot
plot(AA, 'DisplayName', 'Source', 'LineStyle', ':', 'LineWidth', 3); % Original source
hold on;
plot(AAe, 'DisplayName', 'Estimation', 'LineStyle', '-', 'LineWidth', 1.5); % Estimated source
hold off;
title(['Block ' num2str(AA_index) ', rank = ' num2str(Lse(AA_index)) ]);
legend show;

% Plot the original VA source and its estimation
subplot(2,1,2); % Create second subplot
plot(VA, 'DisplayName', 'Source', 'LineStyle', ':', 'LineWidth', 3); % Original source
hold on;
plot(VAe, 'DisplayName', 'Estimation', 'LineStyle', '-', 'LineWidth', 1.5); % Estimated source
hold off;
title(['Block ' num2str(VA_index) ', rank = ' num2str(Lse(VA_index)) ]);
sgtitle('Estimated Blocks'); % Add title for the figure