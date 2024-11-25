%------------------------------------------------------------------------------
% DEMO4_SYNTHETIC builds a Block Term Decomposition (BTD) model and estimates 
% its factors from a synthetic ECG signal using the Constrained Alternating 
% Group Lasso (CAGL) algorithm. It performs CAGL as presented in [1], with 
% $\gamma$-sweeping procedure,for this simple case, only 10 gammas iterations.
% It uses the file: 'ecg_synthetic.mat'% 
% The script plots:
%  - Map the Hankel matrices into signal vectors to plot all estimated sources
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
% 2024/09/20: adapted by Lucas Abdalah (I3S lab, UCA, Sophia Antipolis, France)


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
opts.dispfac = 20;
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

%% Plot signal for each estimated block 
plotBlocks(Ae, Be, Lse);