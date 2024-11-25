%
% Scenario: Adds Atrial Fibrillation (AF) to an ECG signal based on the Stridh model
%

clearvars; close all; clc;   % Prepare ambient

%% Parameters

%% Create a structure with field names and values
% P :       Number of harmonics
% a :       Base amplitude of the AF signal
% Deltaa :  Amplitude variation factor
% f_a:      Amplitude variation modulation frequency (Hz)
% f_0:      Base frequency of the AF signal (Hz)
% deltaf:   Frequency variation factor
% F_f:      Frequency variation modulation frequency (Hz)
model_(1) = struct('P', 5, 'a', 150, 'Deltaa', 50, 'f_a', 0.08, 'F_s', 1000, ...
    'f_0', 8, 'deltaf', 0.3, 'F_f', 0.1);
model_(2) = struct('P', 3, 'a', 60, 'Deltaa', 18, 'f_a', 0.50, 'F_s', 1000, ...
    'f_0', 6, 'deltaf', 0.2, 'F_f', 0.23);

% Models presented in [1] Goulart et al.
parameters = 2;

% Noise parameters
noiseType = 0;   % 0 = Additive Gaussian Noise (AGN), 1 = Gaussian source with spatial signature
noiseStdDev = 0.1; % Standard deviation of the noise

% Scaling factor for the atrial component
atrialScale = 1e-3;

% Load the pre-processed real ventricular source
keepLead = 1; % Ventricular signal lead to keep (e.g., V1 corresponds to lead 7, V2 to lead 8)
data = load('s0531_rem_clean_proc');
ECGData = data.Yproc;  % Processed ECG data

% Sampling parameters
k = 12;                  % Number of ECG leads
initSample = 1000;       % Start sample index
numSamples = 1301;       % Number of samples to extract
windowSamples = initSample:(initSample + numSamples - 1); % Sampling window

% Time vector (corresponding to the sampling window)
timeVector = [0:length(windowSamples)-1] / model_(parameters).F_s;

%% Ventricular Signal Windowing and Normalization

% Extract and normalize the ventricular signal from the specified lead
ventricularSignal = ECGData(keepLead, windowSamples); % Extract signal from selected lead
ventricularSignal = ventricularSignal / std(ventricularSignal); % Normalize the signal

% Generate random spatial signature for the ventricular signal
ventricularSpatialSignature = randn(k, 1);
ventricularSpatialSignature = ventricularSpatialSignature / norm(ventricularSpatialSignature); % Normalize

% Apply spatial signature to the ventricular signal
ventricular_activity = ventricularSpatialSignature * ventricularSignal;

%% Atrial Source Generation using Stridh Model

% Initialize atrial source (AF signal)
atrialSource = zeros(numSamples, 1);
for sampleIdx = 1:numSamples
    % Generate atrial source at each sample point
    atrialSource(sampleIdx) = stridh(sampleIdx, model_(parameters).f_0, model_(parameters).deltaf, ...
                                     model_(parameters).F_f, model_(parameters).P, ...
                                     model_(parameters).a, model_(parameters).Deltaa, ...
                                     model_(parameters).f_a, model_(parameters).F_s);
end

% Scale and normalize the atrial source
atrialSource = 0.05 + atrialScale * atrialSource; % Add baseline and scale
% atrialSource = atrialSource / std(atrialSource); % Normalize the AF signal

%% Generate Observed Signal (ECG + AF + Noise)

% Generate random spatial signature for the atrial source
atrialSpatialSignature = atrialScale*randn(k, 1);
atrialSpatialSignature = atrialSpatialSignature / norm(atrialSpatialSignature); % Normalize

% Apply spatial signature to the atrial source
atrial_activity = atrialSpatialSignature * atrialSource';

% Add noise to the signal based on the chosen noise type
if noiseType == 0
    % Additive Gaussian Noise (AGN)
    noise = randn(size(atrial_activity));
else
    % Gaussian source with spatial signature
    noiseSpatialSignature = randn(k, 1);
    noiseSpatialSignature = noiseSpatialSignature / norm(noiseSpatialSignature); % Normalize
    
    noise = randn(1, numSamples);
    noise = noiseSpatialSignature * noise;
end

% Combine ventricular, atrial, and noise components to generate the final observed signal
observedSignal = atrial_activity + ventricular_activity + noiseStdDev * noise;

%% Results
% The resulting signal 'observedSignal' contains the combined AF, ventricular signal, and noise.

% Plot resulting signal
figure
for i = 1:12
    subplot(6,2,i)
    plot(timeVector, observedSignal(i,:))
end

%% Save Sources
sources_ = struct(...
    'Y', observedSignal, ...
    't', timeVector,...
    'AA_source',  atrialSource', ...
    'VA_source',  ventricularSignal, ...
    'parameters', model_(parameters) ...
    );
   
save('ecg_synthetic.mat', 'sources_');