function yl = stridh(n, f0, fvar, fvarf, M, amp, ampvar, ampvarf, Fs)
% STRIDH: Simulates atrial fibrillation-like signals using a model
% described by Stridh et al.
% 
% Parameters:
%  n        : Sample indices (time vector)
%  f0       : Base frequency of the signal (in Hz)
%  fvar     : Frequency variation factor
%  fvarf    : Frequency modulation factor for frequency variation
%  M        : Number of harmonics to generate
%  amp      : Base amplitude of the signal
%  ampvar   : Amplitude variation factor
%  ampvarf  : Frequency modulation factor for amplitude variation
%  Fs       : Sampling frequency (in Hz)
%
% Returns:
%  yl       : Simulated atrial fibrillation-like signal (output)

% Preallocate matrix for the M harmonics
ym = zeros(M, length(n)); 

% Loop over the number of harmonics (M)
for i = 1:M
    
    % Compute the amplitude modulation term 'ali' for each harmonic
    % (2 / (i*pi)) is a scaling factor for the i-th harmonic.
    % The amplitude varies with a sinusoidal term.
    ali = (2 / (i*pi)) * (amp + ampvar * sin(2*pi*(ampvarf/Fs)*n));
    
    % Compute the phase modulation term 'theta' for the i-th harmonic
    % The base frequency f0 is modulated by a sinusoidal frequency variation term.
    theta = 2*pi*(f0/Fs)*n + (fvar/fvarf) * sin(2*pi*(fvarf/Fs)*n);
    
    % Calculate the i-th harmonic and store in matrix 'ym'
    % Each harmonic is a sine wave with amplitude 'ali' and phase 'theta'
    ym(i,:) = ali .* sin(i * theta);
end

% Sum all harmonics and negate to create the output signal 'yl'
% The sum of all harmonics produces the final AF-like signal.
yl = -sum(ym);

end
