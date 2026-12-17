function I = B_to_I(sigma, B, instrument)
%% SPECTRUM_TO_DETECTOR_I Convert a spectrum to detector I.
% Inputs:
%   sigma  - Vector of spectral-bin sigmas in cm^-1.
%   B - Matching vector of simulated photon counts per bin.
%   instrument  - SHSInstrument instance describing the instrument.
%
% Output:
%   I - 1-by-instrument.width detector I vector.
%
% Each spectral bin contributes a cosine interferogram; contributions are
% summed without dividing by detector width, unlike B_sigma_to_I.m.

%% 参数检验
if ~isvector(sigma) || isempty(sigma) || ...
        ~isnumeric(sigma) || ~isreal(sigma) || any(~isfinite(sigma(:)))
    error('spectrum_to_detector_I:Invalidsigma', ...
        'sigma 必须是非空、有限的实数向量。');
end
if ~isvector(B) || isempty(B) || ...
        ~isnumeric(B) || ~isreal(B) || ...
        any(~isfinite(B(:)))
    error('spectrum_to_detector_I:InvalidB', ...
        'B 必须是非空、有限的实数向量。');
end
if numel(sigma) ~= numel(B)
    error('spectrum_to_detector_I:LengthMismatch', ...
        '波数向量和光子数向量长度必须一致。');
end
if ~isa(instrument, 'SHSInstrument') || ~isscalar(instrument)
    error('spectrum_to_detector_I:InvalidInstrument', ...
        'instrument 必须是标量 SHSInstrument 实例。');
end

%%  
I = zeros(1, instrument.width);
for i = 1:numel(sigma)
    phase = 8 * pi * (sigma(i) - instrument.sigma_littrow) .* instrument.x * tand(instrument.theta_littrow);
    I = I + B(i) .* (1 + cos(phase));
end
end
