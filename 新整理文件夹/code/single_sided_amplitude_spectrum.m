function [amplitude, frequency] = single_sided_amplitude_spectrum(data, dimension, fftLength)
%% SINGLE_SIDED_AMPLITUDE_SPECTRUM 实数信号的单边幅值谱
% 幅值按 FFT 长度归一化；除直流和偶数长度的奈奎斯特点外，单边幅值乘 2。
% frequency 的单位为周期/采样点，不代表已标定的物理频率或波数。
arguments
    data {mustBeNumeric, mustBeReal, mustBeFinite, mustBeNonempty}
    dimension (1,1) double {mustBeInteger, mustBePositive}
    fftLength (1,1) double {mustBeInteger, mustBePositive} = size(data, dimension)
end

transform = abs(fft(data, fftLength, dimension)) / fftLength;
index = repmat({':'}, 1, max(ndims(transform), dimension));
index{dimension} = 1:(floor(fftLength / 2) + 1);
amplitude = transform(index{:});

index{dimension} = 2:(floor((fftLength - 1) / 2) + 1);
amplitude(index{:}) = 2 * amplitude(index{:});
frequency = (0:floor(fftLength / 2)) / fftLength;
end