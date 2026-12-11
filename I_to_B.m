function [sigma, B] = I_to_B(I, instrument)
%% I_TO_B 将单条干涉序列转换为单边幅值谱
% [sigma, B] = I_to_B(I, instrument)
% I：按探测器列顺序均匀采样的实数光强向量。
% instrument：SHSInstrument 实例，提供参考波数、波段范围、角度和采样间隔。
% sigma：递增的波数坐标，单位 cm^-1。
% B：对应的单边幅值谱，保留直流频点，长度为 floor(N/2)+1。
%
% 不扣除均值，保留干涉图直流分量。直流混合了所有谱元的背景，
% 不能直接视为参考波数处的独立光谱强度。FFT 幅值不做归一化；
% 单边谱中除直流和奈奎斯特点外的频点乘 2，以合并共轭频率幅值。
% 直接对 N 个输入样本进行 FFT，不补零。
% 公式假设输入按 instrument.delta_x 等间距采样，并使用 B_to_I 的模型；
% 无窗函数、相位校正或仪器响应校正。波段跨越参考波数时两侧会混叠。

if ~isnumeric(I) || ~isreal(I) || ~isvector(I) || ...
        numel(I) < 2 || any(~isfinite(I(:)))
    error('interferogram_to_spectrum:InvalidI', ...
        '光强必须是至少包含两个有限实数的向量。');
end
if ~isa(instrument, 'SHSInstrument') || ~isscalar(instrument)
    error('interferogram_to_spectrum:InvalidInstrument', ...
        'instrument 必须是标量 SHSInstrument 实例。');
end
if ~isscalar(instrument.delta_x) || ~isfinite(instrument.delta_x) || ...
        ~isreal(instrument.delta_x) || instrument.delta_x <= 0 || ...
        ~isscalar(instrument.theta_littrow) || ~isfinite(instrument.theta_littrow) || ...
        ~isreal(instrument.theta_littrow) || instrument.theta_littrow <= 0 || ...
        instrument.theta_littrow >= 90
    error('interferogram_to_spectrum:InvalidSampling', ...
        '仪器采样间隔必须为有限正数，Littrow 角必须在 0 到 90 度之间。');
end
if ~isscalar(instrument.sigma1) || ~isscalar(instrument.sigma2) || ...
        ~isscalar(instrument.sigma_littrow) || ...
        ~isreal(instrument.sigma1) || ~isreal(instrument.sigma2) || ...
        ~isreal(instrument.sigma_littrow) || ...
        any(~isfinite([instrument.sigma1, instrument.sigma2, instrument.sigma_littrow])) || ...
        instrument.sigma1 >= instrument.sigma2
    error('interferogram_to_spectrum:InvalidBand', '仪器波数范围或参考波数无效。');
end

if instrument.sigma_littrow >= instrument.sigma2
    direction = -1;
elseif instrument.sigma_littrow <= instrument.sigma1
    direction = 1;
else
    error('interferogram_to_spectrum:AmbiguousBand', ...
        '波段跨越 Littrow 波数，单边幅值谱无法区分参考波数两侧。');
end

%%
I = double(I(:).');
numSamples = numel(I);
B = abs(fft(I));
B = B(1:floor(numSamples / 2) + 1);
B(2:floor((numSamples - 1) / 2) + 1) = 2 * B(2:floor((numSamples - 1) / 2) + 1);
frequency = (0:floor(numSamples / 2)) / (numSamples * instrument.delta_x);
sigma = instrument.sigma_littrow + direction * frequency / (4 * tand(instrument.theta_littrow));
if direction < 0
    sigma = fliplr(sigma);
    B = fliplr(B);
end
end