%% 无噪声 SHS 正向模型可逆性实验
% 固定 spe11 的 640 个波数与当前采样间隔，比较 640 和 1280 个探测器点。
% 与原脚本一样，以零位置为中心采样；增加点数意味着扩大探测器采样范围，
% 不代表用插值或补零增加了真实观测。
% 本实验只读取输入数据，不修改原函数，也不保存结果。

projectDir = fileparts(mfilename('fullpath'));
addpath(projectDir);
data = load(fullfile(projectDir, 'data', 'spe11.mat'), 'sigma', 'spe11');
sigma = double(data.sigma(:));
originalSpectrum = double(data.spe11(:));
instrument = SHSInstrument();
sampleCounts = [640, 1280];
numBins = numel(sigma);
results = struct([]);

if numel(originalSpectrum) ~= numBins || any(~isfinite(sigma)) || ...
        any(~isfinite(originalSpectrum)) || norm(originalSpectrum) == 0
    error('experiment:InvalidSpectrum', '波数和非零光谱须为同长度有限向量。');
end

%% 正向矩阵、数值秩与最小二乘复原
% I=A*B，与 B_to_I 中各谱元的 B(j)*(1+cos(phase)) 相同。
for caseIndex = 1:numel(sampleCounts)
    sampleCount = sampleCounts(caseIndex);
    testInstrument = instrument;
    testInstrument.width = sampleCount;
    testInstrument.x = ((1 - sampleCount / 2):sampleCount / 2) * instrument.delta_x;
    phase = 8 * pi * tand(testInstrument.theta_littrow) * ...
        testInstrument.x(:) * (sigma.' - testInstrument.sigma_littrow);
    forwardMatrix = 1 + cos(phase);
    simulatedIntensity = forwardMatrix * originalSpectrum;

    % 直接调用现有函数核对矩阵公式，避免只验证自定义模型自身。
    referenceIntensity = B_to_I(sigma, originalSpectrum, testInstrument).';
    forwardError = norm(simulatedIntensity - referenceIntensity) / norm(referenceIntensity);

    [leftVectors, singularMatrix, rightVectors] = svd(forwardMatrix, 'econ');
    singularValues = diag(singularMatrix);
    tolerance = max(size(forwardMatrix)) * eps(singularValues(1));
    numericalRank = sum(singularValues > tolerance);
    if numericalRank == numBins
        conditionNumber = singularValues(1) / singularValues(end);
    else
        conditionNumber = Inf;
    end
    recoveredSpectrum = rightVectors(:, 1:numericalRank) * ...
        ((leftVectors(:, 1:numericalRank)' * simulatedIntensity) ./ ...
        singularValues(1:numericalRank));
    spectralError = norm(recoveredSpectrum - originalSpectrum) / norm(originalSpectrum);
    residualError = norm(forwardMatrix * recoveredSpectrum - simulatedIntensity) / ...
        norm(simulatedIntensity);

    results(caseIndex).SampleCount = sampleCount;
    results(caseIndex).NumericalRank = numericalRank;
    results(caseIndex).RankTolerance = tolerance;
    results(caseIndex).ConditionNumber = conditionNumber;
    results(caseIndex).SmallestSingularValue = singularValues(end);
    results(caseIndex).ForwardError = forwardError;
    results(caseIndex).SpectralError = spectralError;
    results(caseIndex).ResidualError = residualError;
    results(caseIndex).SingularValues = singularValues;
    results(caseIndex).RecoveredSpectrum = recoveredSpectrum;

    fprintf('\n%d 个探测器采样点，%d 个光谱未知量：\n', sampleCount, numBins);
    fprintf('  数值秩：%d / %d（容差 %.3g）；条件数：%.6g\n', ...
        numericalRank, numBins, tolerance, conditionNumber);
    fprintf('  最小奇异值：%.6g；正向公式相对差异：%.3g\n', ...
        singularValues(end), forwardError);
    fprintf('  光谱相对误差：%.6g；干涉数据相对残差：%.6g\n', ...
        spectralError, residualError);
end

%% 比较光谱及奇异值
figure('Color', 'w', 'Name', 'SHS 无噪声可逆性实验', 'NumberTitle', 'off');
subplot(2, 1, 1);
plot(sigma, originalSpectrum, 'k', 'DisplayName', '输入光谱');
hold on;
for caseIndex = 1:numel(results)
    plot(sigma, results(caseIndex).RecoveredSpectrum, ...
        'DisplayName', sprintf('%d 采样点复原', results(caseIndex).SampleCount));
end
hold off;
xlabel('波数 / cm^{-1}'); ylabel('模拟光子数');
title('输入与矩阵最小二乘复原'); legend('Location', 'best'); grid on;

subplot(2, 1, 2);
hold on;
for caseIndex = 1:numel(results)
    semilogy(results(caseIndex).SingularValues, ...
        'DisplayName', sprintf('%d 采样点', results(caseIndex).SampleCount));
end
hold off;
xlabel('奇异值序号'); ylabel('奇异值');
title('正向矩阵奇异值'); legend('Location', 'best'); grid on;