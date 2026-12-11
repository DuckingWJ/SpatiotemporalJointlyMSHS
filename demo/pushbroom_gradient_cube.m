%% 推扫误差、梯度配准与光谱立方体演示
% 默认使用小规模数据；可在运行前设置 demoFrameWidth、demoFrameHeight、
% demoErrorAmplitude。后者为每轴随机平移的最大绝对值，默认 0.02 像素。
% 逐帧误差只包括亚像素平移，不是探测器散粒噪声或暗噪声。
% 配准使用灰度场景帧；带载波帧用于提取干涉序列。
% 误差和配准造成的越界采样填 0，并保留有效掩码记录信息丢失。

demoDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(demoDir);
dataDir = fullfile(projectDir, 'data');
addpath(projectDir);
instrument = SHSInstrument();
if ~exist('demoFrameWidth', 'var') || isempty(demoFrameWidth)
    demoFrameWidth = 64;
end
if ~exist('demoFrameHeight', 'var') || isempty(demoFrameHeight)
    demoFrameHeight = 128;
end
if ~exist('demoErrorAmplitude', 'var') || isempty(demoErrorAmplitude)
    demoErrorAmplitude = 0.02;
end
frameWidth = demoFrameWidth;
frameHeight = demoFrameHeight;
detectorWidth = frameWidth;
detectorHeight = frameHeight;
if ~isscalar(frameWidth) || ~isscalar(frameHeight) || ...
        ~isfinite(frameWidth) || ~isfinite(frameHeight) || ...
        frameWidth ~= fix(frameWidth) || frameHeight ~= fix(frameHeight) || ...
        frameWidth < 8 || detectorWidth > instrument.width || frameHeight < 8
    error('demo_gradient_cube:InvalidSize', ...
        '帧宽须在 8 到探测器宽度之间，帧高至少为 8。');
end
if ~isscalar(demoErrorAmplitude) || ~isreal(demoErrorAmplitude) || ...
        ~isfinite(demoErrorAmplitude) || demoErrorAmplitude < 0 || demoErrorAmplitude > 0.15
    error('demo_gradient_cube:InvalidErrorAmplitude', '随机平移最大幅度须在 0 到 0.15 像素之间。');
end

%% 加载场景和光谱
sceneData = load(fullfile(dataDir, 'RE_spline.mat'), 'RE_spline');
scene = sceneData.RE_spline{5};
clear sceneData;
spectrumData = load(fullfile(dataDir, 'spe11.mat'), 'sigma', 'spe11');
carrier = B_to_I(spectrumData.sigma, spectrumData.spe11, instrument);
interferogram = repmat(carrier(1:detectorWidth), detectorHeight, 1);

%% 生成逐列推扫帧，选取中间帧作为目标
frameCount = 2 * frameWidth - 1;
targetFrameIndex = frameWidth;
coverageWidth = detectorWidth + frameCount - 1;
[sceneHeight, sceneWidth] = size(scene);
if sceneHeight < detectorHeight || sceneWidth < coverageWidth
    error('demo_gradient_cube:SceneTooSmall', '场景不足以生成指定尺寸的推扫数据。');
end
startRow = floor((sceneHeight - detectorHeight) / 2) + 1;
coverageLeft = floor((sceneWidth - coverageWidth) / 2) + 1;
startColumn = coverageLeft + frameCount - 1;
idealFrames = GeneratePushbroom(scene, [startRow, startColumn], ...
    [detectorHeight, detectorWidth]);

%% 逐帧注入可复现的小幅随机平移
randomState = rng;
rng(2026);
injectedErrors = 2 * demoErrorAmplitude * (rand(frameCount, 2) - 0.5);
rng(randomState);
noisyFrames = cell(1, frameCount);
modulatedFrames = cell(1, frameCount);
frameMasks = cell(1, frameCount);
for frameIndex = 1:frameCount
    noisyFrames{frameIndex} = ApplyPushbroomError( ...
        double(idealFrames{frameIndex}), injectedErrors(frameIndex, :), 'Boundary', 'zero');
    frameMasks{frameIndex} = ApplyPushbroomError( ...
        ones(detectorHeight, detectorWidth), injectedErrors(frameIndex, :), 'Boundary', 'zero') > 0.999999;
    modulatedFrames{frameIndex} = noisyFrames{frameIndex} .* interferogram;
end
targetImage = noisyFrames{targetFrameIndex};

%% 先用已知一步推扫对齐相邻重叠区域，再估计小误差
% GradientRegister 的参数描述当前帧坐标到前一帧坐标的映射。
% 两个局部条带的原点相差一列，转换到各自的完整帧坐标后逐帧累积。
frameToFirst = zeros(3, 3, frameCount);
frameToFirst(:, :, 1) = eye(3);
adjacentTransforms = zeros(frameCount - 1, 3);
referenceCenter = [detectorWidth / 2; (detectorHeight + 1) / 2];
movingCenter = referenceCenter + [1; 0];
for frameIndex = 2:frameCount
    referenceOverlap = noisyFrames{frameIndex - 1}(:, 1:end-1);
    movingOverlap = noisyFrames{frameIndex}(:, 2:end);
    referenceOverlap(~frameMasks{frameIndex - 1}(:, 1:end-1)) = NaN;
    movingOverlap(~frameMasks{frameIndex}(:, 2:end)) = NaN;
    [~, transform] = GradientRegister({movingOverlap}, referenceOverlap);
    adjacentTransforms(frameIndex - 1, :) = transform;
    angle = transform(3);
    rotation = [cos(angle), -sin(angle); sin(angle), cos(angle)];
    offset = referenceCenter + transform(1:2).' - rotation * movingCenter;
    movingToPrevious = [rotation, offset; 0, 0, 1];
    frameToFirst(:, :, frameIndex) = frameToFirst(:, :, frameIndex - 1) * movingToPrevious;
end

%% 在目标坐标系中提取每个像元的干涉序列
% 名义探测器列 j 在帧 k 对应目标列 r，满足 k = targetFrameIndex + j - r。
% 实际空间采样位置由梯度估计的变换得到，双线性插值会产生额外误差。
interferogramCube = zeros(frameHeight, frameWidth, frameWidth);
validSamples = false(frameHeight, frameWidth, frameWidth);
[targetColumnGrid, targetRowGrid] = meshgrid(1:frameWidth, 1:frameHeight);
for frameIndex = 1:frameCount
    shift = targetFrameIndex - frameIndex;
    targetColumns = max(1, 1 + shift):min(frameWidth, frameWidth + shift);
    detectorColumns = targetColumns - shift;
    targetToFrame = frameToFirst(:, :, frameIndex) \ frameToFirst(:, :, targetFrameIndex);
    coordinates = targetToFrame * [reshape(targetColumnGrid(:, targetColumns), 1, []); ...
        reshape(targetRowGrid(:, targetColumns), 1, []); ones(1, frameHeight * numel(targetColumns))];
    sourceColumns = reshape(coordinates(1, :), frameHeight, []);
    sourceRows = reshape(coordinates(2, :), frameHeight, []);
    sampled = interp2(modulatedFrames{frameIndex}, sourceColumns, sourceRows, 'linear', 0);
    sampledMask = interp2(double(frameMasks{frameIndex}), sourceColumns, sourceRows, 'linear', 0) > 0.999999;
    for columnIndex = 1:numel(targetColumns)
        interferogramCube(:, targetColumns(columnIndex), detectorColumns(columnIndex)) = ...
            sampled(:, columnIndex);
        validSamples(:, targetColumns(columnIndex), detectorColumns(columnIndex)) = ...
            sampledMask(:, columnIndex);
    end
end

%% 对所有干涉序列做 FFT，并用有效掩码标记边界信息丢失
validPixels = all(validSamples, 3) & frameMasks{targetFrameIndex};
firstPixel = find(validPixels, 1);
if isempty(firstPixel)
    warning('demo_gradient_cube:NoCompletePixels', ...
        '没有完整有效的干涉序列；所有像元的光谱都受到边界零填充影响。');
    firstPixel = sub2ind([frameHeight, frameWidth], ceil(frameHeight / 2), ceil(frameWidth / 2));
end
[firstRow, firstColumn] = ind2sub([frameHeight, frameWidth], firstPixel);
[fullWavenumber, firstSpectrum] = I_to_B( ...
    reshape(interferogramCube(firstRow, firstColumn, :), 1, []), instrument);
nonDC = fullWavenumber ~= instrument.sigma_littrow;
wavenumberAxis = fullWavenumber(nonDC);
spectralCube = zeros(frameHeight, frameWidth, numel(wavenumberAxis));
for pixelIndex = 1:frameHeight * frameWidth
    [rowIndex, columnIndex] = ind2sub([frameHeight, frameWidth], pixelIndex);
    if pixelIndex == firstPixel
        spectrum = firstSpectrum;
    else
        [~, spectrum] = I_to_B( ...
            reshape(interferogramCube(rowIndex, columnIndex, :), 1, []), instrument);
    end
    spectralCube(rowIndex, columnIndex, :) = reshape(spectrum(nonDC), 1, 1, []);
end
fprintf('帧数：%d；目标帧：%d；完整有效目标像元：%d / %d。\n', ...
    frameCount, targetFrameIndex, nnz(validPixels), numel(validPixels));
fprintf('干涉立方体：%d×%d×%d；频谱立方体：%d×%d×%d。\n', ...
    size(interferogramCube, 1), size(interferogramCube, 2), size(interferogramCube, 3), ...
    size(spectralCube, 1), size(spectralCube, 2), size(spectralCube, 3));

%% 目标场景、配准结果和像元光谱
exampleFrame = targetFrameIndex + 1;
referenceOverlap = noisyFrames{targetFrameIndex}(:, 1:end-1);
movingOverlap = noisyFrames{exampleFrame}(:, 2:end);
referenceOverlap(~frameMasks{targetFrameIndex}(:, 1:end-1)) = NaN;
movingOverlap(~frameMasks{exampleFrame}(:, 2:end)) = NaN;
[registeredExample, ~] = GradientRegister({movingOverlap}, referenceOverlap);
registeredExample{1}(~isfinite(registeredExample{1})) = 0;
figure('Color', 'w', 'Name', '推扫误差与梯度配准', 'NumberTitle', 'off');
subplot(2, 2, 1); imagesc(targetImage); axis image; colormap(gca, gray(256)); colorbar;
title('含误差的中间目标帧');
subplot(2, 2, 2); imagesc(registeredExample{1}); axis image; colormap(gca, gray(256)); colorbar;
title('相邻帧重叠区域配准结果');
subplot(2, 2, 3); imagesc(validPixels); axis image; colormap(gca, gray(2)); colorbar;
title('完整光谱有效像元掩码');
subplot(2, 2, 4); plot(wavenumberAxis, reshape(spectralCube(firstRow, firstColumn, :), 1, []));
grid on; xlabel('波数 / cm^{-1}'); ylabel('FFT 幅值'); title('示例像元的非直流单边光谱');

%% 三维光谱立方体：顶面为目标图像参照
validSpectrum = spectralCube(isfinite(spectralCube));
maxSpectrum = max(validSpectrum);
if isempty(maxSpectrum) || maxSpectrum == 0
    maxSpectrum = 1;
end
targetDisplay = targetImage;
targetValues = targetDisplay(isfinite(targetDisplay));
targetMin = min(targetValues);
targetRange = max(targetValues) - targetMin;
if targetRange > 0
    targetDisplay = (targetDisplay - targetMin) / targetRange;
else
    targetDisplay(isfinite(targetDisplay)) = 0;
end
figure('Color', 'w', 'Name', '梯度配准后的光谱立方体', 'NumberTitle', 'off');
hold on;
[rowGrid, spectralGrid] = meshgrid(1:frameHeight, wavenumberAxis);
surface(ones(size(rowGrid)), rowGrid, spectralGrid, ...
    reshape(spectralCube(:, 1, :), frameHeight, [])', 'EdgeColor', 'none');
surface(frameWidth * ones(size(rowGrid)), rowGrid, spectralGrid, ...
    reshape(spectralCube(:, end, :), frameHeight, [])', 'EdgeColor', 'none');
[columnGrid, spectralGrid] = meshgrid(1:frameWidth, wavenumberAxis);
surface(columnGrid, ones(size(columnGrid)), spectralGrid, ...
    reshape(spectralCube(1, :, :), frameWidth, [])', 'EdgeColor', 'none');
surface(columnGrid, frameHeight * ones(size(columnGrid)), spectralGrid, ...
    reshape(spectralCube(end, :, :), frameWidth, [])', 'EdgeColor', 'none');
[columnGrid, rowGrid] = meshgrid(1:frameWidth, 1:frameHeight);
surface(columnGrid, rowGrid, wavenumberAxis(end) * ones(size(columnGrid)), ...
    repmat(targetDisplay, 1, 1, 3), 'EdgeColor', 'none');
hold off;
xlabel('目标列'); ylabel('目标行'); zlabel('波数 / cm^{-1}');
title({'梯度配准后的单边幅值谱立方体', '顶部为目标图像参照，不是光谱切片'});
clim([0, maxSpectrum]); colorbar; view(40, 25); axis tight;
pbaspect([1, 1, 1]); grid on; rotate3d on;