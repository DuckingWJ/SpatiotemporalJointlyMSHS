%% 推扫误差，梯度配准复原光谱立方体
% 
% 单帧尺寸使用 SHSInstrument 的探测器尺寸；可在运行前设置
% demoErrorMean 和 demoErrorStd，分别控制随机平移均值和标准差（单位：像素）。
% 可在运行前设置 targetTopLeft 和 targetBottomRight，格式为 [行, 列]，
% 坐标从 1 开始且包含两个端点；默认在探测器四周各留出 16 像素。
% 逐帧误差只包括亚像素平移，不是探测器散粒噪声或暗噪声。
% 配准使用灰度场景帧；带载波帧用于提取干涉序列。
% 误差和配准造成的越界采样填 0。

demoDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(demoDir);
dataDir = fullfile(projectDir, 'data');
addpath(projectDir);
instrument = SHSInstrument();
demoErrorMean = 0.005;
demoErrorStd = 0.01;

frameWidth = instrument.width;
frameHeight = instrument.height;

% 默认边距，目标区域左上坐标，目标区域右下坐标
defaultMargin = min(16, floor((min(frameHeight, frameWidth) - 2) / 2));
targetTopLeft = [1 + defaultMargin, 1 + defaultMargin];
targetBottomRight = [frameHeight - defaultMargin, frameWidth - defaultMargin];

targetRows = targetTopLeft(1):targetBottomRight(1);
targetCols = targetTopLeft(2):targetBottomRight(2);
targetHeight = numel(targetRows);
targetWidth = numel(targetCols);

%% 加载场景和光谱
sceneData = load(fullfile(dataDir, 'RE_spline.mat'), 'RE_spline');
scene = sceneData.RE_spline{5};
clear sceneData;
spectrumData = load(fullfile(dataDir, 'spe11.mat'), 'sigma', 'spe11');
carrier = B_to_I(spectrumData.sigma, spectrumData.spe11, instrument);
interferogram = repmat(carrier(1:frameWidth), frameHeight, 1);

%% 生成逐列推扫帧，选取中间帧作为目标
frameCount = 2 * frameWidth - 1;
targetFrameIndex = frameWidth;
coverageWidth = frameWidth + frameCount - 1;
[sceneHeight, sceneWidth] = size(scene);
startRow = floor((sceneHeight - frameHeight) / 2) + 1;
startColumn = floor((sceneWidth - coverageWidth) / 2) + 1 + frameCount - 1;
idealFrames = GeneratePushbroom(scene, [startRow, startColumn], [frameHeight, frameWidth]);

%% 逐帧注入小均值高斯随机平移
injectedErrors = demoErrorMean + demoErrorStd * randn(frameCount, 2);
noisyFrames = cell(1, frameCount);
modulatedFrames = cell(1, frameCount);
for frameIndex = 1:frameCount
    noisyFrames{frameIndex} = ApplyPushbroomError( ...
        double(idealFrames{frameIndex}), injectedErrors(frameIndex, :), 'Boundary', 'zero');
    modulatedFrames{frameIndex} = noisyFrames{frameIndex} .* interferogram;
end
targetImage = noisyFrames{targetFrameIndex};

%% 先用已知一步推扫对齐相邻重叠区域，再估计小误差
% GradientRegister 的参数描述当前帧坐标到前一帧坐标的映射。
% 两个局部条带的原点相差一列，转换到各自的完整帧坐标后逐帧累积。
frameToFirst = zeros(3, 3, frameCount);
frameToFirst(:, :, 1) = eye(3);
adjacentTransforms = zeros(3, 3, frameCount - 1);
for frameIndex = 2:frameCount
    referenceOverlap = noisyFrames{frameIndex - 1}(:, 1:end-1);
    movingOverlap = noisyFrames{frameIndex}(:, 2:end);
    transform = GradientRegister(movingOverlap, referenceOverlap);
    movingToPrevious = transform * [1, 0, -1; 0, 1, 0; 0, 0, 1];
    adjacentTransforms(:, :, frameIndex - 1) = movingToPrevious;
    frameToFirst(:, :, frameIndex) = frameToFirst(:, :, frameIndex - 1) * movingToPrevious;
end

%% 在目标坐标系中提取每个像元的干涉序列
% 名义探测器列 j 在帧 k 对应目标列 r，满足 k = targetFrameIndex + j - r。
% 实际空间采样位置由梯度估计的变换得到，双线性插值会产生额外误差。
interferogramCube = zeros(targetHeight, targetWidth, frameWidth);
[targetColumnGrid, targetRowGrid] = meshgrid(targetCols, targetRows);
for frameIndex = 1:frameCount
    shift = targetFrameIndex - frameIndex;
    targetColumns = max(targetTopLeft(2), 1 + shift):min(targetBottomRight(2), frameWidth + shift);
    if isempty(targetColumns)
        continue;
    end
    localColumns = targetColumns - targetTopLeft(2) + 1;
    detectorColumns = targetColumns - shift;
    targetToFrame = frameToFirst(:, :, frameIndex) \ frameToFirst(:, :, targetFrameIndex);
    coordinates = targetToFrame * [reshape(targetColumnGrid(:, localColumns), 1, []); ...
        reshape(targetRowGrid(:, localColumns), 1, []); ones(1, targetHeight * numel(targetColumns))];
    sourceColumns = reshape(coordinates(1, :), targetHeight, []);
    sourceRows = reshape(coordinates(2, :), targetHeight, []);
    sampled = interp2(modulatedFrames{frameIndex}, sourceColumns, sourceRows, 'linear', 0);
    for columnIndex = 1:numel(targetColumns)
        interferogramCube(:, localColumns(columnIndex), detectorColumns(columnIndex)) = ...
            sampled(:, columnIndex);
    end
end

%% 对所有干涉序列做 FFT
firstRow = ceil(targetHeight / 2);
firstColumn = ceil(targetWidth / 2);
firstPixel = sub2ind([targetHeight, targetWidth], firstRow, firstColumn);
[fullWavenumber, firstSpectrum] = I_to_B( ...
    reshape(interferogramCube(firstRow, firstColumn, :), 1, []), instrument);
nonDC = fullWavenumber ~= instrument.sigma_littrow;
wavenumberAxis = fullWavenumber(nonDC);
spectralCube = zeros(targetHeight, targetWidth, numel(wavenumberAxis));
for pixelIndex = 1:targetHeight * targetWidth
    [rowIndex, columnIndex] = ind2sub([targetHeight, targetWidth], pixelIndex);
    if pixelIndex == firstPixel
        spectrum = firstSpectrum;
    else
        [~, spectrum] = I_to_B( ...
            reshape(interferogramCube(rowIndex, columnIndex, :), 1, []), instrument);
    end
    spectralCube(rowIndex, columnIndex, :) = reshape(spectrum(nonDC), 1, 1, []);
end
fprintf('帧数：%d；目标帧：%d。\n', frameCount, targetFrameIndex);
fprintf('目标区域：行 %d 至 %d，列 %d 至 %d。\n', ...
    targetTopLeft(1), targetBottomRight(1), targetTopLeft(2), targetBottomRight(2));
fprintf('干涉立方体：%d×%d×%d；频谱立方体：%d×%d×%d。\n', ...
    size(interferogramCube, 1), size(interferogramCube, 2), size(interferogramCube, 3), ...
    size(spectralCube, 1), size(spectralCube, 2), size(spectralCube, 3));

%% 目标区域中间行的三维光谱
middleRowSpectra = reshape(spectralCube(firstRow, :, :), targetWidth, []).';
figure('Color', 'w', 'Name', '目标区域中间行光谱', 'NumberTitle', 'off');
surf(targetCols, wavenumberAxis, middleRowSpectra, 'EdgeColor', 'none');
xlabel('目标列'); ylabel('波数 / cm^{-1}'); zlabel('FFT 幅值');
title(sprintf('目标区域第 %d 行的非直流单边光谱', targetRows(firstRow)));
colorbar; view(40, 25); axis tight; grid on; rotate3d on;

%% 三维光谱立方体：顶面为目标图像参照
validSpectrum = spectralCube(isfinite(spectralCube));
maxSpectrum = max(validSpectrum);
if isempty(maxSpectrum) || maxSpectrum == 0
    maxSpectrum = 1;
end
targetDisplay = targetImage(targetRows, targetCols);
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
[rowGrid, spectralGrid] = meshgrid(targetRows, wavenumberAxis);
surface(targetCols(1) * ones(size(rowGrid)), rowGrid, spectralGrid, ...
    reshape(spectralCube(:, 1, :), targetHeight, [])', 'EdgeColor', 'none');
surface(targetCols(end) * ones(size(rowGrid)), rowGrid, spectralGrid, ...
    reshape(spectralCube(:, end, :), targetHeight, [])', 'EdgeColor', 'none');
[columnGrid, spectralGrid] = meshgrid(targetCols, wavenumberAxis);
surface(columnGrid, targetRows(1) * ones(size(columnGrid)), spectralGrid, ...
    reshape(spectralCube(1, :, :), targetWidth, [])', 'EdgeColor', 'none');
surface(columnGrid, targetRows(end) * ones(size(columnGrid)), spectralGrid, ...
    reshape(spectralCube(end, :, :), targetWidth, [])', 'EdgeColor', 'none');
[columnGrid, rowGrid] = meshgrid(targetCols, targetRows);
surface(columnGrid, rowGrid, wavenumberAxis(end) * ones(size(columnGrid)), ...
    repmat(targetDisplay, 1, 1, 3), 'EdgeColor', 'none');
hold off;
xlabel('目标列'); ylabel('目标行'); zlabel('波数 / cm^{-1}');
title({'梯度配准后的单边幅值谱立方体', '顶部为目标图像参照，不是光谱切片'});
clim([0, maxSpectrum]); colorbar; view(40, 25); axis tight;
pbaspect([1, 1, 1]); grid on; rotate3d on;