%% 时空联合调制：推扫采样、已知位移配准和光谱复原
% 可在运行前设置 pushbroomSceneIndex、pushbroomFrameWidth 和
% pushbroomFrameHeight，默认使用 RE_spline{5} 和完整探测器尺寸。
% 每帧向左移动一列；中间帧对应需要复原的目标区域。

codeDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(codeDir);
dataDir = fullfile(projectDir, 'data');
addpath(projectDir, codeDir);
instrument = SHSInstrument();
if ~exist('pushbroomSceneIndex', 'var') || isempty(pushbroomSceneIndex)
	pushbroomSceneIndex = 5;
end
if ~exist('pushbroomFrameWidth', 'var') || isempty(pushbroomFrameWidth)
	pushbroomFrameWidth = instrument.width;
end
if ~exist('pushbroomFrameHeight', 'var') || isempty(pushbroomFrameHeight)
	pushbroomFrameHeight = instrument.height;
end
frameWidth = pushbroomFrameWidth;
frameHeight = pushbroomFrameHeight;
if ~isscalar(frameWidth) || ~isscalar(frameHeight) || ...
		~isfinite(frameWidth) || ~isfinite(frameHeight) || ...
		frameWidth ~= fix(frameWidth) || frameHeight ~= fix(frameHeight) || ...
		frameWidth < 2 || frameWidth > instrument.width || ...
		frameHeight < 1 || frameHeight > instrument.height
	error('main:InvalidFrameSize', '帧尺寸必须为正整数，且不超过探测器尺寸。');
end

%% 加载场景和光谱，生成二维干涉图
sceneData = load(fullfile(dataDir, 'RE_spline.mat'), 'RE_spline');
if ~isfield(sceneData, 'RE_spline') || ~iscell(sceneData.RE_spline) || ...
		~isscalar(pushbroomSceneIndex) || ~isfinite(pushbroomSceneIndex) || ...
		pushbroomSceneIndex ~= fix(pushbroomSceneIndex) || ...
		pushbroomSceneIndex < 1 || pushbroomSceneIndex > numel(sceneData.RE_spline)
	error('main:InvalidScene', 'RE_spline 数据或选择的场景索引无效。');
end
scene = sceneData.RE_spline{pushbroomSceneIndex};
clear sceneData;
if ~ismatrix(scene) || ~isnumeric(scene) || ~isreal(scene) || any(~isfinite(scene(:)))
	error('main:InvalidScene', '选定的场景必须为有限实数二维灰度矩阵。');
end
spectralData = load(fullfile(dataDir, 'spe11.mat'), 'sigma', 'spe11');
if ~isfield(spectralData, 'sigma') || ~isfield(spectralData, 'spe11')
	error('main:MissingSpectrum', 'spe11.mat 必须包含 sigma 和 spe11。');
end
detectorIntensity = B_to_I(spectralData.sigma, spectralData.spe11, instrument);
interferogram = repmat(detectorIntensity(1:frameWidth), frameHeight, 1);

%% 推扫裁剪并生成时空联合调制图像
frameCount = 2 * frameWidth - 1;
targetFrameIndex = frameWidth;
step = [0, -1];
coverageWidth = frameWidth + frameCount - 1;
[sceneHeight, sceneWidth] = size(scene);
if sceneHeight < frameHeight || sceneWidth < coverageWidth
	error('main:SceneTooSmall', ...
		'场景为 %d×%d，至少需要 %d×%d 才能覆盖完整目标区域。', ...
		sceneHeight, sceneWidth, frameHeight, coverageWidth);
end
startRow = floor((sceneHeight - frameHeight) / 2) + 1;
coverageLeft = floor((sceneWidth - coverageWidth) / 2) + 1;
startColumn = coverageLeft + frameCount - 1;
frames = GeneratePushbroom(scene, [startRow, startColumn], ...
	[frameHeight, frameWidth]);
targetScene = double(frames{targetFrameIndex});
for frameIndex = 1:frameCount
	frames{frameIndex} = double(frames{frameIndex}) .* interferogram;
end

%% 按已知位移配准并提取每个目标像元的干涉序列
% 目标列 r 的探测器列 j 对应帧 k = targetFrameIndex + j - r。
interferogramCube = zeros(frameHeight, frameWidth, frameWidth);
for frameIndex = 1:frameCount
	shift = (frameIndex - targetFrameIndex) * step(2);
	targetColumns = max(1, 1 + shift):min(frameWidth, frameWidth + shift);
	detectorColumns = targetColumns - shift;
	for columnIndex = 1:numel(targetColumns)
		interferogramCube(:, targetColumns(columnIndex), detectorColumns(columnIndex)) = ...
			frames{frameIndex}(:, detectorColumns(columnIndex));
	end
end

%% 调用 I_to_B 逐像元复原单边幅值谱，并排除直流点
[fullWavenumberAxis, firstSpectrum] = I_to_B(reshape(interferogramCube(1, 1, :), 1, []), instrument);
nonDC = fullWavenumberAxis ~= instrument.sigma_littrow;
wavenumberAxis = fullWavenumberAxis(nonDC);
firstSpectrum = firstSpectrum(nonDC);
spectralCube = zeros(frameHeight, frameWidth, numel(wavenumberAxis));
spectralCube(1, 1, :) = reshape(firstSpectrum, 1, 1, []);
for rowIndex = 1:frameHeight
	for columnIndex = 1:frameWidth
		if rowIndex == 1 && columnIndex == 1
			continue;
		end
		[~, spectrum] = I_to_B( ...
			reshape(interferogramCube(rowIndex, columnIndex, :), 1, []), instrument);
		spectralCube(rowIndex, columnIndex, :) = reshape(spectrum(nonDC), 1, 1, []);
	end
end
fprintf('推扫帧数：%d；目标帧：%d；目标场景行：%d 到 %d，列：%d 到 %d。\n', ...
	frameCount, targetFrameIndex, startRow, startRow + frameHeight - 1, ...
	startColumn + (targetFrameIndex - 1) * step(2), ...
	startColumn + (targetFrameIndex - 1) * step(2) + frameWidth - 1);
fprintf('干涉立方体：%d×%d×%d；单边谱立方体：%d×%d×%d。\n', ...
	size(interferogramCube, 1), size(interferogramCube, 2), size(interferogramCube, 3), ...
	size(spectralCube, 1), size(spectralCube, 2), size(spectralCube, 3));

%% 显示目标图、干涉序列及复原频谱
centerRow = ceil(frameHeight / 2);
centerColumn = ceil(frameWidth / 2);
meanSpectrum = reshape(mean(mean(spectralCube, 1), 2), 1, []);
[~, peakBin] = max(meanSpectrum);
figure('Color', 'w', 'Name', '推扫配准与光谱复原', 'NumberTitle', 'off');
subplot(2, 2, 1);
imagesc(targetScene); axis image; colormap(gca, gray(256)); colorbar;
title('中间帧目标场景'); xlabel('目标列'); ylabel('目标行');
subplot(2, 2, 2);
plot(instrument.x(1:frameWidth), reshape(interferogramCube(centerRow, centerColumn, :), 1, []));
title('中心目标像元的干涉序列'); xlabel('探测器位置 / cm'); ylabel('模拟光强'); grid on;
subplot(2, 2, 3);
imagesc(spectralCube(:, :, peakBin)); axis image; colorbar;
title(sprintf('平均谱峰空间切片：%.4f cm^{-1}', wavenumberAxis(peakBin)));
xlabel('目标列'); ylabel('目标行');
subplot(2, 2, 4);
plot(wavenumberAxis, reshape(spectralCube(centerRow, centerColumn, :), 1, []));
title('中心目标像元的单边幅值谱'); xlabel('波数 / cm^{-1}'); ylabel('幅值'); grid on;

%% 目标场景作为空间参照，侧面显示复原频谱
cubeMaximum = max(spectralCube, [], 'all');
if cubeMaximum == 0
	warning('main:ZeroSpectrum', '复原频谱全为零，请检查输入光谱和目标区域。');
	cubeMaximum = 1;
end
displayCube = spectralCube;
sceneMin = min(targetScene(:));
sceneRange = max(targetScene(:)) - sceneMin;
if sceneRange > 0
	sceneDisplay = (targetScene - sceneMin) / sceneRange;
else
	sceneDisplay = zeros(size(targetScene));
end
cubeRows = 1:frameHeight;
cubeColumns = 1:frameWidth;
cubeWavenumbers = wavenumberAxis;
if frameHeight == 1
	cubeRows = [0.5, 1.5];
	displayCube = repmat(displayCube, 2, 1, 1);
	sceneDisplay = repmat(sceneDisplay, 2, 1);
end
if numel(cubeWavenumbers) == 1
	cubeWavenumbers = cubeWavenumbers + [-0.5, 0.5];
	displayCube = repmat(displayCube, 1, 1, 2);
end
figure('Color', 'w', 'Name', '目标场景与光谱立方体', 'NumberTitle', 'off');
hold on;
[rowGrid, wavenumberGrid] = meshgrid(cubeRows, cubeWavenumbers);
surface(ones(size(rowGrid)), rowGrid, wavenumberGrid, ...
	reshape(displayCube(:, 1, :), numel(cubeRows), numel(cubeWavenumbers))', 'EdgeColor', 'none');
surface(frameWidth * ones(size(rowGrid)), rowGrid, wavenumberGrid, ...
	reshape(displayCube(:, end, :), numel(cubeRows), numel(cubeWavenumbers))', 'EdgeColor', 'none');
[columnGrid, wavenumberGrid] = meshgrid(cubeColumns, cubeWavenumbers);
surface(columnGrid, cubeRows(1) * ones(size(columnGrid)), wavenumberGrid, ...
	reshape(displayCube(1, :, :), numel(cubeColumns), numel(cubeWavenumbers))', 'EdgeColor', 'none');
surface(columnGrid, cubeRows(end) * ones(size(columnGrid)), wavenumberGrid, ...
	reshape(displayCube(end, :, :), numel(cubeColumns), numel(cubeWavenumbers))', 'EdgeColor', 'none');
[columnGrid, rowGrid] = meshgrid(cubeColumns, cubeRows);
surface(columnGrid, rowGrid, cubeWavenumbers(end) * ones(size(columnGrid)), ...
	repmat(sceneDisplay, 1, 1, 3), 'EdgeColor', 'none');
hold off;
xlabel('目标列'); ylabel('目标行'); zlabel('波数 / cm^{-1}');
title({'复原的单边幅值谱立方体', '顶部为目标场景参照图，不是光谱切片'});
clim([0, cubeMaximum]); colorbar; view(40, 25); axis tight; pbaspect([1, 1, 1]); grid on; rotate3d on;