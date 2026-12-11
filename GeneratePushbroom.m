function frames = GeneratePushbroom(image, startPosition, frameSize)
% 从灰度图像按固定步长生成推扫帧，并在项目 data 目录缓存结果。
% startPosition=[首帧左上角行,列]，frameSize=[帧高,帧宽]。
% 每帧向左移动一列，帧数为 2*帧宽-1；返回 1×帧数 cell。
% 只按起始坐标、帧尺寸及图像类型组成的文件名判断缓存，不比较图像内容。
if ~(isnumeric(image) || islogical(image)) || ~isreal(image) || ...
        ~ismatrix(image) || isempty(image) || issparse(image) || ...
        any(~isfinite(image(:)))
    error('GeneratePushbroom:InvalidImage', '输入必须为有限实数二维灰度矩阵。');
end
if ~isnumeric(startPosition) || ~isreal(startPosition) || ...
        numel(startPosition) ~= 2 || any(~isfinite(startPosition(:))) || ...
        any(startPosition(:) < 1) || any(startPosition(:) ~= fix(startPosition(:))) || ...
        ~isnumeric(frameSize) || ~isreal(frameSize) || numel(frameSize) ~= 2 || ...
        any(~isfinite(frameSize(:))) || any(frameSize(:) < 1) || ...
        any(frameSize(:) ~= fix(frameSize(:)))
    error('GeneratePushbroom:InvalidParameters', ...
        '起始坐标和帧尺寸必须为两个正整数，顺序分别为 [行,列] 和 [高,宽]。');
end

%%
startPosition = double(startPosition(:).');
frameSize = double(frameSize(:).');
frameCount = 2 * frameSize(2) - 1;
firstRow = startPosition(1);
lastRow = firstRow + frameSize(1) - 1;
firstColumn = startPosition(2) - frameCount + 1;
lastColumn = startPosition(2) + frameSize(2) - 1;
if firstColumn < 1 || lastRow > size(image, 1) || lastColumn > size(image, 2)
    error('GeneratePushbroom:CropOutOfBounds', ...
        '推扫范围行 [%d,%d]、列 [%d,%d] 超出输入图像 %d×%d。', ...
        firstRow, lastRow, firstColumn, lastColumn, size(image, 1), size(image, 2));
end

%%
dataDir = fullfile(fileparts(mfilename('fullpath')), 'data');
cacheName = sprintf('pushbroom_r%d_c%d_h%d_w%d.mat', ...
    firstRow, startPosition(2), frameSize(1), frameSize(2));
cacheFile = fullfile(dataDir, cacheName);
if isfile(cacheFile)
    cached = load(cacheFile, 'frames');
    frames = cached.frames;
    fprintf('已加载推扫帧缓存：%s\n', cacheFile);
    return;
end

frames = cell(1, frameCount);
for frameIndex = 1:frameCount
    col = startPosition(2) - frameIndex + 1;
    frames{frameIndex} = image(firstRow:lastRow, col:col + frameSize(2) - 1);
end
save(cacheFile, 'frames', '-v7.3');
fprintf('已保存推扫帧缓存：%s\n', cacheFile);
end