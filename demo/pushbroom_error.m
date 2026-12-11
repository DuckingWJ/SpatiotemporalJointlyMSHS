%% 推扫误差演示：比较原始图像和施加误差后的图像
demoDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(demoDir);
addpath(projectDir);

data = load(fullfile(projectDir, 'data', 'RE_spline_20.mat'), 'RE_spline_20');
originalImage = double(data.RE_spline_20);

% 为便于观察，使用比实际亚像素误差更大的演示参数。
errorParams = struct('deltaX', 35, 'deltaY', -20, 'theta', 2);
distortedImage = ApplyPushbroomError(originalImage, errorParams);

% 使用相同的灰度范围，以便直接比较两幅图像。
displayRange = [min(originalImage(:)), max(originalImage(:))];
figure('Color', 'w', 'Name', '推扫误差前后对比', 'NumberTitle', 'off');
subplot(1, 2, 1);
imagesc(originalImage, displayRange); axis image off;
colormap(gca, gray(256)); colorbar;
title('原始图像');

subplot(1, 2, 2);
imagesc(distortedImage, displayRange); axis image off;
colormap(gca, gray(256)); colorbar;
title(sprintf('施加误差：Δx=%g 像素，Δy=%g 像素，θ=%g°', ...
    errorParams.deltaX, errorParams.deltaY, errorParams.theta));