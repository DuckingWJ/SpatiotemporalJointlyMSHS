function [registeredFrames, transforms, validMasks] = GradientRegister(frames, targetImage)
%% REGISTER_FRAMES_GRADIENT 使用一阶梯度法将多帧图像配准到目标图像
% frames：cell 数组，每个元素为一幅与目标图像同尺寸的灰度矩阵。
% targetImage：参考灰度图像。允许用 NaN 标记图像中的无效像元。
% registeredFrames：与输入 cell 同尺寸的配准结果；越界位置为 0。
% transforms：可选输出，每行是 [dx, dy, theta]，theta 单位为弧度。
% validMasks：可选输出，与帧对应的 cell；true 表示插值结果有效。
%
% 坐标原点取图像中心，x 为列、y 为行。参数定义为：
% frame(x,y) 约等于 target(R(theta)*[x;y] + [dx;dy])。
% 因此在参考网格上使用该变换的逆映射采样 frame 完成配准。
% 正旋转从列正方向转向行正方向（图像坐标中为顺时针）。
%
% 本方法采用一次泰勒线性化，要求两图已大致对齐、位移和旋转较小；
% 对于多帧推扫，需先消除帧间已知的大尺度推扫位移。
% 用于估计的有效区域应具有二维纹理，否则位移和旋转不可辨识。

if ~iscell(frames) || isempty(frames)
    error('register_frames_gradient:InvalidFrames', 'frames 必须是非空的图像 cell 数组。');
end
if ~(isnumeric(targetImage) || islogical(targetImage)) || ~isreal(targetImage) || ...
        ~ismatrix(targetImage) || any(isinf(targetImage(:))) || ...
        size(targetImage, 1) < 3 || size(targetImage, 2) < 3
    error('register_frames_gradient:InvalidTarget', ...
        '目标图像必须为至少 3×3 的实数二维矩阵，允许 NaN 表示无效像元。');
end

targetImage = double(targetImage);
[height, width] = size(targetImage);
[columns, rows] = meshgrid(1:width, 1:height);
centerColumn = (width + 1) / 2;
centerRow = (height + 1) / 2;
centeredX = columns - centerColumn;
centeredY = rows - centerRow;

% 以参考图像计算梯度：第一个输出沿列，第二个输出沿行。
[gradientX, gradientY] = gradient(targetImage);
validReference = isfinite(targetImage) & isfinite(gradientX) & isfinite(gradientY);
validReference([1, end], :) = false;
validReference(:, [1, end]) = false;

registeredFrames = cell(size(frames));
validMasks = cell(size(frames));
transforms = zeros(numel(frames), 3);
for frameIndex = 1:numel(frames)
    frame = frames{frameIndex};
    if ~(isnumeric(frame) || islogical(frame)) || ~isreal(frame) || ...
            ~isequal(size(frame), [height, width]) || any(isinf(frame(:)))
        error('register_frames_gradient:InvalidFrame', ...
            '第 %d 帧必须是与目标图像同尺寸的实数二维矩阵。', frameIndex);
    end
    frame = double(frame);
    valid = validReference & isfinite(frame);
    if nnz(valid) < 3
        error('register_frames_gradient:InsufficientData', ...
            '第 %d 帧没有足够的有效像元用于估计。', frameIndex);
    end

    % 对应泰勒展开：I2-I1 ≈ Ix*dx + Iy*dy + (-y*Ix+x*Iy)*theta。
    rotationGradient = -centeredY .* gradientX + centeredX .* gradientY;
    design = [gradientX(valid), gradientY(valid), rotationGradient(valid)];
    difference = frame(valid) - targetImage(valid);
    columnNorms = sqrt(sum(design.^2, 1));
    if any(columnNorms == 0)
        error('register_frames_gradient:InsufficientTexture', ...
            '第 %d 帧参考区域的梯度不足，无法估计平移和旋转。', frameIndex);
    end
    scaledDesign = design ./ columnNorms;
    if rcond(scaledDesign' * scaledDesign) < 1e-10
        error('register_frames_gradient:InsufficientTexture', ...
            '第 %d 帧参考区域纹理不足，平移和旋转无法稳定区分。', frameIndex);
    end
    parameters = (scaledDesign \ difference) ./ columnNorms.';
    transforms(frameIndex, :) = parameters.';

    % 目标坐标经逆变换映射到待配准帧坐标，再进行双线性插值。
    cosine = cos(parameters(3));
    sine = sin(parameters(3));
    shiftedX = centeredX - parameters(1);
    shiftedY = centeredY - parameters(2);
    sourceColumns = cosine * shiftedX + sine * shiftedY + centerColumn;
    sourceRows = -sine * shiftedX + cosine * shiftedY + centerRow;
    inBounds = sourceColumns >= 1 & sourceColumns <= width & ...
        sourceRows >= 1 & sourceRows <= height;
    registeredFrames{frameIndex} = interp2(frame, sourceColumns, sourceRows, 'linear', 0);
    validMasks{frameIndex} = inBounds & isfinite(registeredFrames{frameIndex});
end
end