function transform = GradientRegister(frame, targetImage)
%% REGISTER_FRAMES_GRADIENT 使用一阶梯度法估计两幅图像的配准矩阵
% frame：与目标图像同尺寸的灰度矩阵，也接受单元素 cell。
% targetImage：参考灰度图像。允许用 NaN 标记图像中的无效像元。
% transform：3×3 齐次矩阵，将 frame 的 [列; 行; 1] 坐标映射到目标坐标。
%
% 坐标原点取图像中心，x 为列、y 为行。参数定义为：
% frame(x,y) 约等于 target(R(theta)*[x;y] + [dx;dy])。
% 因此在参考网格上使用该变换的逆映射采样 frame 完成配准。
% 正旋转从列正方向转向行正方向（图像坐标中为顺时针）。
%
% 本方法采用一次泰勒线性化，要求两图已大致对齐、位移和旋转较小；
% 对于多帧推扫，需先消除帧间已知的大尺度推扫位移。
% 用于估计的有效区域应具有二维纹理，否则位移和旋转不可辨识。

if iscell(frame)
    if numel(frame) ~= 1
        error('register_frames_gradient:InvalidFrames', '每次只能配准一幅图像。');
    end
    frame = frame{1};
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

if ~(isnumeric(frame) || islogical(frame)) || ~isreal(frame) || ...
        ~isequal(size(frame), [height, width]) || any(isinf(frame(:)))
    error('register_frames_gradient:InvalidFrame', ...
        '待配准图像必须是与目标图像同尺寸的实数二维矩阵。');
end
frame = double(frame);
valid = validReference & isfinite(frame);
if nnz(valid) < 3
    error('register_frames_gradient:InsufficientData', ...
        '待配准图像没有足够的有效像元用于估计。');
end

% 对应泰勒展开：I2-I1 ≈ Ix*dx + Iy*dy + (-y*Ix+x*Iy)*theta。
rotationGradient = -centeredY .* gradientX + centeredX .* gradientY;
design = [gradientX(valid), gradientY(valid), rotationGradient(valid)];
difference = frame(valid) - targetImage(valid);
columnNorms = sqrt(sum(design.^2, 1));
if any(columnNorms == 0)
    error('register_frames_gradient:InsufficientTexture', ...
        '参考区域的梯度不足，无法估计平移和旋转。');
end
scaledDesign = design ./ columnNorms;
if rcond(scaledDesign' * scaledDesign) < 1e-10
    error('register_frames_gradient:InsufficientTexture', ...
        '参考区域纹理不足，平移和旋转无法稳定区分。');
end
parameters = (scaledDesign \ difference) ./ columnNorms.';
cosine = cos(parameters(3));
sine = sin(parameters(3));
rotation = [cosine, -sine; sine, cosine];
center = [centerColumn; centerRow];
transform = [rotation, center + parameters(1:2) - rotation * center; 0, 0, 1];
end