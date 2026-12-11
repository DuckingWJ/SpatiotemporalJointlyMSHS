function [imageOut, info] = ApplyPushbroomError(imageIn, errParams, varargin)
%% ========================================================================
%  ApplyPushbroomError —— 按论文式(2-32)对灰度图像施加推扫误差（平移＋旋转）
%
%  论文依据：《时空联合调制空间外差干涉成像光谱技术仿真与实验研究》
%            2.3.3.1 节「推扫图像配准」，式(2-32)：
%
%      [x']   [ cosθ  -sinθ ] [x]   [Δx]
%      [y'] = [ sinθ   cosθ ] [y] + [Δy]                          (2-32)
%
%  坐标约定（与论文图 2.13 中两轴箭头方向一致）：
%      x  —— 光谱维，沿图像【列】方向，列号增大为 +x
%      y  —— 空间维，沿图像【行】方向，行号增大为 +y
%      Δx、Δy —— 待测目标实际成像位置相对理想位置的偏移，单位：像元，
%                可正可负；正值表示实际像相对理想像向 +x / +y 方向偏移
%      θ      —— 相对旋转角，单位：度，正方向与式(2-32)中
%                [cosθ -sinθ; sinθ cosθ] 的旋向一致（+x 轴转向 +y 轴，
%                在 y 轴向下的图像坐标中表现为顺时针）
%
%  用法示例：
%      J = ApplyPushbroomError(I, struct('deltaX', 0.3, 'deltaY', -0.2, 'theta', 0.05));
%      J = ApplyPushbroomError(I, [0.3, -0.2]);           % 只加平移
%      J = ApplyPushbroomError(I, [0.3, -0.2, 0.05]);     % 平移＋旋转
%      J = ApplyPushbroomError(I, [0.3 -0.2 0.05;          % N×3：每行一帧
%                                  0.1  0.4 0.00]);        % 输出 H×W×N
%
%  输入：
%      imageIn   —— 灰度图像矩阵（H×W，数值型；uint8/uint16 会先转 double）
%      errParams —— 误差参数，支持三种写法：
%                   ① 结构体：字段 deltaX、deltaY、theta（字段名大小写不敏感；
%                      theta 可省略默认为 0；也可用 dx、dy 作别名）
%                   ② 1×2 或 1×3 数值向量 [Δx, Δy, (θ)]
%                   ③ N×2 或 N×3 数值矩阵，每行对应一帧的误差
%      varargin  —— 可选名值对：
%         'Interpolation' : 'bilinear'（默认，与论文 3.2 节式(3-2)一致）
%                           | 'nearest' | 'bicubic'
%         'Boundary'      : 'zero'（默认，越界置填充值）| 'replicate'（复制边缘）
%                           | 'nan'
%         'FillValue'     : 越界像元填充值，仅 Boundary='zero' 时有效，默认 0
%         'Pivot'         : 旋转中心，'center'（默认，图像几何中心）
%                           | 'origin'（严格按式(2-32)绕坐标原点，即首个像元中心）
%
%  输出：
%      imageOut  —— double 矩阵，H×W（一组误差）或 H×W×N（多组误差）
%      info      —— 可选第二个输出，结构体：
%                   .deltaX / .deltaY / .thetaDeg / .pivot
%                   .rot(:,:,k)     2×2 旋转矩阵 R
%                   .affine(:,:,k)  2×3 精确仿射矩阵 [R, c + t - R*c]，
%                                   满足 p_out = R*p_src + offset
%                   （Pivot='origin' 时 .affine 即式(2-32)的 [R t]）
%
%  实现说明：
%   1. 式(2-32)是「源 → 目标」的正向映射，逐像素正向套用会让输出出现空洞，
%      因此实际按【逆映射＋插值】实现：
%         p_src = R' * (p_out - c - t) + c,   R = [cosθ -sinθ; sinθ cosθ]
%      由输出像元坐标反解源坐标后取样，保证每个输出像元都有值。
%   2. 与 juzhen.m 的 3×3 双轴插值核不是同一实现：核方法受 |Δ|<1 像元
%      约束（否则出现负权重），本函数做整幅重采样，Δx、Δy 不限亚像元。
%   3. 旋转会把四角内容转出视场，越界像元按 'Boundary' 处理（默认置 0）。
%   4. 输出统一为 double；需要 uint8/uint16 请自行 cast，并注意饱和截断。
%% ---------------- 0. 无参调用：自检演示 ----------------
if nargin == 0
    imageOut = [];
    info = struct();
    localDemo();
    return
end

%% ---------------- 1. 输入图像校验 ----------------
if ~(isnumeric(imageIn) || islogical(imageIn)) || ~isreal(imageIn)
    error('ApplyPushbroomError:InvalidImage', '输入图像必须是实数数值矩阵。');
end
sz = size(imageIn);
if ndims(imageIn) > 2 && sz(3) ~= 1
    error('ApplyPushbroomError:NotGrayscale', ...
        '输入必须是灰度图像（H×W 二维矩阵），当前维度为 %s，不接受真彩色或多波段。', ...
        mat2str(sz));
end
if sz(1) < 2 || sz(2) < 2
    error('ApplyPushbroomError:ImageTooSmall', '图像尺寸至少为 2×2 像元。');
end
imageIn = double(imageIn);
if any(~isfinite(imageIn(:)))
    error('ApplyPushbroomError:NonFiniteImage', '图像中含 NaN 或 Inf，无法施加推扫误差。');
end
[H, W] = size(imageIn);

%% ---------------- 2. 可选参数解析 ----------------
opt = struct('Interpolation', 'bilinear', 'Boundary', 'zero', ...
    'FillValue', 0, 'Pivot', 'center');

if mod(numel(varargin), 2) ~= 0
    error('ApplyPushbroomError:BadOptions', '可选参数必须以「名称, 值」成对给出。');
end
knownOpt = fieldnames(opt);
for k = 1:2:numel(varargin)
    name = varargin{k};
    if ~(ischar(name) || (isstring(name) && isscalar(name)))
        error('ApplyPushbroomError:BadOptionName', '可选参数名称必须是字符向量或字符串标量。');
    end
    idx = find(strcmpi(knownOpt, char(name)), 1);
    if isempty(idx)
        error('ApplyPushbroomError:UnknownOption', ...
            '未知的可选参数 "%s"；可用参数为：%s。', ...
            char(name), strjoin(knownOpt', ', '));
    end
    opt.(knownOpt{idx}) = varargin{k + 1};
end

opt.Interpolation = validatestring(opt.Interpolation, ...
    {'bilinear', 'nearest', 'bicubic'}, mfilename, 'Interpolation');
opt.Boundary = validatestring(opt.Boundary, ...
    {'zero', 'replicate', 'nan'}, mfilename, 'Boundary');
opt.Pivot = validatestring(opt.Pivot, ...
    {'center', 'origin'}, mfilename, 'Pivot');
if ~isnumeric(opt.FillValue) || ~isscalar(opt.FillValue) || ...
        ~isreal(opt.FillValue) || ~isfinite(opt.FillValue)
    error('ApplyPushbroomError:BadFillValue', 'FillValue 必须为有限实数标量。');
end

%% ---------------- 3. 误差参数标准化 ----------------
[dx, dy, thetaDeg] = localParseErrorParams(errParams);
nFrame = numel(dx);
thetaRad = thetaDeg * pi / 180;

%% ---------------- 4. 旋转中心与插值方式 ----------------
switch opt.Pivot
    case 'center'
        pivot = [(W + 1) / 2; (H + 1) / 2];   % 图像几何中心（1-based 连续坐标）
    case 'origin'
        pivot = [1; 1];                        % 式(2-32)的坐标原点＝首个像元中心
end

switch opt.Interpolation
    case 'bilinear'
        method = 'linear';
    case 'nearest'
        method = 'nearest';
    case 'bicubic'
        method = 'cubic';
end
if strcmp(method, 'cubic') && (H < 4 || W < 4)
    warning('ApplyPushbroomError:CubicFallback', ...
        '图像小于 4×4，双三次插值不可用，已改用双线性插值。');
    method = 'linear';
end

%% ---------------- 5. 逐组误差做逆映射重采样 ----------------
[Xo, Yo] = meshgrid(1:W, 1:H);   % 输出像元的列坐标 Xo、行坐标 Yo
frameStack = cell(1, nFrame);

for k = 1:nFrame
    ct = cos(thetaRad(k));
    st = sin(thetaRad(k));

    % ---- 输出坐标 → 源坐标（R' * (p_out - c - t) + c）----
    u = Xo - pivot(1) - dx(k);
    v = Yo - pivot(2) - dy(k);
    xs = ct * u + st * v + pivot(1);
    ys = -st * u + ct * v + pivot(2);

    % ---- 越界判定（旋转／平移把内容移出视场）----
    outside = (xs < 1) | (xs > W) | (ys < 1) | (ys > H);

    % ---- 先钳位到有效域再插值，避免 interp2 返回 NaN ----
    xq = min(max(xs, 1), W);
    yq = min(max(ys, 1), H);
    frame = interp2(imageIn, xq, yq, method);

    % ---- 按边界策略处理越界像元 ----
    switch opt.Boundary
        case 'zero'
            frame(outside) = opt.FillValue;
        case 'replicate'
            % 钳位取样即等价于复制最近边缘像元，无需额外处理
        case 'nan'
            frame(outside) = NaN;
    end

    frameStack{k} = frame;
end

%% ---------------- 6. 输出 ----------------
if nFrame == 1
    imageOut = frameStack{1};
else
    imageOut = cat(3, frameStack{:});
end

if nargout > 1
    info = struct();
    info.deltaX = dx;
    info.deltaY = dy;
    info.thetaDeg = thetaDeg;
    info.pivot = pivot;
    info.rot = zeros(2, 2, nFrame);
    info.affine = zeros(2, 3, nFrame);
    for k = 1:nFrame
        R = [cos(thetaRad(k)), -sin(thetaRad(k)); ...
             sin(thetaRad(k)),  cos(thetaRad(k))];
        t = [dx(k); dy(k)];
        % 含旋转中心时 p_out = R*p_src + (c + t - R*c)，等价于绕 c 旋转再平移
        info.rot(:, :, k) = R;
        info.affine(:, :, k) = [R, pivot + t - R * pivot];
    end
end
end

%% ========================================================================
%  局部函数
%% ========================================================================
function [dx, dy, thetaDeg] = localParseErrorParams(errParams)
% 把结构体 / 向量 / N×k 矩阵统一成等长的列向量 (Δx, Δy, θ°)。

dx = [];
dy = [];
thetaDeg = [];

if isstruct(errParams)
    if ~isscalar(errParams)
        error('ApplyPushbroomError:BadParams', ...
            '误差参数为结构体时必须是标量；多帧误差请改用 N×3 矩阵。');
    end
    dx = localGetFieldCI(errParams, {'deltaX', 'dx'});
    dy = localGetFieldCI(errParams, {'deltaY', 'dy'});
    thetaDeg = localGetFieldCI(errParams, {'theta', 'thetaDeg', 'rot'});
    if isempty(dx) || isempty(dy)
        error('ApplyPushbroomError:MissingDelta', ...
            '误差参数结构体必须包含 deltaX 与 deltaY 字段（theta 可省略）。');
    end
    if isempty(thetaDeg)
        thetaDeg = zeros(size(dx));
    end
elseif isnumeric(errParams) && isreal(errParams) && all(isfinite(errParams(:)))
    if isvector(errParams)
        v = errParams(:).';
        switch numel(v)
            case 2
                dx = v(1); dy = v(2); thetaDeg = 0;
            case 3
                dx = v(1); dy = v(2); thetaDeg = v(3);
            otherwise
                error('ApplyPushbroomError:BadParams', ...
                    '误差向量长度必须为 2（[Δx, Δy]）或 3（[Δx, Δy, θ]）。');
        end
    elseif size(errParams, 2) == 2 || size(errParams, 2) == 3
        dx = errParams(:, 1);
        dy = errParams(:, 2);
        if size(errParams, 2) == 3
            thetaDeg = errParams(:, 3);
        else
            thetaDeg = zeros(size(dx));
        end
    else
        error('ApplyPushbroomError:BadParams', ...
            '误差矩阵须为 N×2 或 N×3（每行一帧：Δx, Δy, (θ)）。');
    end
else
    error('ApplyPushbroomError:BadParams', ...
        '误差参数必须是结构体、数值向量或数值矩阵，且不含 NaN/Inf。');
end

dx = double(dx(:));
dy = double(dy(:));
thetaDeg = double(thetaDeg(:));

if isempty(dx)
    error('ApplyPushbroomError:NoError', '误差参数为空，至少需要提供一组 (Δx, Δy)。');
end
if numel(dy) ~= numel(dx) || numel(thetaDeg) ~= numel(dx)
    error('ApplyPushbroomError:LengthMismatch', ...
        'Δx（%d 个）、Δy（%d 个）、θ（%d 个）的数量必须一致。', ...
        numel(dx), numel(dy), numel(thetaDeg));
end
if any(~isfinite([dx; dy; thetaDeg]))
    error('ApplyPushbroomError:NonFiniteParams', '误差参数中含 NaN 或 Inf。');
end
end

function v = localGetFieldCI(s, names)
% 大小写不敏感地取结构体字段，找不到返回 []。
v = [];
f = fieldnames(s);
for i = 1:numel(f)
    if any(strcmpi(f{i}, names))
        v = s.(f{i});
        return
    end
end
end

function localDemo()
% 无参调用时的自检：合成条纹＋方块标记，对比无旋转与有旋转两种情形。
n = 256;
[xx, yy] = meshgrid(1:n, 1:n);
I = 0.15 + 0.35 * (1 + cos(2 * pi * (xx + 0.7 * yy) / 18));
I(96:160, 96:160) = 0.9;              % 方块标记，便于肉眼判断平移方向

J1 = ApplyPushbroomError(I, struct('deltaX', 2.4, 'deltaY', -1.6));
J2 = ApplyPushbroomError(I, [2.4, -1.6, 1.5]);

figure('Name', 'ApplyPushbroomError 自检', 'Color', 'w');
subplot(1, 3, 1);
imagesc(I); axis image off; colormap(gray); title('原始图像');
subplot(1, 3, 2);
imagesc(J1); axis image off; title('\DeltaX=2.4, \DeltaY=-1.6');
subplot(1, 3, 3);
imagesc(J2); axis image off; title('\DeltaX=2.4, \DeltaY=-1.6, \theta=1.5°');
end