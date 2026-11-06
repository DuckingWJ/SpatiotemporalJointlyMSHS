% 1. 加载 mat 文件
data = load("D:\VSCodeData\MATLAB\仿真\RE_spline_20.mat");

% 2. 提取变量（这是一个 cell）
seq = data.RE_spline;

k = 1;

% 5. 创建新窗口并显示 8 个相邻矩阵
figure('Name', '矩阵序列展示', 'NumberTitle', 'off');

for i = 1:8
    currentFrame = k + (i - 1)*4;  % 计算当前要显示的帧号

    subplot(2, 4, i);       % 分成 2 行 4 列，共 8 格
    seq{currentFrame}
    imshow(seq{currentFrame}, []);  % 显示第 currentFrame 个矩阵
    title(['第 ', num2str(currentFrame), ' 帧']);
end

sgtitle(['起始帧号: ', num2str(k)]);  % 给整个图加一个大标题