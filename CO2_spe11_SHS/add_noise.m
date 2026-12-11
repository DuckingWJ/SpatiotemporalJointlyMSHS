%% 独立加噪：先运行同目录的 shs_co2_demo.m
% 需要统计与机器学习工具箱中的泊松随机采样函数
clear; clc; close all;
base_dir = fileparts(mfilename('fullpath'));
S = load(fullfile(base_dir,'shs_co2_result.mat'),'B_sigma_fft1');
B_new = S.B_sigma_fft1;                   % 原来的两段拼接等于原矩阵
[m,n] = size(B_new);

%% 可修改参数
num_group = 1;                          % 分组数
num_noise = 1;                          % 每组噪声样本数
kt2 = 1;                                 % 按原代码最终赋值，固定为1
sigma_d = 31.2157;                        % 实际暗噪声标准差为此值除以4
use_saturation = false;                   % 启用时需要提供原来的饱和处理函数
saveDir1 = fullfile(base_dir,'含噪干涉图');
saveDir2 = fullfile(base_dir,'饱和后干涉图');
rng(2026);                               % 固定随机种子，便于复现
mkdir(saveDir1);
if use_saturation, mkdir(saveDir2); end

%% 按给定方法施加相位，并设置上下波动的基线
theta = linspace(-pi/4,pi/4,n);            % 各行使用相同相位
% 中心化幅值谱先还原频率顺序，再按给定相位方法逆变换并取实部
B_phase = ifftshift(kt2*B_new.*exp(1i*theta),2);
I_signal = fftshift(real(ifft(B_phase,[],2)),2);
Baseline = repmat(7000+400*sin(linspace(0,4*pi,n)),m,1);
% 必要时整体抬高基线，保证泊松均值至少为1，避免裁剪干涉信号
Baseline = Baseline+max(0,1-min(I_signal(:)+Baseline(:)));
I_phase = I_signal+Baseline;
% 取实部沿用给定方法，不保证任意相位下的频谱幅度严格保持

%% 生成独立的散粒噪声和暗噪声，保存前624列
if use_saturation
    assert(exist('saturation','file')==2,'请先提供原来的饱和处理函数。');
end
for i = 1:num_group
    for k = 1:num_noise
        I_shot = poissrnd(I_phase);
        darkNoise = (sigma_d/4)*randn(m,n);
        I_obs = double(I_shot)+darkNoise;
        filename = sprintf('pic_%d_%d.tif',i,k);
        write_tif(fullfile(saveDir1,filename),I_obs(:,1:624));
        if use_saturation
            I_sat = saturation(I_obs);
            write_tif(fullfile(saveDir2,filename),I_sat(:,1:624));
        end
    end
end
save(fullfile(base_dir,'noise_reference.mat'),'I_phase','Baseline', ...
    'theta','kt2','sigma_d');

%% 逐项对比最后一幅样本：左列为前后曲线，右列为差值
I_dark = I_phase+darkNoise;               % 单独加暗噪声，便于独立比较
signals = {double(I_shot),I_dark,I_obs};
names = {'散粒噪声','暗噪声','散粒噪声与暗噪声叠加'};
figure('Color','w','Position',[100,80,1100,800]);
for q = 1:3
    subplot(3,2,2*q-1);
    plot(I_phase(1,:),'k'); hold on; plot(signals{q}(1,:),'r'); grid on;
    xlabel('像元'); ylabel('模拟光子数'); legend('加噪前','加噪后');
    title([names{q},'：前后对比']);
    subplot(3,2,2*q);
    plot(signals{q}(1,:)-I_phase(1,:)); grid on;
    xlabel('像元'); ylabel('加噪后减加噪前'); title([names{q},'：噪声差值']);
end
exportgraphics(gcf,fullfile(base_dir,'noise_demo.png'),'Resolution',150);

%% 相位和波动基线也分别显示处理前后对比
I_no_phase = fftshift(real(ifft(ifftshift(kt2*B_new,2),[],2)),2);
figure('Color','w');
subplot(2,1,1); plot(I_no_phase(1,:)); hold on; plot(I_signal(1,:)); grid on;
xlabel('像元'); ylabel('模拟光子数'); legend('加相位前','加相位后'); title('相位扰动');
subplot(2,1,2); plot(I_signal(1,:)); hold on; plot(I_phase(1,:)); grid on;
xlabel('像元'); ylabel('模拟光子数'); legend('加基线前','加基线后'); title('波动基线');
exportgraphics(gcf,fullfile(base_dir,'phase_baseline_demo.png'),'Resolution',150);

%% 保存32位浮点灰度图，保留计数值，不归一化
function write_tif(filename,data)
    t = Tiff(filename,'w');
    tags.ImageLength = size(data,1);
    tags.ImageWidth = size(data,2);
    tags.SampleFormat = Tiff.SampleFormat.IEEEFP;
    tags.BitsPerSample = 32;
    tags.SamplesPerPixel = 1;
    tags.Photometric = Tiff.Photometric.MinIsBlack;
    tags.PlanarConfiguration = Tiff.PlanarConfiguration.Chunky;
    tags.Compression = Tiff.Compression.None;
    t.setTag(tags); t.write(single(data)); t.close();
end
