%% 光谱强度，波数转探测器光强
clear; clc; close all;
base_dir = fileparts(mfilename('fullpath'));
project_dir = fileparts(base_dir);
addpath(project_dir);
S = load(fullfile(project_dir,'data','spe11.mat'));

%% 仪器
instrument = SHSInstrument();

%% 探测器光强
sigma = S.sigma(:).';% 波数
B = S.spe11(:).';% 光子数

I = B_to_I(sigma, B, instrument);
I = repmat(I,instrument.height,1);

%% 光谱复原：每行相同，取第一行计算单边幅值谱
[recoveredSigma, recoveredB] = I_to_B(I(1,:), instrument);

%% 结果显示

figure('Color','w');
subplot(3,1,1); plot(sigma,B); grid on;
xlabel('波数(cm^{-1})'); ylabel('模拟光子数'); title('输入二氧化碳光谱');
subplot(3,1,2); plot(instrument.x,I(1,:)); grid on;
xlabel('探测器位置(cm)'); ylabel('模拟光子数'); title('无噪声干涉图');
subplot(3,1,3); plot(recoveredSigma,recoveredB); grid on;
xlabel('波数(cm^{-1})'); ylabel('FFT 幅值'); title('单边复原光谱（含直流）');

% 二维光强图
figure('Color','w','Name','探测器二维光强图');
imagesc(1:instrument.width,1:instrument.height,I);
axis image;
colormap(gca,gray(256));
clim([0 max(I(:))]);
colorbar;
xlabel('探测器列像元'); ylabel('探测器行像元');
title('探测器光强二维灰度图(灰度范围):0 到最大光强）');
