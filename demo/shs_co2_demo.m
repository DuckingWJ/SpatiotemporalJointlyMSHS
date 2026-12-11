%% 无噪声空间外差仿真：读取项目 data 目录下的 spe11.mat
clear; clc; close all;
base_dir = fileparts(mfilename('fullpath'));
project_dir = fileparts(base_dir);
addpath(project_dir);
S = load(fullfile(project_dir,'data','spe11.mat'));

%% 仪器参数，长度单位为厘米，波数单位为每厘米
sigma1 = 6313; sigma2 = 6378;
N_x = 640; N_y = 400;
d = 1/(450*10); m = 1;
sigma_0 = sigma2;
theta_0 = asind(m/(2*d*sigma_0));
delta_x = 1/(8*(sigma2-sigma1)*tand(theta_0));
x = ((1-N_x/2):N_x/2)*delta_x;

%% 输入光谱：每个谱元的模拟光子数，直接使用文件中的波数
sigma = S.sigma(:).';
B_0 = S.spe11(:).';
I_row = zeros(1,N_x);
for j = 1:numel(sigma)
    I_row = I_row + B_0(j)/N_x * ...
        (1+cos(8*pi*(sigma(j)-sigma_0)*x*tand(theta_0)));
end
I_x = repmat(I_row,N_y,1);                 % 无噪声干涉图

%% 光谱复原：完整幅值谱留给独立加噪脚本，显示时仅取单边
B_sigma_fft = fft(I_x,[],2);
B_sigma_fft1 = abs(fftshift(B_sigma_fft,2));
B_sigma_fuliangdu = 2*abs(B_sigma_fft(:,2:N_x/2+1));
B_sigma_fuliangdu(:,end) = B_sigma_fuliangdu(:,end)/2; % 奈奎斯特点不翻倍
wavenum = sigma_0-(1:N_x/2)/(N_x*delta_x*4*tand(theta_0));
wavenum = fliplr(wavenum);
B_sigma_fuliangdu = fliplr(B_sigma_fuliangdu);
% 波数间隔为0.203125；利特罗端点属于直流分量，未纳入单边复原谱

%% 使用相同仪器参数调用 I_to_B，比较单边复原结果
instrument = SHSInstrument();
instrument.sigma1 = sigma1;
instrument.sigma2 = sigma2;
instrument.sigma_littrow = sigma_0;
instrument.theta_littrow = theta_0;
instrument.delta_x = delta_x;
[I_to_B_sigma, I_to_B_spectrum] = I_to_B(I_row, instrument);
nonDC = I_to_B_sigma ~= sigma_0;
fprintf('非直流谱最大差异：%.12g；I_to_B 直流幅值：%.12g。\n', ...
    max(abs(I_to_B_spectrum(nonDC) - B_sigma_fuliangdu(1,:))), ...
    I_to_B_spectrum(~nonDC));

save(fullfile(base_dir,'shs_co2_result.mat'),'I_x','B_sigma_fft1', ...
    'B_sigma_fuliangdu','wavenum','sigma','B_0','x','theta_0','delta_x');

%% 结果显示
figure('Color','w');
subplot(4,1,1); plot(sigma,B_0); grid on;
xlabel('波数（cm^{-1}）'); ylabel('模拟光子数'); title('输入二氧化碳光谱');
subplot(4,1,2); plot(x,I_x(1,:)); grid on;
xlabel('探测器位置（cm）'); ylabel('模拟光子数'); title('无噪声干涉图');
subplot(4,1,3);
plot(wavenum,B_sigma_fuliangdu(1,:),'DisplayName','脚本 FFT'); hold on;
plot(I_to_B_sigma(nonDC),I_to_B_spectrum(nonDC),'--','DisplayName','I_to_B');
hold off; grid on; legend('Location','best');
xlabel('波数（cm^{-1}）'); ylabel('FFT 幅值'); title('非直流单边复原谱对比');
subplot(4,1,4); plot(I_to_B_sigma,I_to_B_spectrum); grid on;
xlabel('波数（cm^{-1}）'); ylabel('FFT 幅值'); title('I_to_B 单边谱（含直流）');
