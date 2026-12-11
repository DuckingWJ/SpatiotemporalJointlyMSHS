%clear,clc,close all;warning off
%% 空间外差基本设计指标
sigma1=6313;     sigma2=6378;                     %SHS探测波数范围，单位cm-1;对应波长为756.43-771.10nm          
N_x_M=640;                                  % 修改光谱维像元数，等价于修改光谱分辨率

% N_x_M=1000;             
len_N=size(N_x_M,2);                % SHS 光谱维像元数
N_y=400;                               %探测器空间维像元数
d=1/(450*10);       m=1;                                    %光栅参数,单位均为cm;衍射级次取1
sigma_0=sigma2;                                             %littrow波数，对探测波段右侧截断
theta_0=asind(m/(2*d*sigma_0));                             %littrow角
delta_x=1/(8*(sigma2-sigma1)*tand(theta_0));                % 空间外差采样间隔，单位cm
G=1;
%% 创建入射波
% load('20层的辐亮度.mat');load('光谱点波数.mat')

% % 指定图片文件夹路径
% imageDir = 'D:\USTC\Unet学习\Hitran数据集\spe图片';
% 
% % 构造图片文件路径
% imageFilename = fullfile(imageDir, 'spe_0400.tif');
% 
% % 使用 imread 函数读取图片
% img10 = imread(imageFilename);
spe12=spe11';
B_0=spe12(1,1:640);
sigma=zeros(size(B_0));
for i=1:640
    sigma(i)=6313+0.1019*(i-1);
end
% load Brightness.mat
% load wavenumber.mat
% sigma=vn;   B_0=Bt(5,:);.....................................................
p=size(sigma,2);                                            % 入射波数量
B_0=B_0*G;

% 
% photon_all=sum(B_0*0.001);
% for i=1:6
% Bm(i)=sum(B_0(1+101*(i-1):101*i));
% end
% figure;hold on;box on;
% plot(sigma,B_0);
% xlabel('波数 (cm^{-1})');    ylabel('光谱强度');    title('氧气 A 带夜气辉辐射光谱');
             

% sigma=sigma1:0.1:sigma2;                         % 创建入射波
% p=size(sigma,2);                                            % 入射波数量
% photon_all=10^10;                                    % 总的光子数
% B_0=photon_all./p*ones(1,p);                                   % 每个波数的单个像元的辐射能量；每个波数的总入射辐射能量为10^5
% 单色光入射波
% photon_all=10^6;                            
% B_0=zeros(1,p);     B_0(1200)=photon_all;           

% B_0=10^4*ones(1,p);                                   % 每个波数的单个像元的辐射能量；每个波数的总入射辐射能量为10^5
% photon_all=sum(B_0);                                    % 总的光子数
% figure(1);   plot(sigma,B_0);  title('入射波实际光谱');   % 绘制创建的入射波分布

%% SHS设计指标
for iii=1:len_N
N_x=N_x_M(iii);                                         % 光谱维像元数
M=N_x/2;                                                    % 光谱通道数
delta_sigma(iii)=(sigma2-sigma1)/M;                              % SHS光谱分辨率,单位cm-1
%% 干涉图绘制
B_I=B_0/N_x;                                   % 每个波数的单个像元的辐射能量；每个波数的总入射辐射能量为10^5
I_x=zeros(N_y,N_x);
x=((1-N_x/2):N_x/2)*delta_x;                            % 采样位置x
for j=1:p
    I_x=B_I(j)*(1+cos(8*pi*(sigma(j)-sigma_0)*x*tand(theta_0)))+I_x;       %入射波在探测器不同位置处的光强叠加式
end


figure;
plot(I_x(5,:));

% figure;
% plot(I_x(1,:));
% 
% % 添加光子散粒噪声
% noise=randn(N_y,N_x);
I_x_noise=I_x+sqrt(I_x);
% % I_x_noise=I_x+100.*noise;
% %% 计算干涉图信噪比
% SNR_I_x=sqrt(I_x(1,:));
% SNR_I_x_mean(iii)=mean(SNR_I_x);                     % 求平均信噪比
% % figure('Name','干涉图每个采样点的信噪比');
% % plot(SNR_I_x);
% % xlabel('采样点');          ylabel('信噪比');
% % title('干涉图每个采样点的信噪比');      hold on;
% % plot(SNR_I_x_mean,'--');
% % legend('每个采样点的信噪比','干涉维平均信噪比');
% SNR_I_x_mean(1);
% SNR_0=max(SNR_I_x);
% %% 光谱复原
% % 去直流、加窗
% I_x_dc=I_x-mean(I_x,2);                                         %去除直流分量
% I_x_noise_dc=I_x_noise-mean(I_x,2);                             %去除直流分量
% % 对每一行数据加汉宁窗
% % I_x_win = bsxfun(@times, I_x_dc, hanning(N_x)');
% % I_x_noise_win = bsxfun(@times, I_x_noise_dc, hanning(N_x)');
% I_x_win = I_x_dc;
% I_x_noise_win = I_x_noise_dc;
% 
% % Q(1,iii)=sum(I_x_noise_win.^2,'all')./sum(I_x_noise_dc.^2,'all');
% Q(1,iii)=sum(I_x_win.^2,'all')./sum(I_x_dc.^2,'all');



% 快速FFT，频率坐标
% N_fft=2^14;         % 充零
N_fft=N_x;          % 不充零

center=N_fft/2+1;
fs=1/delta_x*(0:(N_fft/2))/(N_fft);                           % 单位cm-1
wavenum=sigma_0-fs./(4*tand(theta_0));                  % 空间频率转换成波数,单位cm-1

% B_sigma_fuliangdu=zeros(400,638);
% 无噪声复原光谱
B_sigma_fft=fft(I_x,N_fft,2);                          % 无噪声复原光谱
% ang=angle(B_sigma_fft);                                 % Merzt法相位校正
% B_sigma_fft_cor=B_sigma_fft.*exp(-1i*ang);              % 实部光谱并不准确，相位校正后的光谱更为准确
B_sigma_fft1=abs(fftshift(B_sigma_fft));
B_sigma_fuliangdu=[B_sigma_fft1(:,2:center-1),B_sigma_fft1(:,center+1:end)];
%gpjunzhi0(iii,:)=mean(B_sigma_fuliangdu);

% B_sigma_fft1=ifft(Inter_22,N_fft,2);
% B_sigma_fft1=abs(fftshift(B_sigma_fft1));
% B_sigma_fuliangdu1=B_sigma_fft1(:,center+1:end);

B_sigma_fft_noise=fft(I_x_noise,N_fft,2);
B_sigma_fft1_noise=abs(fftshift(B_sigma_fft_noise));
B_sigma_fuliangdu_noise=[B_sigma_fft1_noise(:,2:center-1),B_sigma_fft1_noise(:,center+1:end)];
end


% B_sigma_fft就是复原光谱









B1=abs(fft(I_x));
B11=B1(:,2:end);

B2=abs(fft(I_x_noise));
B22=B2(:,2:end);

figure;
plot(I_x(1,:));
hold on;
plot(I_x_noise(1,:));

%RMSE=81.641
           
a=I_x(1,:);b=I_x_noise(1,:);
diff = b-a;
squared_diff = diff .^ 2;
mse_value = mean(squared_diff);
rmse_value = sqrt(mse_value);
disp(['RMSE: ', num2str(rmse_value)]);


% 设置坐标轴标签
xlabel('X 轴');
ylabel('Y 轴');
% 放大指定区域 (例如放大 x 轴 3 到 7 之间的部分)
xlim([319 321]); % 设置 x 轴范围
ylim([16000 17100]); % 设置 y 轴范围，按需求调整


% 有噪声复原光谱
B_sigma_noise_fft=ifft(I_x_noise_win,N_fft,2);              % 有噪声复原光谱
B_sigma_noise_fft=fftshift(abs(B_sigma_noise_fft));
B_sigma_noise_fuliangdu=B_sigma_noise_fft(:,center+1:end);%+B_sigma_noise_fft(:,center-1:-1:2);
% B_sigma_noise_fuliangdu=abs(B_sigma_noise_fft(:,1:N_x/2+1))*2;
xinhao=mean(B_sigma_noise_fuliangdu);                               % 计算每个光谱采样点的平均值，记为信号值
% power((iii+1)/2)=sum(B_sigma_noise_fuliangdu,'all');
% power2((iii+1)/2)=sum(B_sigma_noise_fuliangdu,'all')*(wavenum(1)-wavenum(2));
% figure;
% subplot(2,1,1);plot(N_x_M(1:2:len_N),power);
% subplot(2,1,2);plot(N_x_M(1:2:len_N),power2);

gpjunzhi(iii)=mean(xinhao);
% FFT复原结果绘图
% figure('name','单行干涉数据fft光谱复原结果')
% plot(wavenum,B_sigma_fuliangdu(1,:));
% hold on;        plot(wavenum,B_sigma_noise_fuliangdu(1,:));
% plot(wavenum,xinhao);                                             % 平均光谱绘图
% legend('无噪声','加噪声','加噪声平均光谱');
% title('第一行fft光谱复原结果');
% xlabel('波数');     ylabel('光谱强度')str

%% 计算光谱图信噪比
% 用均值当作信号值
noise_gp{iii}=std(B_sigma_noise_fuliangdu);          % 计算每个光谱采样点的标准差
SNR_gp=xinhao./noise_gp{iii};                        % 信噪比
SNR_gp(isinf(SNR_gp)) = 0;
SNR_gp_mean(iii)=mean(SNR_gp);                           % 舍去第一个点与最后一个点
% R(iii)=SNR_gp_mean(iii)./SNR_G_mean(iii);
% R_M(iii)=sqrt(1/N_x);
% figure('name','光谱维信噪比')
% plot(wavenum,SNR_gp);                                       % 光谱维信噪比绘图
% hold on
% plot([sigma1 sigma2],[SNR_gp_mean(iii) SNR_gp_mean(iii)]);                                       % 光谱维信噪比绘图
% title('频域信噪比');
% xlabel('波数');     ylabel('SNR');
disp(N_x);

% 单色光分析
% SNR_gp_danse(iii)=max(SNR_gp);     
[~, max_idx(iii)] = max(xinhao);
SNR_gp_danse(iii)=SNR_gp(max_idx(iii)); 
gpvalue_danse(iii)=max(xinhao);
figure(2);hold on
plot(wavenum(2:end-1),xinhao);

% 氧A分析
% [gpvalue_danse(iii,:), wave_danse(iii,:)]=findpeaks(xinhao(end:-1:1),wavenum(end-1:-1:2),'MinPeakHeight' , 5*10^6);      % 坐标需要单调递增
% [SNR_gp_danse(iii,:), wave_snr_danse(iii,:)]=findpeaks(SNR_gp(end:-1:1),wavenum(end-1:-1:2),'MinPeakHeight' , 2*10^4);      % MinPeakProminence
% figure(2);hold on
% plot(wavenum(2:end-1),xinhao);
end
%% 氧A分析
figure(2);box on;
xlim([13085,13095]);
xlabel('波数(cm^{-1})');    ylabel('光谱强度');    title('不同光谱分辨率下的复原光谱');
AsnrLiLun=Bm(end:-1:1)./sqrt(2*photon_all);
AsnrLiLun=AsnrLiLun'.*ones(1,len_N);
figure;box on;hold on;
plot(N_x_M,SNR_gp_danse,'DisplayName','SNR_gp_danse');
plot(N_x_M,AsnrLiLun','DisplayName','理论信噪比');
xlabel('光谱采样数');    ylabel('光谱信噪比');    title('SHS氧气A带复原光谱信噪比与光谱分辨率的关系');

AgpLiLun=Bm(end:-1:1)'./N_x_M;
figure;box on;hold on;
plot(N_x_M,gpvalue_danse,'DisplayName','SNR_gp_danse');
plot(N_x_M,AgpLiLun');
xlabel('光谱采样数');    ylabel('光谱强度');    title('SHS氧气A带复原光谱点强度与光谱分辨率的关系');
%% 单色光谱分析
gpvalue_danse_lilun=photon_all./(2*N_fft).*ones(1,len_N);
% 峰值点强度分析
figure;hold on;box on
plot(delta_sigma,gpvalue_danse);
% plot(delta_sigma,gpvalue_danse_lilun);
plot(delta_sigma,max(gpjunzhi0,[],2),'-*')
xlabel('光谱分辨率(cm^{-1})');    ylabel('光谱强度');    title('SHS单色光复原光谱强度与光谱分辨率的关系');
% legend('仿真结果','理论峰值点强度','无噪声复原光谱强度')
legend('仿真结果','无噪声复原光谱强度')

figure;hold on;box on
plot(N_x_M,SNR_gp_danse);
% plot(N_x_M,gpvalue_danse./(ones(1,len_N).*sqrt(photon_all./2)));
plot(N_x_M,ones(1,len_N).*sqrt(photon_all./2));
% plot(N_x_M,2*N_fft.*gpvalue_danse./sqrt(2*photon_all));
% plot(N_x_M,gpvalue_danse./(100.*sqrt(2./N_x_M)));
% plot(N_x_M,photon_all./N_x_M./(100.*sqrt(2./N_x_M)));
xlabel('光谱采样数');    ylabel('光谱信噪比');    title('SHS单色光复原光谱信噪比与光谱分辨率的关系');
% legend('仿真信号：仿真噪声','理论信号：理论噪声','仿真信号：理论噪声')
legend('仿真信号：仿真噪声','理论信号：理论噪声')

% 窗函数分析
Q(2,:)=gpvalue_danse./gpvalue_danse_lilun;
Q(3,:)=SNR_gp_danse./sqrt(photon_all./2);
figure;hold on
plot(Q')
legend('加窗强度平方比','复原光谱强度比','信噪比比')
%%


figure;hold on;
plot(N_x_M,R);plot(N_x_M,R_M);
legend('仿真比值','理论比值');
xlabel('光谱采样数');    ylabel('信噪比比值');    title('SNR_{SHS} : SNR_{GS}');
box on;

SNR_gp_mean0=delta_sigma.*(photon_all/2/(sigma2-sigma1)^2)^0.5;
figure;
plot(delta_sigma,SNR_gp_mean);
hold on;plot(delta_sigma,SNR_gp_mean0);
xlabel('光谱分辨率(cm^{-1})');    ylabel('光谱信噪比');    title('SHS复原光谱信噪比与光谱分辨率的关系');
legend('仿真信噪比','理论信噪比')

xishu1=delta_sigma./delta_sigma(end);               % 光谱分辨率之比
SNR_gp_mean_change=SNR_gp_mean./SNR_gp_mean(end);
figure;hold on
plot(delta_sigma,SNR_gp_mean_change);
plot(delta_sigma,xishu1)
legend('仿真值','理论比值');
xlabel('光谱分辨率比值');    ylabel('光谱信噪比');    title('SHS复原光谱信噪比与光谱分辨率的关系');
box on;

% hold on;        plot(xishu1.^(9/10),'-*')
chazhi=xishu1-SNR_gp_mean_change;
% figure;
% plot(SNR_G_mean_change,'-*');
% hold on;        plot(xishu2,'-*')

figure;
plot(SNR_gp_mean_change(1:20),'-*');
hold on;        plot(xishu1(1:20),'-*')

figure;hold on
plot(delta_sigma,gpjunzhi);plot(delta_sigma,BB./N_x_M);
legend('SHS复原光谱均值','理论光谱均值');
xlabel('光谱分辨率(cm^{-1})');    ylabel('复原光谱均值');    title('SHS复原光谱均值');
box on;
chazhi2=gpjunzhi-BB;

