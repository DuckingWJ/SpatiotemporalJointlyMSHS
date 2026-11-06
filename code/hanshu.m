clear
clc
warning('off');
load('G:\工作记录\空间外差干涉成像\推扫误差校正\仿真\RE30.mat')
load('G:\工作记录\空间外差干涉成像\推扫误差校正\仿真\I.mat')
load('G:\工作记录\空间外差干涉成像\推扫误差校正\仿真\shuju.mat')
for i=1:1:640
    ganshe(:,i)=shuju{1,i}(:,i);
end
[data,base]=baseline(ganshe,5);
% for i=1:1:640
%     aa(:,i)=base(:,i)./base(:,1);
% end
pp=ganshe./base;

for i=1:1:640
    picture{i}=shuju{i}./pp;
end

for i=1:1:580
    [x(i),y(i)]=tidu(picture{1},picture{i},1,i);
end
% I=I/max(max(I));
% X=0:0.15/639:0.15;
% Y=0:0.1/639:0.1;
% R1=normrnd(0,0.01,[1 640]);
% R2=normrnd(0,0.01,[1 640]);
% X=X+R1;
% Y=Y+R2;
% OPD=juzhen(X,Y);
% % 
% for k=1:1:640
%     for i=1:512
%         for j=1:1:640
%             aa=RE30(1000+i-1:1000+i+1,2220+j-k-1:2220+j-k+1);
%             shuju{k}(i,j)=sum(sum(aa.*OPD{k}));
%         end
%     end
%     shuju{k}=shuju{k}.*I;
%     k
% end