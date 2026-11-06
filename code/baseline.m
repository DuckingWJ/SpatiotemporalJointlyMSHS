function [shuju,base] = baseline(data,t)
[m,n]=size(data);
x=1:1:n;
for i=1:1:m
    p=polyfit(x,data(i,:),t);
    base(i,:)=polyval(p,x);
    shuju(i,:)=data(i,:)-base(i,:);
end
end
