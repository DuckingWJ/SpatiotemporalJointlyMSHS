function [OPD]=juzhen(X,Y)
[m,n]=size(X);

for i=1:1:n
    OX=[0 0 0];
    OY=[0;0;0];
    
    if X(i)>0
        OX(3)=X(i);
        OX(2)=1-X(i);
    else
        OX(1)=abs(X(i));
        OX(2)=1-abs(X(i));
    end
    
    if Y(i)>0
        OY(3)=Y(i);
        OY(2)=1-Y(i);
    else
        OY(1)=abs(Y(i));
        OY(2)=1-abs(Y(i));
    end
    
    OPD{i}=OY*OX;  
%     OPD{i}=rot90(OPD{i},2);
end
end