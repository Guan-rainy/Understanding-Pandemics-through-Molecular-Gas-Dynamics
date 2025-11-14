 clc;
 close all;
 clear all;
t=14;
loop=0;
for m=1500:1:2800
    loop=loop+1;
%         m=25*50;
t=m;
a=[ '5 ' int2str(t) ' GTslice.txt'];
% a=[ int2str(t)  ' GT.txt'];
Data=textread(a,'','headerlines',0);
for i=1:size(Data)
    A(i) = Data(i,1);
end
% mean(A)

men(loop)=mean(A);
end
plot(men)
% plot(X,Y)
% T=0:0.0001:2;
% M=0.64.*exp(-((T-0.0887)./0.5072).^2);
% mean(M)
% plot(T,M)