clc;
close all;
clear;
lloopp=0;
% while 1
lloopp=lloopp+1;
A=importdata('1xizong.txt') ;%对比文件
startpoint=1;%时间起点
AA=1;%A(startpoint,4);  
N=196800 ;
S=N-AA;
I=0;
R=0;
M=10000;
%lemda=0.0288;%0.00567;%0.053518
t=startpoint:M;
Day = 230;%307(48) 230(36) 672(105) 435(D)    340(O)

ADay=56;%75(48) 56(36) 164(105)    106(D)    83(O)
IDay =174;%232(48) 174(36) 508(105)  329(D)    257(O)
F=zeros(M,Day);
FA=zeros(M,Day);
FI=zeros(M,Day);

%FA=zeros(M,Day);
T=36;   %68(D) 54(O) 
for i=1:Day
    PV(i) =0.25* exp(1)/T^2*i^2*exp(-i^2/4/T^2);%病毒载量函数
end

thatday=0;
for i=1:(size(t,2)-1)
    TotalvI(i)=0;
    TotalvA(i)=0;
    TTO(i) = 0;
    if i>1
        F(i,1)=I(i)*S(i)*BetaI(i-1)/N+AA(i)*S(i)*BetaA(i-1)/N;
        for K=Day:-1:2
            F(i,K)=F(i-1,K-1); 
        end
    else
        F(i,1) = 1;
    end
    Sum(i) = sum(F(i,:));
    SumA(i) = sum(F(i,1:ADay));
    SumI(i) = sum(F(i,ADay+1:Day));
        for k=1:Day
            FF(i,k)=F(i,k)/Sum(i); 
            if(k<=ADay)
                FFA(i,k)=F(i,k)/SumA(i);
                FFI(i,k)=0;
            else
                FFA(i,k)=0;

                  FFI(i,k)=F(i,k)/SumI(i);

            end
            
            if(Sum(i) ==0)
                FF(i,k)=0;
                 FFI(i,k)=0;
                 FFA(i,k)=0;
            end
            if(SumA(i) ==0)
                 FFA(i,k)=0;
            end
            if(SumI(i) ==0)
                 FFI(i,k)=0;
            end
        end
        
    
    for NN =1:ADay
        TotalvA(i)  = TotalvA(i) + PV(NN)* FFA(i,NN);
    end
    for NN =1:Day
        TTO(i) = TTO(i) + PV(NN)* FF(i,NN);
    end
    for NN =ADay+1:Day
        TotalvI(i)  = TotalvI(i) + PV(NN)* FFI(i,NN);
    end
    % if(I(i)>30000)
    %     if(thatday==0)
     %        thatday=i;
    %     end
    %下面的部分很重要！！！
        viralload = 0.0025;
        Beta(i) = TTO(i)*2*0.072*0.0123*3600*viralload*1;
%     else
        BetaA(i) = TotalvA(i)*2*0.072*0.0123*3600*viralload*1;
        BetaI(i) = TotalvI(i)*2*0.072*0.0123*3600*viralload*1;  
    %%end
    
%      viralload = 0.01164;%0.3765*2*0.072*0.0123*3600*0.0065*1;%6.37632
%       viralloadA=0.00968;
%       viralloadI = 0.0169;
%      Beta(i) = viralload;
%     BetaA(i) = viralload;
%     BetaI(i) =viralload;
    
    

    if(i>=Day)
        if(i==Day)
        S(1+i)=S(i)-I(i)*S(i)*BetaI(i)/N-AA(i)*S(i)*BetaA(i)/N;
        AA(1+i)=AA(i)+I(i)*S(i)*BetaI(i)/N+AA(i)*S(i)*BetaA(i)/N-I(i-ADay)*S(i-ADay)*BetaI(i-ADay)/N-AA(i-ADay)*S(i-ADay)*BetaA(i-ADay)/N;
        I(1+i)=I(i)+I(i-ADay)*S(i-ADay)*BetaI(i-ADay)/N+AA(i-ADay)*S(i-ADay)*BetaA(i-ADay)/N-1;
        R(1+i)=R(i)+1;
        Gamma(i) =1/N/I(i);
        sigma(i) =(I(i-ADay)*S(i-ADay)*BetaI(i-ADay)/N+AA(i-ADay)*S(i-ADay)*BetaA(i-ADay)/N) / AA(i);
        else
        S(1+i)=S(i)-I(i)*S(i)*BetaI(i)/N-AA(i)*S(i)*BetaA(i)/N;
        AA(1+i)=AA(i)+I(i)*S(i)*BetaI(i)/N+AA(i)*S(i)*BetaA(i)/N-I(i-ADay)*S(i-ADay)*BetaI(i-ADay)/N-AA(i-ADay)*S(i-ADay)*BetaA(i-ADay)/N;
        I(1+i)=I(i)+I(i-ADay)*S(i-ADay)*BetaI(i-ADay)/N+AA(i-ADay)*S(i-ADay)*BetaA(i-ADay)/N-I(i-Day)*S(i-Day)*BetaI(i-Day)/N-AA(i-Day)*S(i-Day)*BetaA(i-Day)/N;
        R(1+i)=R(i)+I(i-Day)*S(i-Day)*BetaI(i-Day)/N+AA(i-Day)*S(i-Day)*BetaA(i-Day)/N;
        Gamma(i) =(I(i-Day)*S(i-Day)*BetaI(i-Day)/N+AA(i-Day)*S(i-Day)*BetaA(i-Day)/N) / I(i);
        sigma(i) =(I(i-ADay)*S(i-ADay)*BetaI(i-ADay)/N+AA(i-ADay)*S(i-ADay)*BetaA(i-ADay)/N) / AA(i);
        end
    %SI(i)=I(i-Day)*S(i-Day);
   % Lemda(i)= SI(i)/I(i);
    if(I(i)+AA(i)<100&&i>1500)
        finalday = i;
        break;
     end
    else
        if(i>ADay)
        S(1+i)=S(i)-I(i)*S(i)*BetaI(i)/N-AA(i)*S(i)*BetaA(i)/N;
        AA(1+i)=AA(i)+I(i)*S(i)*BetaI(i)/N+AA(i)*S(i)*BetaA(i)/N-I(i-ADay)*S(i-ADay)*BetaI(i-ADay)/N-AA(i-ADay)*S(i-ADay)*BetaA(i-ADay)/N;
        I(1+i)=I(i)+I(i-ADay)*S(i-ADay)*BetaI(i-ADay)/N+AA(i-ADay)*S(i-ADay)*BetaA(i-ADay)/N;
        R(1+i)=R(i);
        Gamma(i)=0;
        sigma(i) =(I(i-ADay)*S(i-ADay)*BetaI(i-ADay)/N+AA(i-ADay)*S(i-ADay)*BetaA(i-ADay)/N) / AA(i);
        else
            if(i==ADay)
                S(1+i)=S(i)-I(i)*S(i)*BetaI(i)/N-AA(i)*S(i)*BetaA(i)/N;
                AA(1+i)=AA(i)+I(i)*S(i)*BetaI(i)/N+AA(i)*S(i)*BetaA(i)/N-1;
                I(1+i)=I(i)+1;
                R(1+i)=R(i);
                Gamma(i)=0;
                sigma(i) = 1/N/AA(i);
            else
                S(1+i)=S(i)-I(i)*S(i)*BetaI(i)/N-AA(i)*S(i)*BetaA(i)/N;
                AA(1+i)=AA(i)+I(i)*S(i)*BetaI(i)/N+AA(i)*S(i)*BetaA(i)/N;
                I(1+i)=I(i);
                R(1+i)=R(i);
                Gamma(i)=0;
                sigma(i)=0;
            end
        
        end
    
    %SI(i)=0;
    %Lemda(i)= SI(i)/I(i);
    
    end
    
    
    
end

% for Q = 1:M
%     Sum = sum(F(Q,:));
%         for k=1:Day
%             F(Q,k)=F(Q,k)/Sum; 
%             if(Sum ==0)
%                 F(Q,k)=0;
%             end
%         end
%     end

for i=1:finalday
    Ent=zeros(1,15999);
for j=1:Day
    if FF(i,j)>0
        Ent(1,i)=Ent(1,i)-FF(i,j)*log(FF(i,j));
    else
    Ent(1,i) = Ent(1,i);
    end
end
k=1;
%     for NN =1:Day%这里是为了筛选PV中毒力近似相等的时间点,暂时没用
%         for MM = NN:Day
%             if (abs(PV(NN)-PV(MM))<=0.002&&NN~=MM)
%                 ibo(k,1)=NN;
%                 ibo(k,2)=MM;
%                 k=k+1;
%             end
%         end
%     end


    for NN =1:Day
         VLL(i,NN) =PV(NN)* F(i,NN)/sum(F(i,:));%表示：该毒量*该毒量人数/总人数
    end
%      plot(TTO(i,:),"linewidth",2);
     %H=histogram(TTO(i,:),'Normalization','probability', 'NumBins', 20);
     %hold on
     plot(FF(i,:),"linewidth",2);
%          plot(VLL(i,:),"linewidth",2);
         % H=histogram(VLL(i,:),'Normalization','probability');
          % H.NumBins = 20;
%         xlim([0 Day])
         %xlim([0 0.007])
         %ylim([0 1])


%      subplot(2,2,1),plot(VLL(i,:),"linewidth",2),xlim([0 Day]),ylim([0 0.1]);
%      subplot(2,2,2),plot(FF(i,:),"linewidth",2),xlim([0 Day]),ylim([0 0.1]);
%      subplot(2,2,3),plot(Beta(i),"linewidth",2);
%      subplot(2,2,4),plot(EE(i),"linewidth",2);
 title( i,I(1,i))
if i==1587 
  
end
%title( i);
EE(i)=Ent(1,i);

if(i==1)
    pause(0)
end
   pause(0.0001);
end

% plot(Beta)
%plot(t(:,1:396),lambda,'*')
    %plot(t,S,'R')

%plot(t,I,'+')
% for QQ =1:M-1
%     RR(i) = Beta(i)*128;
% end
% mean(Beta)/mean(Gamma);
% 
% plot (RR)

% L=1:290;
%X=A(startpoint:size(A),1);
%Y=A(startpoint:size(A),9);
%plot(A(startpoint:size(A),1),A(startpoint:size(A),9)*2*0.072*0.01*20,'B')
%plot(A(startpoint:size(A),1),A(startpoint:size(A),4),'B')

%plot(A(startpoint:size(A),1),deltaA(1,startpoint:size(A))/900,'G')
%plot(B(startpoint:size(B),1),B(startpoint:size(B),4),'G')
%plot(C(startpoint:size(C),1),B(startpoint:size(C),4),'b')
% pause
% hold off
% 
% 
% PQ = A(startpoint:size(A),9); 
% PQ = PQ *0.0123*2*30*0.072;
% plot(A(startpoint:size(A),1),PQ,'B')
% hold on
% plot(t(:,1:711),lambda,'*')
% pause
% hold off
% 
% 
    %plot(t(:,1:M-1), Gamma*5000000,'G')

%plot(t(:,1:M-1),Lemda)
o=1;
while(1)
    if(I(o)+AA(o)>=100)
        break;
    end
    o=o+1;
end
%  plot(I(i:1708))
% hold on
% plot(A(:,4))

    %plot(t(:,1:M-1),SI/1230000,'B')
%xd = wden(gamma,'heursure','s','one',1,'sym8');
% i=1;
% while(1)
%     if(I(i)>=100)
%         break;
%     end
%     i=i+1;
% end
% for Q=1:size(I)-i
%     II(Q) = I(Q);
% end
% i=1;
% while(1)
%     if(A(i,4)>=100)
%         break;
%     end
%      i=i+1;
% end
% for Q=1:size(A(:,4))-i
%     III(Q) = A(Q,4);
% end

%Y=gamma(1,1600:5100);
%Y=smooth(Y);
%h=legend('ODE','DSMC');
%set(h,'FontSize',15) 
%err=y1-y2;
%errorbar(X,Y,err)
I=I';

%plot(gamma(1000:5800,1))

%plot(Gamma(1,1000:5800))  XF=FF(380,:);
XX=1:128;
[PP,PPP]=max(I);
PP=PP/196800 
out=i;
in = o;
i=o:i;
i = 1:size(i,2);
filename = sprintf('FEQ %f %d %d %f.xlsx',viralload,size(i,2),T,PP);

% xlswrite(filename, i', 'Sheet1', 'A1');
% xlswrite(filename, BetaI', 'Sheet1', 'B1');
% xlswrite(filename, Gamma', 'Sheet1', 'D1');
% xlswrite(filename, BetaA', 'Sheet1', 'C1');
% xlswrite(filename, sigma', 'Sheet1', 'E1');
% xlswrite(filename, I(1:out,1), 'Sheet1', 'F1');

 xlswrite(filename, i', 'Sheet1', 'A1');
 xlswrite(filename, S(o:out)', 'Sheet1', 'B1');
 xlswrite(filename, AA(o:out)', 'Sheet1', 'C1');
 xlswrite(filename, I(o:out), 'Sheet1', 'D1');
 xlswrite(filename, R(o:out)', 'Sheet1', 'E1');
 xlswrite(filename, Beta(o:out)', 'Sheet1', 'F1');
Beta = Beta';
max(i)
% viralload
% IMAXX=0.874;
%     if abs(PP-IMAXX)/IMAXX<0.001
%         break
%     end
% end
TR=1:230;
for i = 1: size(FF,1)
    timefix(i) = sum(FF(i,:).*TR);
end