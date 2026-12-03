% Input RetsT
[m,n]=size(RetsT);
% Calculating the porfolios.
ka=1;
ko=0;
divisoes=252
eme=floor(m/divisoes);
for ki=1:eme-1
ki
%%%
Rets=RetsT(ka:ka+divisoes-1,:);
[M,N]=size(Rets);
[Mio,Nio]=size(Rets);
Medi=mean(Rets);
aio=std(Rets);
AF(1:M-1,1:N)=Rets(2:M,1:N);
AF(1:M-1,N+1:2*N)=Rets(1:M-1,1:N);
clear Rets
Rets=AF;
clear AF
%%%
Retsnew=RetsT(ka+divisoes:ka+(2*divisoes-1),:);
[M,N]=size(Retsnew);
[Mio,Nio]=size(Retsnew);
Medinew=mean(Retsnew);
aionew=std(Retsnew);
AF(1:M-1,1:N)=Retsnew(2:M,1:N);
AF(1:M-1,N+1:2*N)=Retsnew(1:M-1,1:N);
clear Retsnew
Retsnew=AF;
clear AF
%%%%%%%%%%%
[M,N]=size(Rets);
Medi=mean(Rets);
Medinew=mean(Retsnew);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%% Calculates TE
% Input Rets (log-returns for all time series)
[M N]=size(Rets);
% Set step for the calculation of the probability distributions.
passo=0.5;
% Calculates minimum and maximum values, according to step
Peq=min(min(Rets));
Gran=max(max(Rets));
minihist=passo*floor((1/passo)*Peq);
maxihist=passo*ceil((1/passo)*Gran);
xhist=minihist:passo:maxihist;
% Starts the sequence of calculations
for i=1:N;
for j=1:N;
clear termo;
clear ProbABC
clear ProbAB
clear ProbBC
clear ProbB
clear SortedABC
clear SortedAB
clear SortedBC
clear SortedB
% Collects time series for i, j, and i-1.
A(1:M-1,1)=Rets(2:M,i);
B(1:M-1,1)=Rets(1:M-1,i);
C(1:M-1,1)=Rets(1:M-1,j);
% Writes the distributions according to the symbols.
for L=1:M-1
classific(L,1)=ceil((A(L,1)-minihist)/passo);
classific(L,2)=ceil((B(L,1)-minihist)/passo);
classific(L,3)=ceil((C(L,1)-minihist)/passo);
end
% Sorts rows.
SortedABC=sortrows(classific,[1 2 3]);
TempoAB(:,1:2)=classific(:,1:2);
SortedAB=sortrows(TempoAB,[1 2]);
TempoBC(:,1:2)=classific(:,2:3);
SortedBC=sortrows(TempoBC,[1 2]);
TempoB(:,1)=classific(:,2);
SortedB=sortrows(TempoB);
% Calculates probability distributions
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedABC,'rows');
Count=accumarray(J,1);
ProbABC(:,1:3)=Au(:,1:3);
ProbABC(:,4)=Count(:,1);
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedAB,'rows');
Count=accumarray(J,1);
ProbAB(:,1:2)=Au(:,1:2);
ProbAB(:,3)=Count(:,1);
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedBC,'rows');
Count=accumarray(J,1);
ProbBC(:,1:2)=Au(:,1:2);
ProbBC(:,3)=Count(:,1);
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedB,'rows');
Count=accumarray(J,1);
ProbB(:,1)=Au(:,1);
ProbB(:,2)=Count(:,1);
% Calculates transfer entropy
[U,V]=size(ProbABC);
for k=1:U
caixa(1,1:3)=ProbABC(k,1:3);
num1=0;
[oi,oj]=size(ProbAB);
for ele=1:oi
if ProbABC(k,1:2)==ProbAB(ele,1:2)
num1=ele;
end
end
num2=0;
[oi,oj]=size(ProbBC);
for ele=1:oi
if ProbABC(k,2:3)==ProbBC(ele,1:2)
num2=ele;
end
end
num3=0;
[oi,oj]=size(ProbB);
for ele=1:oi
if ProbABC(k,2)==ProbB(ele,1)
num3=ele;
end
end
if num1*num2*num3==0
termo(k,1)=0;
else
termo(k,1)=(ProbABC(k,4)/(M-1))*log((ProbABC(k,4)*ProbB(num3,2))/(ProbBC(num2,3)*ProbAB(num1,3)))/log(2);
end
end
TE(i,j)=sum(termo);
end
end
clear A Au B C caixa classific Count ele Gran i I j J k L M maxihist minihist N num1 num2 num3
clear oi oj passo Peq ProbAB ProbABC ProbB ProbBC SortedAB SortedABC SortedB SortedBC termo U V xhist
clear TempoAB TempoB TempoBC
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Calculates ETE
% Input Rets (log-returns for all time series)
[M N]=size(Rets);
% Set step for the calculation of the probability distributions.
NR=1;
passo=0.5;
% Calculates minimum and maximum values, according to step
Peq=min(min(Rets));
Gran=max(max(Rets));
minihist=passo*floor((1/passo)*Peq);
maxihist=passo*ceil((1/passo)*Gran);
xhist=minihist:passo:maxihist;
% Randomizing data
A=Rets';
Total(1:N,1:N)=0;
for kij=1:NR
for i=1:N
B=A(i,1:M);
C(i,1:M)=B(randperm(M));
end
Retsrand=C';
% Starts the sequence of calculations
for i=1:N;
for j=1:N;
clear termo;
clear ProbABC
clear ProbAB
clear ProbBC
clear ProbB
clear SortedABC
clear SortedAB
clear SortedBC
clear SortedB
% Collects time series for i, j, and i-1.
A(1:M-1,1)=Retsrand(2:M,i);
B(1:M-1,1)=Retsrand(1:M-1,i);
C(1:M-1,1)=Retsrand(1:M-1,j);
% Writes the distributions according to the symbols.
for L=1:M-1
classific(L,1)=ceil((A(L,1)-minihist)/passo);
classific(L,2)=ceil((B(L,1)-minihist)/passo);
classific(L,3)=ceil((C(L,1)-minihist)/passo);
end
% Sorts rows.
SortedABC=sortrows(classific,[1 2 3]);
TempoAB(:,1:2)=classific(:,1:2);
SortedAB=sortrows(TempoAB,[1 2]);
TempoBC(:,1:2)=classific(:,2:3);
SortedBC=sortrows(TempoBC,[1 2]);
TempoB(:,1)=classific(:,2);
SortedB=sortrows(TempoB);
% Calculates probability distributions
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedABC,'rows');
Count=accumarray(J,1);
ProbABC(:,1:3)=Au(:,1:3);
ProbABC(:,4)=Count(:,1);
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedAB,'rows');
Count=accumarray(J,1);
ProbAB(:,1:2)=Au(:,1:2);
ProbAB(:,3)=Count(:,1);
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedBC,'rows');
Count=accumarray(J,1);
ProbBC(:,1:2)=Au(:,1:2);
ProbBC(:,3)=Count(:,1);
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedB,'rows');
Count=accumarray(J,1);
ProbB(:,1)=Au(:,1);
ProbB(:,2)=Count(:,1);
% Calculates transfer entropy
[U,V]=size(ProbABC);
for k=1:U
caixa(1,1:3)=ProbABC(k,1:3);
num1=0;
[oi,oj]=size(ProbAB);
for ele=1:oi
if ProbABC(k,1:2)==ProbAB(ele,1:2)
num1=ele;
end
end
num2=0;
[oi,oj]=size(ProbBC);
for ele=1:oi
if ProbABC(k,2:3)==ProbBC(ele,1:2)
num2=ele;
end
end
num3=0;
[oi,oj]=size(ProbB);
for ele=1:oi
if ProbABC(k,2)==ProbB(ele,1)
num3=ele;
end
end
if num1*num2*num3==0
termo(k,1)=0;
else
termo(k,1)=(ProbABC(k,4)/(M-1))*log((ProbABC(k,4)*ProbB(num3,2))/(ProbBC(num2,3)*ProbAB(num1,3)))/log(2);
end
end
RTE(i,j)=sum(termo);
end
end
Total=Total+RTE;
end
Total=Total/NR;
clear RTE
RTE=Total;
ETE=TE-RTE;
clear A Au B C caixa classific Count ele Gran i I j J k L M maxihist minihist N num1 num2 num3
clear oi oj passo Peq ProbAB ProbABC ProbB ProbBC SortedAB SortedABC SortedB SortedBC termo U V xhist
clear ans NR Retsrand RTE TE TempoAB TempoB TempoBC Total
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Covar ETE
[M,N]=size(ETE);
LETE=ETE(N/2+1:N,1:N/2);
[m,n]=size(LETE);
for i=1:m
for j=1:n
CovLETE(i,j)=LETE(i,j)*aio(1,i)*aio(1,j);
end
end
CovarLETE=0.5*(CovLETE+CovLETE');
clear i j m n M N ETE aio CovLETE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%% Calculates TE for Retsnew
% Input Rets (log-returns for all time series)
[M N]=size(Retsnew);
% Set step for the calculation of the probability distributions.
passo=0.5;
% Calculates minimum and maximum values, according to step
Peq=min(min(Retsnew));
Gran=max(max(Retsnew));
minihist=passo*floor((1/passo)*Peq);
maxihist=passo*ceil((1/passo)*Gran);
xhist=minihist:passo:maxihist;
% Starts the sequence of calculations
for i=1:N;
for j=1:N;
clear termo;
clear ProbABC
clear ProbAB
clear ProbBC
clear ProbB
clear SortedABC
clear SortedAB
clear SortedBC
clear SortedB
% Collects time series for i, j, and i-1.
A(1:M-1,1)=Retsnew(2:M,i);
B(1:M-1,1)=Retsnew(1:M-1,i);
C(1:M-1,1)=Retsnew(1:M-1,j);
% Writes the distributions according to the symbols.
for L=1:M-1
classific(L,1)=ceil((A(L,1)-minihist)/passo);
classific(L,2)=ceil((B(L,1)-minihist)/passo);
classific(L,3)=ceil((C(L,1)-minihist)/passo);
end
% Sorts rows.
SortedABC=sortrows(classific,[1 2 3]);
TempoAB(:,1:2)=classific(:,1:2);
SortedAB=sortrows(TempoAB,[1 2]);
TempoBC(:,1:2)=classific(:,2:3);
SortedBC=sortrows(TempoBC,[1 2]);
TempoB(:,1)=classific(:,2);
SortedB=sortrows(TempoB);
% Calculates probability distributions
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedABC,'rows');
Count=accumarray(J,1);
ProbABC(:,1:3)=Au(:,1:3);
ProbABC(:,4)=Count(:,1);
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedAB,'rows');
Count=accumarray(J,1);
ProbAB(:,1:2)=Au(:,1:2);
ProbAB(:,3)=Count(:,1);
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedBC,'rows');
Count=accumarray(J,1);
ProbBC(:,1:2)=Au(:,1:2);
ProbBC(:,3)=Count(:,1);
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedB,'rows');
Count=accumarray(J,1);
ProbB(:,1)=Au(:,1);
ProbB(:,2)=Count(:,1);
% Calculates transfer entropy
[U,V]=size(ProbABC);
for k=1:U
caixa(1,1:3)=ProbABC(k,1:3);
num1=0;
[oi,oj]=size(ProbAB);
for ele=1:oi
if ProbABC(k,1:2)==ProbAB(ele,1:2)
num1=ele;
end
end
num2=0;
[oi,oj]=size(ProbBC);
for ele=1:oi
if ProbABC(k,2:3)==ProbBC(ele,1:2)
num2=ele;
end
end
num3=0;
[oi,oj]=size(ProbB);
for ele=1:oi
if ProbABC(k,2)==ProbB(ele,1)
num3=ele;
end
end
if num1*num2*num3==0
termo(k,1)=0;
else
termo(k,1)=(ProbABC(k,4)/(M-1))*log((ProbABC(k,4)*ProbB(num3,2))/(ProbBC(num2,3)*ProbAB(num1,3)))/log(2);
end
end
TEnew(i,j)=sum(termo);
end
end
clear A Au B C caixa classific Count ele Gran i I j J k L M maxihist minihist N num1 num2 num3
clear oi oj passo Peq ProbAB ProbABC ProbB ProbBC SortedAB SortedABC SortedB SortedBC termo U V xhist
clear TempoAB TempoB TempoBC
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Calculates ETE
% Input Rets (log-returns for all time series)
[M N]=size(Retsnew);
% Set step for the calculation of the probability distributions.
NR=1;
passo=0.5;
% Calculates minimum and maximum values, according to step
Peq=min(min(Retsnew));
Gran=max(max(Retsnew));
minihist=passo*floor((1/passo)*Peq);
maxihist=passo*ceil((1/passo)*Gran);
xhist=minihist:passo:maxihist;
% Randomizing data
A=Retsnew';
Total(1:N,1:N)=0;
for kij=1:NR
for i=1:N
B=A(i,1:M);
C(i,1:M)=B(randperm(M));
end
Retsrand=C';
% Starts the sequence of calculations
for i=1:N;
for j=1:N;
clear termo;
clear ProbABC
clear ProbAB
clear ProbBC
clear ProbB
clear SortedABC
clear SortedAB
clear SortedBC
clear SortedB
% Collects time series for i, j, and i-1.
A(1:M-1,1)=Retsrand(2:M,i);
B(1:M-1,1)=Retsrand(1:M-1,i);
C(1:M-1,1)=Retsrand(1:M-1,j);
% Writes the distributions according to the symbols.
for L=1:M-1
classific(L,1)=ceil((A(L,1)-minihist)/passo);
classific(L,2)=ceil((B(L,1)-minihist)/passo);
classific(L,3)=ceil((C(L,1)-minihist)/passo);
end
% Sorts rows.
SortedABC=sortrows(classific,[1 2 3]);
TempoAB(:,1:2)=classific(:,1:2);
SortedAB=sortrows(TempoAB,[1 2]);
TempoBC(:,1:2)=classific(:,2:3);
SortedBC=sortrows(TempoBC,[1 2]);
TempoB(:,1)=classific(:,2);
SortedB=sortrows(TempoB);
% Calculates probability distributions
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedABC,'rows');
Count=accumarray(J,1);
ProbABC(:,1:3)=Au(:,1:3);
ProbABC(:,4)=Count(:,1);
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedAB,'rows');
Count=accumarray(J,1);
ProbAB(:,1:2)=Au(:,1:2);
ProbAB(:,3)=Count(:,1);
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedBC,'rows');
Count=accumarray(J,1);
ProbBC(:,1:2)=Au(:,1:2);
ProbBC(:,3)=Count(:,1);
clear Au
clear I
clear J
clear Count
[Au I J]=unique(SortedB,'rows');
Count=accumarray(J,1);
ProbB(:,1)=Au(:,1);
ProbB(:,2)=Count(:,1);
% Calculates transfer entropy
[U,V]=size(ProbABC);
for k=1:U
caixa(1,1:3)=ProbABC(k,1:3);
num1=0;
[oi,oj]=size(ProbAB);
for ele=1:oi
if ProbABC(k,1:2)==ProbAB(ele,1:2)
num1=ele;
end
end
num2=0;
[oi,oj]=size(ProbBC);
for ele=1:oi
if ProbABC(k,2:3)==ProbBC(ele,1:2)
num2=ele;
end
end
num3=0;
[oi,oj]=size(ProbB);
for ele=1:oi
if ProbABC(k,2)==ProbB(ele,1)
num3=ele;
end
end
if num1*num2*num3==0
termo(k,1)=0;
else
termo(k,1)=(ProbABC(k,4)/(M-1))*log((ProbABC(k,4)*ProbB(num3,2))/(ProbBC(num2,3)*ProbAB(num1,3)))/log(2);
end
end
RTEnew(i,j)=sum(termo);
end
end
Total=Total+RTEnew;
end
Total=Total/NR;
clear RTEnew
RTEnew=Total;
ETEnew=TEnew-RTEnew;
clear A Au B C caixa classific Count ele Gran i I j J k L M maxihist minihist N num1 num2 num3
clear oi oj passo Peq ProbAB ProbABC ProbB ProbBC SortedAB SortedABC SortedB SortedBC termo U V xhist
clear ans NR Retsrand RTE TE TempoAB TempoB TempoBC Total
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Covar ETE
[M,N]=size(ETEnew);
LETEnew=ETEnew(N/2+1:N,1:N/2);
[m,n]=size(LETEnew);
for i=1:m
for j=1:n
CovLETEnew(i,j)=LETEnew(i,j)*aionew(1,i)*aionew(1,j);
end
end
CovarLETEnew=0.5*(CovLETEnew+CovLETEnew');
clear i j m n M N ETE aionew CovLETEnew
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[M,N]=size(Rets);
Medit=Medinew';
% Calculations for dimensioning the returns.
for i=1:N
if Medit(i)<0 Midit(i)=800;
else Midit(i)=Medit(i);
end
end
Maximin=min(Midit);
Minimax=max(Medit);
Maximin=Maximin+0.000001;
Minimax=Minimax-0.000001;
Que=(Minimax-Maximin)/100;
Intervalo=Maximin:Que:Minimax;
%%% Quad prog
f6=zeros(N,1);
A6=zeros(1,N);
H6=2*CovarLETE;
for j=1:N
Aeq(1,j)=1;
Aeq(2,j)=Medinew(1,j);
end
b6=[0];
for i=1:N
lb(i,1)=0;
end
for i=1:N
ub(i,1)=1;
end
for i=1:100;
Valor=Intervalo(1,i);
beq=[1;Valor];
Pesos=quadprog(H6,f6,A6,b6,Aeq,beq,lb,ub);
Risko=(Pesos')*CovarLETE*Pesos;
Risco(i,ki)=Risko;
Retorno(i,ki)=Valor;
Portifolio(:,i+ko)=Pesos(:,1);
end
%%%%% Quad prog new
f6=zeros(N,1);
A6=zeros(1,N);
H6=2*CovarLETEnew;
for j=1:N
Aeq(1,j)=1;
Aeq(2,j)=Medinew(1,j);
end
b6=[0];
for i=1:N
lb(i,1)=0;
end
for i=1:N
ub(i,1)=1;
end
for i=1:100;
Valor=Intervalo(1,i);
beq=[1;Valor];
Pesosnew=quadprog(H6,f6,A6,b6,Aeq,beq,lb,ub);
Riskonew=(Pesosnew')*CovarLETEnew*Pesosnew;
Risconew(i,ki)=Riskonew;
Retornonew(i,ki)=Valor;
Portifolionew(:,i+ko)=Pesosnew(:,1);
end
%%%%%%%
ka=ka+divisoes-1;
ko=ko+100;
end
clear Medi CovarLETE f6 A6 H6 Aeq b6 lb ub M N Medit Midit
clear Maximin Minimax Que Intervalo Valor beq Risko i j
clear ka ki m n Rets AA eme Pesos ko Retsnew Medinew
clear CovarLETEnew Pesosnew Riskonew
