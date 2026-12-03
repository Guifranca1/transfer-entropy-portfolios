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
%%%
Retsnew=RetsT(ka+divisoes:ka+(2*divisoes-1),:);
[M,N]=size(Retsnew);
[Mio,Nio]=size(Retsnew);
Medinew=mean(Retsnew);
aionew=std(Retsnew);
%%%%%%%%%%%
[M,N]=size(Rets);
Medi=mean(Rets);
Medinew=mean(Retsnew);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Cálculo das covariâncias.
Covar=cov(Rets);
Covarnew=cov(Retsnew);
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
H6=2*Covar;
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
Risko=(Pesos')*Covar*Pesos;
Risco(i,ki)=Risko;
Retorno(i,ki)=Valor;
Portifolio(:,i+ko)=Pesos(:,1);
end
%%%%% Quad prog new
f6=zeros(N,1);
A6=zeros(1,N);
H6=2*Covarnew;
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
Riskonew=(Pesosnew')*Covarnew*Pesosnew;
Risconew(i,ki)=Riskonew;
Retornonew(i,ki)=Valor;
Portifolionew(:,i+ko)=Pesosnew(:,1);
end
%%%%%%%
ka=ka+divisoes-1;
ko=ko+100;
end
clear Medi Covar f6 A6 H6 Aeq b6 lb ub M N Medit Midit
clear Maximin Minimax Que Intervalo Valor beq Risko i j
clear ka ki m n Rets AA eme Pesos ko Retsnew Medinew
clear Covarnew Pesosnew Riskonew divisoes
