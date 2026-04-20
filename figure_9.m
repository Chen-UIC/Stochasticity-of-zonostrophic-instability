tic
k=16;
m=8;
mu=0e-2;

nu=1e-4;%and 1.6631e-5
sigma=0.05;
beta=5;


lambda_1=-mu-nu*k^2+1i*beta/k;
lambda_2=-mu-nu*(k^2+m^2)+1i*k*beta/(k^2+m^2);
Lambda=(k^2-m^2)/(k^2+m^2);


fun_original=@(s) s+mu+nu*m^2+m^2*sigma^2*Lambda/k^2/(lambda_1+conj(lambda_1))*(1/(s-conj(lambda_1)-lambda_2)+1/(s-lambda_1-conj(lambda_2)));
s_original=fsolve(fun_original,0.1)

r_cor=(s_original+mu+nu*m^2)/(s_original+3*mu+nu*(2*k^2+m^2))

fun_improved=@(s) s+mu+nu*m^2+m^2*sigma^2*Lambda/k^2/(lambda_1+conj(lambda_1))*(1/(s-conj(lambda_1)-lambda_2)+1/(s-lambda_1-conj(lambda_2)))*(1+(s+mu+nu*m^2)/(s+3*mu+nu*(2*k^2+m^2)))
s_improved=fsolve(fun_improved,0.1)

r_cor0=@(s) -m^2*Lambda*sigma^2/k^2/(2*real(lambda_1)*(s-lambda_1-conj(lambda_1)+mu+nu*m^2))*(1/(s-conj(lambda_1)-lambda_2)+1/(s-lambda_1-conj(lambda_2)));


fun_improved0=@(s) s+mu+nu*m^2+m^2*sigma^2*Lambda/k^2/(lambda_1+conj(lambda_1))*(1/(s-conj(lambda_1)-lambda_2)+1/(s-lambda_1-conj(lambda_2)))*(1+r_cor0(s))
s_improved0=fsolve(fun_improved0,0.1)

N_t=150000;
dt=0.001;



N_s=1000;

s_sim_arr1=zeros(1,20);
s_sim_arr2=zeros(1,20);

Epp_start=0;
for nnn=1:3




Upp_sum=0;
U_sum=0;
U_arr_sum=zeros(1,N_t+1);
pp_sum=0;
pp_arr_sum=zeros(1,N_t+1);
Upp_arr_sum=zeros(1,N_t+1);

%close 3

for nn=1:N_s
obj = bm(0, 1);
[W1, ~] = obj.simByEuler(N_t, 'DeltaTime', dt);
e=ones(N_t+1,1);
M1=spdiags([-e e]/(dt),[0,1],N_t+1,N_t+1);
noise1=M1*W1;

obj = bm(0, 1);
[W2, T] = obj.simByEuler(N_t, 'DeltaTime', dt);
e=ones(N_t+1,1);
M1=spdiags([-e e]/(dt),[0,1],N_t+1,N_t+1);
noise2=M1*W2;

noise=(noise1+1i*noise2)/sqrt(2);
W=(W1+1i*W2)/sqrt(2);



psi_1=zeros(1,length(noise));


skip=0;
for n=2+skip:(1+skip):length(noise)
    t=T(n);
psi_1(n)= psi_1(n-1-skip)+(1+skip)*dt*(1i*beta/k-mu-nu*k^2)*psi_1(n-1-skip)-sigma/k^2*(W(n)-W(n-1-skip));
end


psi_21=zeros(1,length(noise));
psi_22=zeros(1,length(noise));
pp_arr=zeros(1,length(noise));
U_pp_arr=zeros(1,length(noise));


U_2=zeros(1,length(noise));
U_2(1)=1e-10;

Lambda=(k^2-m^2)/(k^2+m^2);


t_start=100;
t_end=150;

[~,n_start]=min(abs(T-t_start));
[~,n_end]=min(abs(T-t_end));

n_start=n_start-1;

for n=2:length(noise)
 psi_21(n)=psi_21(n-1)+dt*( (beta*1i*k/(m^2+k^2)-mu-nu*(m^2+k^2))*psi_21(n-1)-1i*k*Lambda*(psi_1(n-1)*U_2(n-1) )   );

 psi_22(n)=psi_22(n-1)+dt*( (-beta*1i*k/(m^2+k^2)-mu-nu*(m^2+k^2))*psi_22(n-1)+1i*k*Lambda*(conj(psi_1(n-1))*U_2(n-1) )  );
 
 U_2(n)=U_2(n-1)+dt*( -(mu+m^2*nu)*U_2(n-1)+1i*m^2*k*psi_21(n-1)*conj(psi_1(n-1))-1i*m^2*k*psi_22(n-1)*psi_1(n-1) );

end

%U_2=U_2/U_2(ceil(n_start/2));

for n=n_start:n_end
    pp_arr(n)=psi_1(n_start)*conj(psi_1(n));
    U_pp_arr(n)=U_2(n_start)*psi_1(n_start)*conj(psi_1(n));
end

% figure(1)
% plot(T,pp_arr)
% xlabel('$t$','interpreter','latex')
% ylabel('$\hat{\psi}_1(\tau)\hat{\psi}_1(t)$','interpreter','latex')
% xlim([t_start,t_end])
% set(gca, 'YScale', 'linear')
% drawnow
% hold on
% 
% figure(2)
% plot(T,U_2)
% xlabel('$t$','interpreter','latex')
% ylabel('$\hat{U}$','interpreter','latex')
% xlim([t_start,t_end])
% drawnow
% set(gca, 'YScale', 'log')
% hold on
% 
%  figure(3)
%  plot(T,U_pp_arr)
%  xlabel('$t$','interpreter','latex')
%  ylabel('$\hat{U}(\tau)\hat{\psi}_1(\tau)\hat{\psi}^*_1(t)$','interpreter','latex')
%  xlim([t_start,t_end])
%  drawnow
%  hold on

Upp_sum=Upp_sum+U_2(n_start)*psi_1(n_start)*conj(psi_1(n_end));

Upp_arr_sum=Upp_arr_sum+U_pp_arr;


U_sum=U_sum+U_2(n_start);
U_arr_sum=U_arr_sum+U_2;


pp_sum=pp_sum+psi_1(n_start)*conj(psi_1(n_end));
pp_arr_sum=pp_arr_sum+pp_arr;


end


E_Upp=Upp_sum/N_s;
E_Upp_arr=Upp_arr_sum/N_s;


E_U=U_sum/N_s
E_pp=pp_sum/N_s
r=E_Upp/(E_U*E_pp)- 1

r_cor=(s_original+mu+nu*m^2)/(s_original+3*mu+nu*(2*k^2+m^2))

E_pp_arr=pp_arr_sum/N_s;
E_U_arr=U_arr_sum/N_s;
r_arr=E_Upp_arr./(E_U*E_pp_arr)-1;

E_pp_theory=-sigma^2/k^4/(lambda_1+conj(lambda_1))*exp(conj(lambda_1)*(T-t_start));
figure(4)
plot(T,E_pp_arr,T,E_pp_theory,'--')
xlabel('$t$','interpreter','latex')
ylabel('$\mathrm{E}[\hat{\psi}_1(\tau)\hat{\psi}_1(t)]$','interpreter','latex')
xlim([t_start,t_end])

figure(5)
plot(T,E_U_arr)
xlabel('$t$','interpreter','latex')
ylabel('$\mathrm{E}(\hat{U})$','interpreter','latex')
xlim([t_start,t_end])
set(gca, 'YScale', 'log')


T_sample=120;
T_arr=T_sample-20:0.01:T_sample+20;
[~,n_sample]=min(abs(T_sample-T));
U_sample=E_U_arr(n_sample);
hold on
plot(T_arr,abs(U_sample)*exp(s_improved*T_arr)/exp(s_improved*T_sample)*0.8,'b--')
hold off

hold on
figure(600)
plot(T,real(r_arr),T,r_cor*ones(1,length(T)))
xlabel('$t$','interpreter','latex')
ylabel('$\mathcal{R}(t,\tau)$','interpreter','latex')
xlim([t_start,t_end])
hold on


Epp_start=Epp_start+E_Upp_arr(n_start);


figure(10)
plot(T,E_Upp_arr)
ylabel('$\langle\hat{U}(\tau)\hat{\psi}_1(\tau)\hat{\psi}^*_1(t)\rangle$','interpreter','latex')
xlabel('$t$','interpreter','latex')
xlim([100 150])
hold on

end

Epp_start=Epp_start/nnn;
E_Upp_theory=exp(lambda_1*T);
E_Upp_theory=E_Upp_theory*real(Epp_start)/E_Upp_theory(n_start);
figure(10)
plot(T,E_Upp_theory,'--')
legend('ensemble average','theoretical expectation')
toc
