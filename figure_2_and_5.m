k=16;
m=8;
mu=0;
nu=1e-4;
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

N_t=100000;
dt=0.001;

U_sum=zeros(1,N_t+1);
N_s=100;



for nn=1:N_s
obj = bm(0, 1);
[W1, T] = obj.simByEuler(N_t, 'DeltaTime', dt);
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


U_2=zeros(1,length(noise));
U_2(1)=-1e-4*1i*m/2;

Lambda=(k^2-m^2)/(k^2+m^2);

for n=2:length(noise)
 psi_21(n)=psi_21(n-1)+dt*( (beta*1i*k/(m^2+k^2)-mu-nu*(m^2+k^2))*psi_21(n-1)-1i*k*Lambda*(psi_1(n-1)*U_2(n-1) )   );


 psi_22(n)=psi_22(n-1)+dt*( (-beta*1i*k/(m^2+k^2)-mu-nu*(m^2+k^2))*psi_22(n-1)+1i*k*Lambda*(conj(psi_1(n-1))*U_2(n-1) )  );
 
 U_2(n)=U_2(n-1)+dt*( -(mu+m^2*nu)*U_2(n-1)+1i*m^2*k*psi_21(n-1)*conj(psi_1(n-1))-1i*m^2*k*psi_22(n-1)*psi_1(n-1) );

end


 figure(56)
  plot(T,abs(U_2))
  set(gca,'Yscale','log')
 hold on

U_sum=U_sum+U_2;

end
%%
xlabel('$t$','interpreter','latex')
ylabel('$|\hat{U}|$','interpreter','latex')
set(gcf,'Position', [685.5714 256.4286  392 324])
U_average=U_sum/N_s;
xlim([0 100])
hold off


figure(10)
T_sample=50;
T_arr=20:0.01:80;


[~,n_sample]=min(abs(T_sample-T));
U_sample=U_average(n_sample);
plot(T(1:end),abs(U_average))
hold on
plot(T_arr,abs(U_sample)*exp(s_original*T_arr)/exp(s_original*T_sample),'r-.')
plot(T_arr,abs(U_sample)*exp(s_improved*T_arr)/exp(s_improved*T_sample),'b--')
xlabel('$t$','interpreter','latex')
ylabel('$|\langle \hat{U} \rangle|$','interpreter','latex')
set(gca, 'YScale', 'log')
set(gcf,'Position', [1.0776e+03 257.5714 392 324])
xlim([0 100])
hold off

