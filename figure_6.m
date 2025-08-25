%The code returns 20 growth rates in the variable s_sim_arr, its mean in
%the variable mean, and its
%starndard deviation in the variable deviation
%The figures plot 20 essenmble means of U, each from the ensemble mean of 1000 realisations. 

tic
k=16;
m=8;
mu=1e-2;

nu=5e-5;
sigma=0.05;
beta=5;

lambda_1=-mu-nu*k^2+1i*beta/k;
lambda_2=-mu-nu*(k^2+m^2)+1i*k*beta/(k^2+m^2);
Lambda=(k^2-m^2)/(k^2+m^2);

fun_original=@(s) s+mu+nu*m^2+m^2*sigma^2*Lambda/k^2/(lambda_1+conj(lambda_1))*(1/(s-conj(lambda_1)-lambda_2)+1/(s-lambda_1-conj(lambda_2)));
s_original=fsolve(fun_original,0.1)

r_cor=(s_original+mu+nu*m^2)/(s_original+3*mu+nu*(2*k^2+m^2))

fun_improved=@(s) s+mu+nu*m^2+m^2*sigma^2*Lambda/k^2/(lambda_1+conj(lambda_1))*(1/(s-conj(lambda_1)-lambda_2)+1/(s-lambda_1-conj(lambda_2)))*(1+(s+mu+nu*m^2)/(s+3*mu+nu*(2*k^2+m^2)));
s_improved=fsolve(fun_improved,0.1)

N_t=200000;
dt=0.001;

N_s=1000;


s_sim_arr=zeros(1,20);

for nnn=1:20

U_sum=zeros(1,N_t+1);
U_square_sum=zeros(1,N_t+1);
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
U_2(1)=1e-10;

Lambda=(k^2-m^2)/(k^2+m^2);

for n=2:length(noise)
 psi_21(n)=psi_21(n-1)+dt*( (beta*1i*k/(m^2+k^2)-mu-nu*(m^2+k^2))*psi_21(n-1)-1i*k*Lambda*(psi_1(n-1)*U_2(n-1) )   );


 psi_22(n)=psi_22(n-1)+dt*( (-beta*1i*k/(m^2+k^2)-mu-nu*(m^2+k^2))*psi_22(n-1)+1i*k*Lambda*(conj(psi_1(n-1))*U_2(n-1) )  );
 
 U_2(n)=U_2(n-1)+dt*( -(mu+m^2*nu)*U_2(n-1)+1i*m^2*k*psi_21(n-1)*conj(psi_1(n-1))-1i*m^2*k*psi_22(n-1)*psi_1(n-1) );

end

U_sum=U_sum+U_2;

end
%%

 U_average=U_sum/N_s;
 U_square_average=U_square_sum/N_s;


figure(nnn)
T_sample=150;
T_arr=T_sample-50:0.01:T_sample+50;


[~,n_sample]=min(abs(T_sample-T));
U_sample=U_average(n_sample);
plot(T(1:end),abs(U_average))
hold on
plot(T_arr,abs(U_sample)*exp(s_original*T_arr)/exp(s_original*T_sample)*1.2,'r-.')
plot(T_arr,abs(U_sample)*exp(s_improved*T_arr)/exp(s_improved*T_sample)*0.8,'b--')
xlabel('$t$','interpreter','latex')
ylabel('$ |\langle\hat{U} \rangle|$','interpreter','latex')
set(gca, 'YScale', 'log')
set(gcf,'Position', [1.0776e+03 257.5714 392 324])
xlim([0 200])
hold off

%%


t_start=100;
t_end=200;

[~,n_start]=min(abs(T-t_start));
[~,n_end]=min(abs(T-t_end));

t_sim=T(n_start:n_end);
U_sim=(U_average(n_start:n_end))';

X=[ones(length(t_sim),1),t_sim];
b=X\log(U_sim);

s_sim=b(2);

s_sim_arr(nnn)=s_sim;

end

s_sim_arr'
mean=sum(s_sim_arr)/20
deviation=sqrt(sum((s_sim_arr-mean).^2)/20)

toc