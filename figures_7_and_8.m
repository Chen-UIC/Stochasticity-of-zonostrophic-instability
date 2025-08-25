tic
k=16;
m=8;
nu=1e-4;
mu=0.023;
sigma=0.05;
beta=5;


Nx=256;
Ny=256;


x_arr=linspace(0,2*pi/k,Nx+1);
y_arr=linspace(0,2*pi/m,Ny+1);
x_arr=x_arr(1:end-1);
y_arr=y_arr(1:end-1);

%dt=0.005;

dt=0.005;

dx=x_arr(2)-x_arr(1);
dy=y_arr(2)-y_arr(1);


[X,Y]=meshgrid(x_arr,y_arr);


k1_arr=0:Nx-1;
k2_arr=0:Ny-1;
[K1,K2]=meshgrid(k1_arr,k2_arr);

K1_new=K1;
K2_new=K2;

K1_new(:,(Nx+1)/2+1:end)=K1(:,(Nx+1)/2+1:end)-Nx;
K2_new((Ny+1)/2+1:end,:)=K2((Ny+1)/2+1:end,:)-Ny;

%psi=-cos(X)+0.1*cos(m*Y);

N_t=200000/5;
n_collect=10;
U_collect=zeros(n_collect,N_t+1);
noise_collect=zeros(n_collect,N_t+1);
%%

nnn=1;
while nnn<=n_collect
flag=0;
%psi_0=real(0.001*exp(1i*m*Y));%zeros(Ny,Nx)-cos(X)
a=0*X;
B=0*X;


obj = bm(0, 1);
[W, T] = obj.simByEuler(N_t, 'DeltaTime', dt);
e=ones(N_t+1,1);
M1=spdiags([-e e]/(dt),[0,1],N_t+1,N_t+1);
noise1=M1*W;

obj = bm(0, 1);
[W, T] = obj.simByEuler(N_t, 'DeltaTime', dt);
e=ones(N_t+1,1);
M1=spdiags([-e e]/(dt),[0,1],N_t+1,N_t+1);
noise2=M1*W;

noise_collect(nnn,:)=(noise1+1i*noise2)/sqrt(2);
%%
psi=real(0.0001*exp(1i*m*Y));%zeros(Ny,Nx)-cos(X)
U_mean=zeros(1,length(T));

n_skip=1000;
T_save=T(1:n_skip:end);
zeta_save=zeros(length(T_save),Ny,Nx);
U_mean_all=zeros(length(T_save),Ny);


ns=1;
for n=2:length(T)
zeta=Laplacian_fft(k,m,Nx,Ny,psi);
F=2*real(sigma*ones(Ny,1)*exp(1i*k*x_arr)*(noise1(n)+1i*noise2(n))/sqrt(2));


[psi_x,  psi_y]=fft_df_2d(Nx, Ny, k, m, psi);
[psi_xx,  ~]=fft_df_2d(Nx, Ny, k, m, psi_x);
[psi_xy, psi_yy]=fft_df_2d(Nx, Ny, k, m, psi_y);

[psi_x, psi_y]=fft_df_2d(Nx, Ny, k, m, psi);
[zeta_x, zeta_y]=fft_df_2d(Nx, Ny, k, m,zeta);

f_zeta=fft2(zeta);
f_NT=fft2(psi_y.*zeta_x-psi_x.*zeta_y-beta*psi_x+F );
f_zeta=f_zeta.*(1-mu/2*dt+nu/2*( -(k*K1_new).^2-(m*K2_new).^2)*dt)./(1+mu/2*dt-nu/2*(  -(k*K1_new).^2-(m*K2_new).^2)*dt)+dt*f_NT./(1+mu/2*dt+nu/2*(  (k*K1_new).^2+(m*K2_new).^2)*dt);
zeta=ifft2(f_zeta);
psi=Laplacian_fft_inv(k,m,Nx,Ny,zeta);



U_mean_all(n,:)=-k/2/pi*sum(psi_y,2)*dx;
U_mean(n)=sqrt(m/2/pi*sum((U_mean_all(n,:)).^2)*dy);


if abs(U_mean(n))>1
figure(2)
U_mean_rms(n-20:n)=zeros(1,21);
plot(T(1:n-5),transpose(U_mean(1:n-5)))
drawnow  
flag=1;
   break 
end



if ceil(n/5000)==n/5000

figure (1)
imagesc(x_arr,y_arr,real(zeta))
colorbar
drawnow

figure(200)
plot(T(1:n),U_mean(1:n))
drawnow
set(gca, 'YScale', 'log')
xlabel('t')
ylabel('U')


figure(3)
imagesc(T(1:end),y_arr, U_mean_all(1:end,:)' )
drawnow

end



if n==(ns-1)*n_skip+1    
   zeta_save(ns,:,:)=zeta;
   ns=ns+1;
end


end



figure(10)
plot(T(1:n),U_mean(1:n))
xlabel('$t$','interpreter','latex')
ylabel('$U_\mathrm{rms}$','interpreter','latex')
set(gca, 'YScale', 'log')
hold on

U_collect(nnn,:)=U_mean;

%if flag==0
   nnn=nnn+1;
%end

end

U_average=sum(U_collect,1)/n_collect;


figure(11)
plot(T,U_average,'--')
set(gca, 'YScale', 'log')

T_sample=50;

% figure(21)
% [~,index]=min(abs(T_sample-T_save));
% zeta_sample=zeros(Ny,Nx);
% zeta_sample(:,:)=zeta_save(index,:,:);
% imagesc(x_arr,y_arr,zeta_sample)

toc
%%
%nu=1e-4;
%mu=0;

lambda_1=-mu-nu*k^2+1i*beta/k;
lambda_2=-mu-nu*(k^2+m^2)+1i*k*beta/(k^2+m^2);
Lambda=(k^2-m^2)/(k^2+m^2);


fun_original=@(s) s+mu+nu*m^2+m^2*sigma^2*Lambda/k^2/(lambda_1+conj(lambda_1))*(1/(s-conj(lambda_1)-lambda_2)+1/(s-lambda_1-conj(lambda_2)));
s_original=fsolve(fun_original,0.1)

r_cor=(s_original+mu+nu*m^2)/(s_original+3*mu+nu*(2*k^2+m^2))

fun_improved=@(s) s+mu+nu*m^2+m^2*sigma^2*Lambda/k^2/(lambda_1+conj(lambda_1))*(1/(s-conj(lambda_1)-lambda_2)+1/(s-lambda_1-conj(lambda_2)))*(1+(s+mu+nu*m^2)/(s+3*mu+nu*(2*k^2+m^2)))
s_improved=fsolve(fun_improved,0.1)

t_sample=45;

t_start=35;
t_end=55;

[~,n_sample]=min(abs(T-t_sample));
[~,n_start]=min(abs(T-t_start));
[~,n_end]=min(abs(T-t_end));

t_plot=T(n_start:n_end)+5;
U_original=U_average(n_sample)*exp(s_original*(t_plot-5-t_sample));
U_improved=U_average(n_sample)*exp(s_improved*(t_plot-5-t_sample));

figure(45)
plot(T,U_average,t_plot,U_original,'r--',t_plot,U_improved,'b--')
set(gca,'Yscale','log')
xlabel('$t$','interpreter','latex')
ylabel('$|\langle U_\mathrm{rms}\rangle|$','interpreter','latex')

