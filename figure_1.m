k=16;
m=8;
Nx=256;
Ny=256;
beta=5;
x_arr=linspace(0,2*pi/k,Nx+1);
y_arr=linspace(0,2*pi/m,Ny+1);
x_arr=x_arr(1:end-1);
y_arr=y_arr(1:end-1);
dx=x_arr(2)-x_arr(1);
dy=y_arr(2)-y_arr(1);

nu=1e-4;
mu=1e-2;
sigma=0.05;
%mu=mu_star*sigma^(2/3)
dt=0.005;

[X,Y]=meshgrid(x_arr,y_arr);


k1_arr=0:Nx-1;
k2_arr=0:Ny-1;
[K1,K2]=meshgrid(k1_arr,k2_arr);

K1_new=K1;
K2_new=K2;

K1_new(:,(Nx+1)/2+1:end)=K1(:,(Nx+1)/2+1:end)-Nx;
K2_new((Ny+1)/2+1:end,:)=K2((Ny+1)/2+1:end,:)-Ny;

%psi=-cos(X)+0.1*cos(m*Y);

N_t=40000;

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

psi=real(0.0001*exp(1i*m*Y));%zeros(Ny,Nx)-cos(X)
U_mean_rms=zeros(1,length(T));


n_skip=1000;
T_save=T(1:n_skip:end);
zeta_save=zeros(length(T_save),Ny,Nx);


U_mean=zeros(length(T),Ny);

ns=2;

[psi_x,  psi_y]=fft_df_2d(Nx, Ny, k, m, psi);

U_mean(1,:)=-k/2/pi*sum(psi_y,2)*dx;
U_mean_rms(1)=sqrt(m/2/pi*sum((U_mean(1,:)).^2)*dy);

for n=1:length(T)-1
zeta=Laplacian_fft(k,m,Nx,Ny,psi);
F=2*real(sigma*ones(Ny,1)*exp(1i*k*x_arr)*(noise1(n)+1i*noise2(n))/sqrt(2));


%F=nu*cos(X);




[psi_x, psi_y]=fft_df_2d(Nx, Ny, k, m, psi);
[zeta_x, zeta_y]=fft_df_2d(Nx, Ny, k, m,zeta);

%L_zeta=Laplacian_fft(k,m,Nx,Ny,zeta);
%dzeta=(psi_y.*zeta_x-psi_x.*zeta_y-beta*psi_x+F-mu*zeta+nu*L_zeta)*dt;
%zeta=zeta+dzeta;

f_zeta=fft2(zeta);
f_NT=fft2( psi_y.*zeta_x-psi_x.*zeta_y-beta*psi_x+F );
f_zeta=f_zeta.*(1-mu/2*dt+nu/2*( -(k*K1_new).^2-(m*K2_new).^2)*dt)./(1+mu/2*dt-nu/2*(  -(k*K1_new).^2-(m*K2_new).^2)*dt)+dt*f_NT./(1+mu/2*dt+nu/2*(  (k*K1_new).^2+(m*K2_new).^2)*dt);
zeta=ifft2(f_zeta);

psi=Laplacian_fft_inv(k,m,Nx,Ny,zeta);

U_mean(n,:)=-k/2/pi*sum(psi_y,2)*dx;
U_mean_rms(n)=sqrt(m/2/pi*sum((U_mean(n,:)).^2)*dy);


if abs(U_mean(n))>100 
figure(2)
plot(T(1:n-5),transpose(U_mean(1:n-5)))
drawnow    
   break 
end

if ceil(n/400)==n/400

figure (1)
imagesc(x_arr,y_arr,real(zeta))
xlabel('$x$','interpreter','latex')
ylabel('$y$','interpreter','latex')
title('$\zeta$','interpreter','latex')
set(gcf,'Position',[1.2673e+03 60.4286 313.1429 244.5714])
colorbar
drawnow

figure(2)
set(gcf,'Position',[437 407.2857 467.4286 197.1429])
plot(T(1:n),U_mean_rms(1:n))
xlabel('$t$','interpreter','latex')
ylabel('$U_\mathrm{rms}$','interpreter','latex')
drawnow
set(gca, 'YScale', 'log')

figure(3)
imagesc(T(1:n),y_arr, U_mean(1:n,:)' )
set(gcf,'Position',[905 406.7143 466.2857 197.7143])
xlabel('$t$','interpreter','latex')
ylabel('$y$','interpreter','latex')
title('$U(y,t)$','interpreter','latex')
colorbar
end



if n==(ns-1)*n_skip+1  
   zeta_save(ns,:,:)=zeta;
   ns=ns+1;
end

end





%%
t_start=40;
t_end=50;

[~,n_start]=min(abs(T-t_start));
[~,n_end]=min(abs(T-t_end));

t_sim=T(n_start:n_end);
U_sim=(U_mean_rms(n_start:n_end))';

X=[ones(length(t_sim),1),t_sim];
b=X\log(U_sim);

s_sim_1=b(2);

%%



lambda_1=-mu-nu*k^2+1i*beta/k;
lambda_2=-mu-nu*(k^2+m^2)+1i*k*beta/(k^2+m^2);
Lambda=(k^2-m^2)/(k^2+m^2);


fun_original=@(s) s+mu+nu*m^2+m^2*sigma^2*Lambda/k^2/(lambda_1+conj(lambda_1))*(1/(s-conj(lambda_1)-lambda_2)+1/(s-lambda_1-conj(lambda_2)));
s_original=fsolve(fun_original,0.1)

r_cor=(s_original+mu+nu*m^2)/(s_original+3*mu+nu*(2*k^2+m^2))

fun_improved=@(s) s+mu+nu*m^2+m^2*sigma^2*Lambda/k^2/(lambda_1+conj(lambda_1))*(1/(s-conj(lambda_1)-lambda_2)+1/(s-lambda_1-conj(lambda_2)))*(1+(s+mu+nu*m^2)/(s+3*mu+nu*(2*k^2+m^2)))
s_improved=fsolve(fun_improved,0.1)



%%
clim1=[-0.65 0.65];
clim2=[0 0.02];
clim3=[0 0.02];
clim4=[-0.9 0.9];
clim5=[-0.9 0.9];
clim6=[-0.65 0.65];

figure (10)
set(gcf,'Position', [330.1429 250.7143 654.8571 433.1429])

subplot('position',[0.09 0.55 0.22 0.35])
T_sample=60;
[~,index]=min(abs(T_sample-T_save));
zeta_sample=zeros(Ny,Nx);
zeta_sample(:,:)=zeta_save(index,:,:);

imagesc([x_arr],y_arr,[zeta_sample])
cl=colorbar('eastoutside')

%caxis(clim1)
ylabel('$y$','interpreter','latex')
xlabel('$x$','interpreter','latex')
text(0.1,-0.05,['$t=$',num2str(T_sample)],'interpreter','latex')

%text(-0.2,-0.08,'$(a)\quad \zeta$','interpreter','latex')

subplot('position',[0.31 0.55 0.22 0.35])
T_sample=100;
[~,index]=min(abs(T_sample-T_save));
zeta_sample=zeros(Ny,Nx);
zeta_sample(:,:)=zeta_save(index,:,:);

imagesc([x_arr],y_arr,[zeta_sample])
cl=colorbar('eastoutside')

%caxis(clim1)
yticks([])
xlabel('$x$','interpreter','latex')
text(0.1,-0.05,['$t=$',num2str(T_sample)],'interpreter','latex')


subplot('position',[0.53 0.55 0.22 0.35])
T_sample=130;
[~,index]=min(abs(T_sample-T_save));
zeta_sample=zeros(Ny,Nx);
zeta_sample(:,:)=zeta_save(index,:,:);
imagesc([x_arr],y_arr,[zeta_sample])
cl=colorbar('eastoutside')
yticks([])
xlabel('$x$','interpreter','latex')
text(0.1,-0.05,['$t=$',num2str(T_sample)],'interpreter','latex')
%caxis(clim1)


subplot('position',[0.75 0.55 0.22 0.35])
T_sample=195;
[~,index]=min(abs(T_sample-T_save));
zeta_sample=zeros(Ny,Nx);
zeta_sample(:,:)=zeta_save(index,:,:);
imagesc([x_arr],y_arr,[zeta_sample])
%caxis(clim1)
yticks([])
xlabel('$x$','interpreter','latex')
text(0.1,-0.05,['$t=$',num2str(T_sample)],'interpreter','latex')
cl=colorbar('eastoutside')
cl.Ticks=[-0.6 -0.4000 -0.2000 0 0.2000 0.4000 0.6000];


subplot('position',[0.09 0.1 0.15 0.35])
T_sample=60;
[~,index]=min(abs(T_sample-T));
plot(U_mean(index,:),flip(y_arr))
ylim([0 2*pi/m])
xlim([-0.02 0.02])
xlabel('$U$','interpreter','latex')

ylabel('$y$','interpreter','latex')
text(-0.1,0.82,'$(b)$','interpreter','latex')

subplot('position',[0.31 0.1 0.15 0.35])
T_sample=100;
[~,index]=min(abs(T_sample-T));
plot(U_mean(index,:),flip(y_arr))
ylim([0 2*pi/m])
xlim([-0.02 0.02])
xlabel('$U$','interpreter','latex')
yticks([])

subplot('position',[0.53 0.1 0.15 0.35])
T_sample=130;
[~,index]=min(abs(T_sample-T));
plot(U_mean(index,:),flip(y_arr))
ylim([0 2*pi/m])
xlim([-0.02 0.02])
xlabel('$U$','interpreter','latex')
yticks([])

subplot('position',[0.75 0.1 0.15 0.35])
T_sample=195;
[~,index]=min(abs(T_sample-T));
plot(U_mean(index,:),flip(y_arr))
ylim([0 2*pi/m])
xlim([-0.02 0.02])
xlabel('$U$','interpreter','latex')
yticks([])

