
function [psi_x, psi_y]=fft_df_2d(Nx, Ny, kx, ky,psi)

Lx=2*pi/kx;
Ly=2*pi/ky;

x_arr=linspace(0,2*pi/kx,Nx+1);
y_arr=linspace(0,2*pi/ky,Ny+1);
x_arr=x_arr(1:end-1);
y_arr=y_arr(1:end-1);


[X,Y]=meshgrid(x_arr,y_arr);

psi_f=fft2(psi);

k1_arr=0:Nx-1;
k2_arr=0:Ny-1;
[K1,K2]=meshgrid(k1_arr,k2_arr);

K1_new=K1;
K2_new=K2;


if rem(Nx,2)==0
   K1_new(:,Nx/2+1)=zeros(Ny,1);
   K1_new(:,Nx/2+2:end)=K1(:,Nx/2+2:end)-Nx;
else
   K1_new(:,(Nx+1)/2+1:end)=K1(:,(Nx+1)/2+1:end)-Nx;
end

if rem(Ny,2)==0
   K2_new(Ny/2+1,:)=zeros(1,Nx);
   K2_new(Ny/2+2:end,:)=K2(Ny/2+2:end,:)-Ny;
else
   K2_new((Ny+1)/2+1:end,:)=K2((Ny+1)/2+1:end,:)-Ny;
end

dpsi_fx=psi_f*2*pi*1i/Lx.*K1_new;
psi_x=ifft2(dpsi_fx);

dpsi_fy=psi_f*2*pi*1i/Ly.*K2_new;
psi_y=ifft2(dpsi_fy);



end
