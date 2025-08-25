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

text(-0.2,-0.08,'$(a)\quad \zeta$','interpreter','latex')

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
