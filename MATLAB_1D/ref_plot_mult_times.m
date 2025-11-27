close all; clear all; clc; 

% Plots a single reference solution for a run - not used in paper

%%

tic

global n m nmo

n = 1000;
m = 100;
nmo = 3;

main_fdr = "../1D/2D_Ref/";

% Code type if have other versions
code_type = main_fdr + "./";

% Example to plot
run_ex = "Low_R_wB";
%run_ex = "Mid_R_wB";
%run_ex = "Smooth_Bump";
%run_ex = "Smooth_Bump_wB";
%run_ex = "RP_noB";
%run_ex = "RP_wB";
%run_ex = "Smooth_Bump_wzf";
%run_ex = "Smooth_Bump_wzf_wB";

% Timeslice folder
tfdr = "/t5/";
endflag = 0; % set to 1 to only show final time

% Figure Options 
save_fig = 0;

fig_pos = [200 100 600 600];
fnt_sz = 20;
ttl_sz = 24; % 0.1 Hides the titles well

% Folders
data_fdr = "Results/" + run_ex;
fig_fdr = main_fdr+"Figures/"+run_ex;
fdr = code_type+data_fdr;

%% Reading data
% data
[x,z,t,U0,Uf,Dm0, Dmf, hB] = ref_read_Tf_data(fdr,tfdr);

hBmat = zeros(m,n);
for j = 1:m
    hBmat(j,:) = hB';
end

[xx,zz] = meshgrid(x,z');

dx = x(2)-x(1);
x0 = x(1)-dx/2;
xN = x(end)+dx/2;

%% compute average values over z
Ufavg = zeros(5, n);
U0avg = Ufavg;
for i = 1:n
    for vi = 1:5
        U0avg(vi,i) = sum(U0{vi}(:,i))/m;
        Ufavg(vi,i) = sum(Uf{vi}(:,i))/m;
    end
end


%% 1D Plotting 

% h plot ----------------------------------------
figure
plot(x,U0avg(1,:)+hB','k--','linewidth',2)
hold on 
plot(x,Ufavg(1,:)+hB','b.-','linewidth',1.5)
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
if max(abs(hB))<1e-10
    title("$h$", "Interpreter", "Latex",'fontsize',ttl_sz)
else
    title("$h+Z$", "Interpreter", "Latex",'fontsize',ttl_sz)
end
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)

% u plot ----------------------------------------
figure
plot(x,U0avg(2,:)./U0avg(1,:),'k--','linewidth',2)
hold on 
plot(x,Ufavg(2,:)./Ufavg(1,:),'b.-','linewidth',1.5)
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
title("$u$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)

% v plot ----------------------------------------
figure
plot(x,U0avg(3,:)./U0avg(1,:),'k--','linewidth',2)
hold on 
plot(x,Ufavg(3,:)./Ufavg(1,:),'b.-','linewidth',1.5)
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
title("$v$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)

% a plot ----------------------------------------
figure
plot(x,U0avg(4,:)./U0avg(1,:),'k--','linewidth',2)
hold on 
plot(x,Ufavg(4,:)./Ufavg(1,:),'b.-','linewidth',1.5)
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
title("$a$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)

% b plot ----------------------------------------
figure
plot(x,U0avg(5,:)./U0avg(1,:),'k--','linewidth',2)
hold on 
plot(x,Ufavg(5,:)./Ufavg(1,:),'b.-','linewidth',1.5)
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
title("$b$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)

%% 2D plotting

% h plot ----------------------------------------
figure
surf(xx,zz,Uf{1}+hBmat)
colormap jet
shading interp
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
if max(abs(hB))<1e-10
    title("$h$", "Interpreter", "Latex",'fontsize',ttl_sz)
else
    title("$h+Z$", "Interpreter", "Latex",'fontsize',ttl_sz)
end
box on
xlabel("$y$",'interpreter', 'latex')
ylabel("$\zeta$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)

% u plot ----------------------------------------
figure
surf(xx,zz,Uf{2}./Uf{1})
colormap jet
shading interp
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
title("$u$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
ylabel("$\zeta$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)

% v plot ----------------------------------------
figure
surf(xx,zz,Uf{3}./Uf{1})
colormap jet
shading interp
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
title("$v$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
ylabel("$\zeta$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)

% a plot ----------------------------------------
figure
surf(xx,zz,Uf{4}./Uf{1})
colormap jet
shading interp
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
title("$a$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
ylabel("$\zeta$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)

% b plot ----------------------------------------
figure
surf(xx,zz,Uf{5}./Uf{1})
colormap jet
shading interp
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
title("$b$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
ylabel("$\zeta$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)

