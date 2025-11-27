%
close all; clear all; clc; 

%{
Presents a comparison of a single moment model to the reference solution
Example 1:          n = 200
                    m = 100
                    nmo_max = 0,1,2,3 ( Choose one of these values)
                    run_ex = "Smooth_Bump";
                    tfdr = "/t2/"; 
Example 2:
    Cubic Case:     n = 200
                    m = 100
                    nmo_max = 3
                    run_ex = "Smooth_Bump_wB";
                    tfdr = "/t2/"; 
%}

%% 

tic

global n m nmo

n = 200;
m = 100;
nmo = 3;
nmo1 = nmo;

main_mom = "../1D/";
main_ref = "../1D/2D_Ref/";

% Example to plot
%run_ex = "Low_R_wB";
%run_ex = "Mid_R_wB";
%run_ex = "Smooth_Bump";
run_ex = "Smooth_Bump_wB";
%run_ex = "RP_noB";
%run_ex = "RP_wB";
%run_ex = "Smooth_Bump_wzf";
%run_ex = "Smooth_Bump_wzf_wB";

% Timeslice folder
tfdr = "/t2/";

% Figure Options 
save_fig = 0;

fig_pos = [200 100 800 600];
fnt_sz = 20;
ttl_sz = 24; % 0.1 Hides the titles well

% Folders
data_fdr = "Results/" + run_ex;
fig_fdr = main_mom+"Figures/"+run_ex;
fdr_mom = main_mom+data_fdr;
fdr_ref = main_ref+data_fdr;



%% Reading data
% 2D data
[x,z,tref,U0ref,Ufref,Dm0ref, Dmfref, hBref] = ref_read_Tf_data(fdr_ref,tfdr);

hBmat = zeros(m,n);
for j = 1:m
    hBmat(j,:) = hBref';
end

[xx,zz] = meshgrid(x,z');

dx = x(2)-x(1);
x0 = x(1)-dx/2;
xN = x(end)+dx/2;

% 1D data
[x,t,U0,Uf,Dm0, Dmf, hB] = read_Tf_data(fdr_mom,tfdr);
nmo = 0;
[x,t,U0sw,Ufsw,Dm0sw, Dmfsw, hB] = read_Tf_data(fdr_mom,tfdr);
nmo = nmo1;
%% compute average values over z
Ufavg = zeros(5, n);
U0avg = Ufavg;
for i = 1:n
    for vi = 1:5
        U0avg(vi,i) = sum(U0ref{vi}(:,i))/m;
        Ufavg(vi,i) = sum(Ufref{vi}(:,i))/m;
    end
end

%% Plot comparison

% h plot ----------------------------------------
figure
plot(x,Ufavg(1,:)+hB','k.','markersize',12)
hold on
plot(x,Uf(1,:)+hB','g-','linewidth',2)
plot(x,Ufsw(1,:)+hB','r-.','linewidth',2)
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
if max(abs(hB))<1e-10
    title("$h$",...
        "Interpreter", "Latex",'fontsize',ttl_sz)
else
    title("$h+Z$",...
        "Interpreter", "Latex",'fontsize',ttl_sz)
end
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
lgd = legend("Reference", "MRSWME", "MRSW");
if run_ex == "Mid_R_wB"
    lgd.Location = 'southeast';
    %ylim([-.25,.25])
    %yticks(-.25:0.1:.25)
elseif run_ex == "Smooth_Bump" %|| run_ex == "Smooth_Bump_wB"
    lgd = legend("Reference", "SWME", "SW");
    lgd.Location = 'south';
    ylim([1,1.2])
end
pause(.5)
if save_fig == 1
    saveas(gcf,sprintf(fig_fdr+'/h_mom%i_mvref_n%i_m%i.png',nmo,n,m))
end

% u plot ----------------------------------------
figure
plot(x,Ufavg(2,:)./Ufavg(1,:),'k.','markersize',12)
hold on
plot(x,Uf(2,:)./Uf(1,:),'g-','linewidth',2)
plot(x,Ufsw(2,:)./Ufsw(1,:),'r-.','linewidth',2)
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
title("$u_m$","Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
lgd = legend("Reference", "MRSWME", "MRSW");
if run_ex == "Mid_R_wB"
    lgd.Location = 'southeast';
    ylim([-.5,.3])
    yticks(-.5:0.1:.3)
end
pause(.5)
if save_fig == 1
    if run_ex ~= "Smooth_Bump" || run_ex ~= "Smooth_Bump_wB"
        saveas(gcf,sprintf(fig_fdr+'/u_mom%i_mvref_n%i_m%i.png',nmo,n,m))
    end
end

% v plot ----------------------------------------
figure
plot(x,Ufavg(3,:)./Ufavg(1,:),'k.','markersize',12)
hold on
plot(x,Uf(3,:)./Uf(1,:),'g-','linewidth',2)
plot(x,Ufsw(3,:)./Ufsw(1,:),'r-.','linewidth',2)
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
title("$v_m$","Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
lgd = legend("Reference", "MRSWME", "MRSW");
if run_ex == "Mid_R_wB"
    lgd.Location = 'southeast';
    ylim([-.25,.25])
    yticks(-.25:0.1:.25)
elseif run_ex == "Smooth_Bump" 
    lgd = legend("Reference", "SWME", "SW");
    lgd.Location = 'southeast';
    ylim([0.05,.45])
elseif run_ex == "Smooth_Bump_wB" 
    lgd.Location = 'southeast';
    ylim([0,.5])
end
pause(.5)
if save_fig == 1
    saveas(gcf,sprintf(fig_fdr+'/v_mom%i_mvref_n%i_m%i.png',nmo,n,m))
end

% a plot ----------------------------------------
figure
plot(x,Ufavg(4,:)./Ufavg(1,:),'k.','markersize',12)
hold on
plot(x,Uf(4,:)./Uf(1,:),'g-','linewidth',2)
plot(x,Ufsw(4,:)./Ufsw(1,:),'r-.','linewidth',2)
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
title("$a_m$","Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
lgd = legend("Reference", "MRSWME", "MRSW");
if run_ex == "Mid_R_wB"
    lgd.Location = 'southeast';
    ylim([-.4,.4])
    yticks(-.4:0.2:.4)
end
pause(.5)
if save_fig == 1
    if run_ex ~= "Smooth_Bump" || run_ex ~= "Smooth_Bump_wB"
        saveas(gcf,sprintf(fig_fdr+'/a_mom%i_mvref_n%i_m%i.png',nmo,n,m))
    end
end

% b plot ----------------------------------------
figure
plot(x,Ufavg(5,:)./Ufavg(1,:),'k.','markersize',12)
hold on
plot(x,Uf(5,:)./Uf(1,:),'g-','linewidth',2)
plot(x,Ufsw(5,:)./Ufsw(1,:),'r-.','linewidth',2)

%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
title("$b_m$","Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
lgd = legend("Reference", "MRSWME", "MRSW");
if run_ex == "Mid_R_wB"
    lgd.Location = 'southeast';
    ylim([.95,1.25])
end
pause(.5)
if save_fig == 1
    if run_ex ~= "Smooth_Bump"
        saveas(gcf,sprintf(fig_fdr+'/b_mom%i_mvref_n%i_m%i.png',nmo,n,m))
    end
end

%% Profile Comp

phi{1} = ones(size(z)) - 2*z;
phi{2} = ones(size(z)) - 6*z + 6*z.^2;
phi{3} = ones(size(z)) - 12*z + 30*z.^2 - 20*z.^3;

% only plotting ind1 for now


if run_ex == "Low_R_wB" || run_ex == "Mid_R_wB"
    ind1a = find(abs(x-(-3-dx/2))<1e-14);
    ind1b = find(abs(x-(-3+dx/2))<1e-14);
else
    ind1a = find(abs(x-(-0.4-dx/2))<1e-15);
    ind1b = find(abs(x-(-0.4+dx/2))<1e-15);
end
ind2a = find(abs(x-(0.4-dx/2))<1e-15);
ind2b = find(abs(x-(0.4+dx/2))<1e-15);

%u profile ------------------------------------------
profref1 = ( Ufref{2}(:,ind1a)./Ufref{1}(:,ind1a)...
           + Ufref{2}(:,ind1b)./Ufref{1}(:,ind1b))/2;
%profref2 = ( Ufref{2}(:,ind2a)./Ufref{1}(:,ind2a)...
%           + Ufref{2}(:,ind2b)./Ufref{1}(:,ind2b))/2;

tmp1 = Uf(2,ind1a)./Uf(1,ind1a)*ones(size(z));
tmp2 = Uf(2,ind1b)./Uf(1,ind1b)*ones(size(z));
tmp = (tmp1+tmp2)/2;
for i = 1:nmo
    ai = 5 +i;
    tmp1 = tmp1 + Uf(ai,ind1a)./Uf(1,ind1a)*phi{i};
    tmp2 = tmp2 + Uf(ai,ind1b)./Uf(1,ind1b)*phi{i};
end
profmom1 = (tmp1 + tmp2)/2;

figure
plot (profref1,z,'k.','markersize',12)
hold on
plot (profmom1,z,'g-','linewidth',2)
plot (tmp,z,'r-.','linewidth',2)
xlabel('$u$','Interpreter','latex')
ylabel('$\zeta$','Interpreter','latex')
set(gcf,'Position',[100 200 800 400])
set(gca, 'Fontsize', fnt_sz)
legend('Reference','MRSWME','MRSW', 'location','southeast')
pause(.5)
if save_fig == 1
    if run_ex ~= "Smooth_Bump" || run_ex ~= "Smooth_Bump_wB"
        saveas(gcf,sprintf(fig_fdr+'/u_prof_mo%i_n%i_m%i.png',nmo,n,m))
    end
end

% v profile ------------------------------------------
profref1 = ( Ufref{3}(:,ind1a)./Ufref{1}(:,ind1a)...
           + Ufref{3}(:,ind1b)./Ufref{1}(:,ind1b) )/2;
%profref2 = ( Ufref{3}(:,ind2a)./Ufref{1}(:,ind2a)...
%           + Ufref{3}(:,ind2b)./Ufref{1}(:,ind2b))/2;

tmp1 = Uf(3,ind1a)./Uf(1,ind1a)*ones(size(z));
tmp2 = Uf(3,ind1b)./Uf(1,ind1b)*ones(size(z));
tmp = (tmp1+tmp2)/2;
for i = 1:nmo
    bi = 5 + nmo + i;
    tmp1 = tmp1 + Uf(bi,ind1a)./Uf(1,ind1a)*phi{i};
    tmp2 = tmp2 + Uf(bi,ind1b)./Uf(1,ind1b)*phi{i};
end
profmom1 = (tmp1 + tmp2)/2;

figure
plot (profref1,z,'k.','markersize',12)
hold on
plot (profmom1,z,'g-','linewidth',2)
plot (tmp,z,'r-.','linewidth',2)
xlabel('$v$','Interpreter','latex')
ylabel('$\zeta$','Interpreter','latex')
set(gcf,'Position',[100 200 800 400])
set(gca, 'Fontsize', fnt_sz)
lgd = legend('Reference','MRSWME','MRSW', 'location','southeast');
if run_ex == "Smooth_Bump_wB" || run_ex == "Smooth_Bump"
    lgd.Location = 'west';
end
pause(.5)
if save_fig == 1
    saveas(gcf,sprintf(fig_fdr+'/v_prof_mo%i_n%i_m%i.png',nmo,n,m))
end

% a profile -----------------------------------------
profref1 = ( Ufref{4}(:,ind1a)./Ufref{1}(:,ind1a)...
           + Ufref{4}(:,ind1b)./Ufref{1}(:,ind1b))/2;
%profref2 = ( Ufref{4}(:,ind2a)./Ufref{1}(:,ind2a)...
%           + Ufref{4}(:,ind2b)./Ufref{1}(:,ind2b))/2;

tmp1 = Uf(4,ind1a)./Uf(1,ind1a)*ones(size(z));
tmp2 = Uf(4,ind1b)./Uf(1,ind1b)*ones(size(z));
tmp = (tmp1+tmp2)/2;
for i = 1:nmo
    gi = 5 + nmo*2 + i;
    tmp1 = tmp1 + Uf(gi,ind1a)./Uf(1,ind1a)*phi{i};
    tmp2 = tmp2 + Uf(gi,ind1b)./Uf(1,ind1b)*phi{i};
end
profmom1 = (tmp1 + tmp2)/2;

figure
plot (profref1,z,'k.','markersize',12)
hold on
plot (profmom1,z,'g-','linewidth',2)
plot (tmp,z,'r-.','linewidth',2)
xlabel('$a$','Interpreter','latex')
ylabel('$\zeta$','Interpreter','latex')
set(gcf,'Position',[100 200 800 400])
set(gca, 'Fontsize', fnt_sz)
legend('Reference','MRSWME','MRSW', 'location','southeast')
pause(.5)
if save_fig == 1
    if run_ex ~= "Smooth_Bump" || run_ex ~= "Smooth_Bump_wB"
        saveas(gcf,sprintf(fig_fdr+'/a_prof_mo%i_n%i_m%i.png',nmo,n,m))
    end
end

% b profile -------------------------------------------
profref1 = ( Ufref{5}(:,ind1a)./Ufref{1}(:,ind1a)...
           + Ufref{5}(:,ind1b)./Ufref{1}(:,ind1b))/2;
%profref2 = ( Ufref{5}(:,ind2a)./Ufref{1}(:,ind2a)...
%           + Ufref{5}(:,ind2b)./Ufref{1}(:,ind2b))/2;

tmp1 = Uf(5,ind1a)./Uf(1,ind1a)*ones(size(z));
tmp2 = Uf(5,ind1b)./Uf(1,ind1b)*ones(size(z));
tmp = (tmp1+tmp2)/2;
for i = 1:nmo
    ei = 5 + nmo*3 + i;
    tmp1 = tmp1 + Uf(ei,ind1a)./Uf(1,ind1a)*phi{i};
    tmp2 = tmp2 + Uf(ei,ind1b)./Uf(1,ind1b)*phi{i};
end
profmom1 = (tmp1 + tmp2)/2;

figure
plot (profref1,z,'k.','markersize',12)
hold on
plot (profmom1,z,'g-','linewidth',2)
plot (tmp,z,'r-.','linewidth',2)
xlabel('$b$','Interpreter','latex')
ylabel('$\zeta$','Interpreter','latex')
set(gcf,'Position',[100 200 800 400])
set(gca, 'Fontsize', fnt_sz)
legend('Reference','MRSWME','MRSW', 'location','southeast')
pause(.5)
if save_fig == 1
    saveas(gcf,sprintf(fig_fdr+'/b_prof_mo%i_n%i_m%i.png',nmo,n,m))
end