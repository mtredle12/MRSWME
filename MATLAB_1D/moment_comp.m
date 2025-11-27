close all; clear all; clc;

% Compares different moment simulations - not used in paper

%%

tic

global n nmo

n = 1000;
nmo_max = 3;

main_fdr = "../1D/";

% Code type if have other versions
code_type = main_fdr + "./";

% Example to plot
%run_ex = "Low_R_wB";
run_ex = "Mid_R_wB";
%run_ex = "Smooth_Bump";
%run_ex = "Smooth_Bump_wB";
%run_ex = "RP_noB";
%run_ex = "RP_wB";
%run_ex = "Smooth_Bump_wzf";
%run_ex = "Smooth_Bump_wzf_wB";
%run_ex = "Error_Test_Linear";

% Timeslice folder
tfdr = "/t10/";
endflag = 0; % set to 1 to only show final time

% Figure Options 
save_fig = 0;
plotmoments = 1;

fig_pos = [200 100 800 600];
fnt_sz = 20;
ttl_sz = 24; % 0.1 Hides the titles well

% Folders
data_fdr = "Results/" + run_ex;
fig_fdr = main_fdr+"Figures/"+run_ex + "/";
fdr = code_type+data_fdr;

%% reading data
for nmo = 0:nmo_max
    [x,t,U0tmp,Utmp,Dm0tmp, Dmtmp, Z] = read_Tf_data(fdr,tfdr);
    U0{nmo+1} = U0tmp;
    Dm0{nmo+1} = Dm0tmp;
    Uf{nmo+1} = Utmp;
    Dmf{nmo+1} = Dmtmp;
end
dx = x(2)-x(1);
x0 = x(1)-dx/2;
xN = x(end)+dx/2;

%% plotting 

% h comparison ----------------------------------
ll{1} = "$h(t = 0,y)$";
fg = figure;
%plot(x,U0{1}(1,:)+Z','k--','linewidth',2)
hold on 
for nmo = 0:nmo_max
    if nmo == 0
        lnco = [0 0 1];
    elseif nmo == 1
        lnco = [0.4660 0.6740 0.1880];
    elseif nmo == 2
        lnco = [1 0 0];
    elseif nmo == 3
        lnco = [0.9290 0.6940 0.1250];
    end
    plot(x,Uf{nmo+1}(1,:)+Z','.-','linewidth',1.5,...
        'color',lnco)
    ll{nmo+2} = sprintf("$M = %i$", nmo);
end
set(gca, 'Fontsize', fnt_sz)
if max(abs(Z))<1e-10
    title("$h$", "Interpreter", "Latex",'fontsize',ttl_sz)
else
    title("$h+Z$", "Interpreter", "Latex",'fontsize',ttl_sz)
end
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
lgd = legend(ll{2:end},'interpreter','latex');

if run_ex == "Smooth_Bump"
    ylim([1,1.2])
    lgd.Location = 'south';
end
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'h_moment_comp_n%i_nmo%i.png',n,nmo_max))
end


% u comparison ----------------------------------
ll{1} = "$u(t = 0,y)$";
fg = figure; 
plot(x,U0{1}(2,:)./U0{1}(1,:),'k--','linewidth',2)
hold on 
for nmo = 0:nmo_max
    if nmo == 0
        lnco = [0 0 1];
    elseif nmo == 1
        lnco = [0.4660 0.6740 0.1880];
    elseif nmo == 2
        lnco = [1 0 0];
    elseif nmo == 3
        lnco = [0.9290 0.6940 0.1250];
    end
    plot(x,Uf{nmo+1}(2,:)./Uf{nmo+1}(1,:),...
        '.-','linewidth',1.5,...
        'color',lnco)
    ll{nmo+2} = sprintf("$M = %i$", nmo);
end
set(gca, 'Fontsize', fnt_sz)
title("$u$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
lgd = legend(ll{:},'interpreter','latex');
if run_ex == "Smooth_Bump_wzf_wB" ...
        || run_ex == "Smooth_Bump_wzf"
    lgd.Location = 'southeast';
end
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'u_moment_comp_n%i_nmo%i.png',n,nmo_max))
end

% v comparison ----------------------------------
ll{1} = "$v(t = 0,y)$";
fg = figure; 
%plot(x,U0{1}(3,:)./U0{1}(1,:),'k--','linewidth',2)
hold on 
for nmo = 0:nmo_max
    if nmo == 0
        lnco = [0 0 1];
    elseif nmo == 1
        lnco = [0.4660 0.6740 0.1880];
    elseif nmo == 2
        lnco = [1 0 0];
    elseif nmo == 3
        lnco = [0.9290 0.6940 0.1250];
    end
    plot(x,Uf{nmo+1}(3,:)./Uf{nmo+1}(1,:),...
        '.-','linewidth',1.5,...
        'color',lnco)
    ll{nmo+2} = sprintf("$M = %i$", nmo);
end
set(gca, 'Fontsize', fnt_sz)
title("$v$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
lgd = legend(ll{2:end},'interpreter','latex');
if run_ex == "Mid_R_wB"
    lgd.Location = 'southeast';
elseif run_ex == "Smooth_Bump"
    ylim([.05,.45])
    lgd.Location = 'southeast';
end
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'v_moment_comp_n%i_nmo%i.png',n,nmo_max))
end


% a comparison ----------------------------------
ll{1} = "$a(t = 0,y)$";
fg = figure;
plot(x,U0{1}(4,:)./U0{1}(1,:),'k--','linewidth',2)
hold on 
for nmo = 0:nmo_max
    if nmo == 0
        lnco = [0 0 1];
    elseif nmo == 1
        lnco = [0.4660 0.6740 0.1880];
    elseif nmo == 2
        lnco = [1 0 0];
    elseif nmo == 3
        lnco = [0.9290 0.6940 0.1250];
    end
    plot(x,Uf{nmo+1}(4,:)./Uf{nmo+1}(1,:),...
        '.-','linewidth',1.5,...
        'color',lnco)
    ll{nmo+2} = sprintf("$M = %i$", nmo);
end
set(gca, 'Fontsize', fnt_sz)
title("$a$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
lgd = legend(ll{:},'interpreter','latex');
if run_ex == "Mid_R_wB"
    lgd.Location = 'southeast';
elseif run_ex == "Smooth_Bump_wzf_wB"
    lgd.Location = 'southwest';
end
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'a_moment_comp_n%i_nmo%i.png',n,nmo_max))
end

% b comparison ---------------------------------
% ll{1} = "$b(t = 0,y)$";
% figure 
% plot(x,U0{1}(5,:)./U0{1}(1,:),'k--','linewidth',2)
% hold on 
% for nmo = 0:nmo_max
%     if nmo == 0
%         lnco = [0 0 1];
%     elseif nmo == 1
%         lnco = [0.4660 0.6740 0.1880];
%     elseif nmo == 2
%         lnco = [1 0 0];
%     elseif nmo == 3
%         lnco = [0.9290 0.6940 0.1250];
%     end
%     plot(x,Uf{nmo+1}(5,:)./Uf{nmo+1}(1,:),...
%         '.-','linewidth',1.5,...
%         'color',lnco)
%     ll{nmo+2} = sprintf("$M = %i$", nmo);
% end
% set(gca, 'Fontsize', fnt_sz)
% title("$b$", "Interpreter", "Latex",'fontsize',ttl_sz)
% box on
% xlabel("$y$",'interpreter', 'latex')
% %set(gcf,'Position',fig_pos)
% legend(ll{:},'interpreter','latex')

%% Initial profiles on zeta
zeta = linspace(0,1,100);
phi{1} = ones(size(zeta)) - 2*zeta;
phi{2} = ones(size(zeta)) - 6*zeta + 6*zeta.^2;
phi{3} = ones(size(zeta)) - 12*zeta + 30*zeta.^2 - 20*zeta.^3;

%ind1 = find(max(U0{1}(1,:)) == U0{1}(1,:));
%ind1 = ind1(1);
ind1 = find(abs(x -(-0.4-dx/2))<1e-15);
figure
vtmp = U0{1}(3,ind1)./U0{1}(1,ind1)*ones(size(zeta));
plot(vtmp, zeta,'linewidth',1.5,'color',[0 0 1])
%hold on
for nmo = 1:nmo_max
    vtmp = U0{nmo+1}(3,ind1)./U0{nmo+1}(1,ind1)...
        *ones(size(zeta));
    for nn = 1:nmo
        bi = 5+nmo+nn;
        vtmp = vtmp + U0{nmo+1}(bi,ind1)...
            ./U0{nmo+1}(1,ind1)*phi{nn};
    end
    if nmo == 0
        lnco = [0 0 1];
    elseif nmo == 1
        lnco = [0.4660 0.6740 0.1880];
    elseif nmo == 2
        lnco = [1 0 0];
    elseif nmo == 3
        lnco = [0.9290 0.6940 0.1250];
    end
    hold on
    plot(vtmp, zeta,'linewidth',1.5, 'color',lnco)
    %pause
end
legend('0','1','2','3')


%% End time profile at same slice

figure
vtmp = Uf{1}(3,ind1)./Uf{1}(1,ind1)*ones(size(zeta));
plot(vtmp, zeta,'linewidth',1.5,'color',[0 0 1])
%hold on
for nmo = 1:nmo_max
    vtmp = Uf{nmo+1}(3,ind1)./Uf{nmo+1}(1,ind1)...
        *ones(size(zeta));
    for nn = 1:nmo
        bi = 5+nmo+nn;
        vtmp = vtmp + Uf{nmo+1}(bi,ind1)...
            ./Uf{nmo+1}(1,ind1)*phi{nn};
    end
    if nmo == 0
        lnco = [0 0 1];
    elseif nmo == 1
        lnco = [0.4660 0.6740 0.1880];
    elseif nmo == 2
        lnco = [1 0 0];
    elseif nmo == 3
        lnco = [0.9290 0.6940 0.1250];
    end
    hold on
    plot(vtmp, zeta,'linewidth',1.5, 'color',lnco)
    %pause
end
legend('0','1','2','3')






