close all; clear all; clc;

%% 
%{
This code presents comparison plots of moment model solutions against 
the reference solution, up to order nmo_max (Fortran code only set up for 
nmo_max <= 3)
Additionally computes and plots L1 error vs M between reference solution 
and moment models

Example 2: 
    Linear case:    n = 200
                    m = 100
                    nmo_max = 3
                    run_ex = "Error_Test_Linear";
                    tfdr = "/t2/"; 

    Quadratic case: n = 200
                    m = 100
                    nmo_max = 3
                    run_ex = "Error_Test_Quadratic";
                    tfdr = "/t2/"; 

Example 3:          n = 1000
                    m = 100
                    nmo_max = 3
                    run_ex = "Low_R_wB"
                    tfdr = "/t5/" OR tfdr = "/t10/"

Example 4:          n = 1000
                    m = 100
                    nmo_max = 3
                    run_ex = "Mid_R_wB"
                    tfdr = "/t5/" OR tfdr = "/t10/"
%}

%%

tic

global n m nmo

n = 1000; % Number of cells in y
m = 100; % number of cells in zeta
nmo_max = 3; % number of moments you want to compare: 0 to nmo_max

main_fdr = "../1D/"; % Folder for moment simulations before "Results"
main_ref = "../1D/2D_Ref/"; % Folder for reeference solutions before "Results"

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
%run_ex = "Error_Test_Quadratic";

%run_ref = "Smooth_Bump_wB";
run_ref = run_ex;

% Timeslice folder
tfdr = "/t10/"; 

% Figure Options 
save_fig = 0; %Set to 1 to save figures

fig_pos = [200 100 800 600]; % Figure position and size
fnt_sz = 20; % Axis font size
ttl_sz = 24; % title font size, 0.1 Hides the titles well

% Folders
data_fdr = "Results/" + run_ex; % Location of simulation output
fig_fdr = main_fdr+"Figures/"+run_ex + "/"; % Location for saved figures
fdr = code_type+data_fdr;

fdr_ref = main_ref + "Results/"+ run_ref;
if run_ex == "Error_Test_Linear" || run_ex == "Error_Test_Quadratic"
    fdr_ref = main_ref + "Results/"+ "Smooth_Bump_wB";
end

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

nmo = 0;
if run_ex == "Error_Test_Linear"
    nmo = 1;
elseif run_ex == "Error_Test_Quadratic"
    nmo = 2;
elseif run_ex == "Error_Test_Cubic"
    nmo = 3;
end

[x,z,tref,U0ref,Ufref,Dm0ref, Dmfref, hB] = ref_read_Tf_data(fdr_ref,tfdr);


%% Compute Ref average
Ufavg = zeros(5, n);
U0avg = Ufavg;
for i = 1:n
    for vi = 1:5
        U0avg(vi,i) = sum(U0ref{vi}(:,i))/m;
        Ufavg(vi,i) = sum(Ufref{vi}(:,i))/m;
    end
end

%% plotting 

% h comparison ----------------------------------
%ll{1} = "$h(t = 0,y)$";
ll{1} = "Reference";
fg = figure;
%plot(x,U0{1}(1,:)+Z','k--','linewidth',2)
plot(x,Ufavg(1,:)+hB','k.','markersize',12)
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
    
    if (run_ex == "Low_R_wB" & nmo == 2 )
        disp(' ')
    elseif run_ex == "Error_Test_Quadratic" && nmo == 3 ...
            || run_ex == "Error_Test_Quadratic" && nmo == 1
        plot(x,Uf{nmo+1}(1,:)+Z',...
            '.','markersize',7,...
            'color',lnco)
        ll{nmo+2} = sprintf("$M = %i$", nmo);
    else
        plot(x,Uf{nmo+1}(1,:)+Z','.-','linewidth',1.5,...
            'color',lnco)
        ll{nmo+2} = sprintf("$M = %i$", nmo);
    end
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
if run_ex == "Low_R_wB" 
    lgd = legend(ll{[1:3,5]},'interpreter','latex');
    ylim([.97,1.03])
else
    lgd = legend(ll{:},'interpreter','latex');
end

if run_ref == "Smooth_Bump_wB"
    ylim([1,1.2])
    lgd.Location = 'south';
end
if run_ref == "Mid_R_wB" 
    ylim([.8,1.2])
    if tfdr =="/t10/"
        lgd.Location = 'south';
    end
end
pause(.5)
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'h_moment_comp_n%i_nmo%i.png',n,nmo_max))
end


% u comparison ----------------------------------
%ll{1} = "$u(t = 0,y)$";
ll{1} = "Reference";
fg = figure; 
%plot(x,U0{1}(2,:)./U0{1}(1,:),'k--','linewidth',2)
plot(x,Ufavg(2,:)./Ufavg(1,:),'k.','markersize',12)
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
    if (run_ex == "Low_R_wB" & nmo == 2 )
        disp(' ')
    elseif run_ex == "Error_Test_Quadratic" && nmo == 3 ...
            || run_ex == "Error_Test_Quadratic" && nmo == 1
        plot(x,Uf{nmo+1}(2,:)./Uf{nmo+1}(1,:),...
            '.','markersize',7,...
            'color',lnco)
        ll{nmo+2} = sprintf("$M = %i$", nmo);
    else
        plot(x,Uf{nmo+1}(2,:)./Uf{nmo+1}(1,:),...
            '.-','linewidth',1.5,...
            'color',lnco)
        ll{nmo+2} = sprintf("$M = %i$", nmo);
    end
end
set(gca, 'Fontsize', fnt_sz)
title("$u_m$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
if run_ex == "Low_R_wB" 
    lgd = legend(ll{[1:3,5]},'interpreter','latex');
    ylim([-.03,.08])
else
    lgd = legend(ll{:},'interpreter','latex');
end
if run_ex == "Smooth_Bump_wzf_wB" ...
        || run_ex == "Smooth_Bump_wzf"
    lgd.Location = 'southeast';
end
if run_ref == "Mid_R_wB" 
    ylim([-.5,.8])
    if tfdr =="/t10/"
        lgd.Location = 'northeast';
    end
end
pause(.5)
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'u_moment_comp_n%i_nmo%i.png',n,nmo_max))
end

% v comparison ----------------------------------
%ll{1} = "$v(t = 0,y)$";
ll{1} = "Reference";
fg = figure; 
%plot(x,U0{1}(3,:)./U0{1}(1,:),'k--','linewidth',2)
plot(x,Ufavg(3,:)./Ufavg(1,:),'k.','markersize',12)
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
    if (run_ex == "Low_R_wB" & nmo == 2 )
        disp(' ')
    elseif run_ex == "Error_Test_Quadratic" && nmo == 3 ...
            || run_ex == "Error_Test_Quadratic" && nmo == 1
        plot(x,Uf{nmo+1}(3,:)./Uf{nmo+1}(1,:),...
            '.','markersize',7,...
            'color',lnco)
        ll{nmo+2} = sprintf("$M = %i$", nmo);
    else
        plot(x,Uf{nmo+1}(3,:)./Uf{nmo+1}(1,:),...
            '.-','linewidth',1.5,...
            'color',lnco)
        ll{nmo+2} = sprintf("$M = %i$", nmo);
    end
end
set(gca, 'Fontsize', fnt_sz)
title("$v_m$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
if run_ex == "Low_R_wB" 
    lgd = legend(ll{[1:3,5]},'interpreter','latex');
    ylim([-.03,.04])
else
    lgd = legend(ll{:},'interpreter','latex');
end
if run_ex == "Mid_R_wB"
    lgd.Location = 'southeast';
    ylim([-.3,.3])
elseif run_ref == "Smooth_Bump_wB"
    ylim([0,.5])
    lgd.Location = 'southeast';
end
if run_ref == "Mid_R_wB" && tfdr =="/t10/"
    lgd.Location = 'south';
end
pause(.5)
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'v_moment_comp_n%i_nmo%i.png',n,nmo_max))
end


% a comparison ----------------------------------
%ll{1} = "$a(t = 0,y)$";
ll{1} = "Reference";
fg = figure;
%plot(x,U0{1}(4,:)./U0{1}(1,:),'k--','linewidth',2)
plot(x,Ufavg(4,:)./Ufavg(1,:),'k.','markersize',12)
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
    if (run_ex == "Low_R_wB" & nmo == 2 )
        disp(' ')
    elseif run_ex == "Error_Test_Quadratic" && nmo == 3 ...
            || run_ex == "Error_Test_Quadratic" && nmo == 1
        plot(x,Uf{nmo+1}(4,:)./Uf{nmo+1}(1,:),...
            '.','markersize',7,...
            'color',lnco)
        ll{nmo+2} = sprintf("$M = %i$", nmo);
    else
        plot(x,Uf{nmo+1}(4,:)./Uf{nmo+1}(1,:),...
            '.-','linewidth',1.5,...
            'color',lnco)
        ll{nmo+2} = sprintf("$M = %i$", nmo);
    end
end
set(gca, 'Fontsize', fnt_sz)
title("$a_m$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
if run_ex == "Low_R_wB" 
    lgd = legend(ll{[1:3,5]},'interpreter','latex');
    ylim([-.04,.04])
else
    lgd = legend(ll{:},'interpreter','latex');
end
if run_ex == "Mid_R_wB" 
    lgd.Location = 'southeast';
    ylim([-.4,.45])
elseif run_ex == "Smooth_Bump_wzf_wB"
    lgd.Location = 'southwest';
end
if run_ref == "Mid_R_wB" && tfdr =="/t10/"
    lgd.Location = 'south';
end
pause(.5)
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'a_moment_comp_n%i_nmo%i.png',n,nmo_max))
end

% b comparison ---------------------------------
%ll{1} = "$b(t = 0,y)$";
% ll{1} = "Reference";
% figure 
% %plot(x,U0{1}(5,:)./U0{1}(1,:),'k--','linewidth',2)
% plot(x,Ufavg(5,:)./Ufavg(1,:),'k.','markersize',12)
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
%     if (run_ex == "Low_R_wB" & nmo == 2 )
%         disp(' ')
%     else
%         plot(x,Uf{nmo+1}(5,:)./Uf{nmo+1}(1,:),...
%             '.-','linewidth',1.5,...
%             'color',lnco)
%         ll{nmo+2} = sprintf("$M = %i$", nmo);
%     end
% end
% set(gca, 'Fontsize', fnt_sz)
% title("$b$", "Interpreter", "Latex",'fontsize',ttl_sz)
% box on
% xlabel("$y$",'interpreter', 'latex')
% set(gcf,'Position',fig_pos)
% if run_ex == "Low_R_wB" 
%     lgd = legend(ll{[1:3,5]},'interpreter','latex');
% else
%     lgd = legend(ll{:},'interpreter','latex');
% end

%% Initial profiles on zeta
zeta = linspace(0,1,100);
phi{1} = ones(size(zeta)) - 2*zeta;
phi{2} = ones(size(zeta)) - 6*zeta + 6*zeta.^2;
phi{3} = ones(size(zeta)) - 12*zeta + 30*zeta.^2 - 20*zeta.^3;

%ind1 = find(max(U0{1}(1,:)) == U0{1}(1,:));
%ind1 = ind1(1);
ind1 = find(abs(x -(-0.4-dx/2))<1e-15);
if run_ex == "Low_R_wB" || run_ex == "Mid_R_wB"
    ind1 = find(abs(x -(3-dx/2))<1e-15);
end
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

fg = figure;
ll{1} = "Reference";
vtmpref = Ufref{3}(:,ind1)./Ufref{1}(:,ind1);
plot(vtmpref, zeta,'k.','markersize',12)
hold on 
vtmp = Uf{1}(3,ind1)./Uf{1}(1,ind1)*ones(size(zeta));
%hold on
for nmo = 0:nmo_max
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
    if run_ex == "Error_Test_Quadratic" && nmo == 3 ...
            || run_ex == "Error_Test_Quadratic" && nmo == 1 ...
            || run_ex == "Mid_R_wB" && nmo == 2
        plot(vtmp, zeta,'--','linewidth',2, 'color',lnco)
    else
        if (run_ex == "Low_R_wB" & nmo == 2 )
            disp(' ')
        else
            plot(vtmp, zeta,'linewidth',2, 'color',lnco)
        end
    end
    %pause
    ll{nmo+2} = sprintf("$M = %i$", nmo);
end
if run_ex == "Low_R_wB" 
    lgd = legend(ll{[1:3,5]},'interpreter','latex');
    if tfdr == "/t10/"
        lgd.Location = 'southeast';
    else
        lgd.Location = 'southwest';
    end
    xlim([-.2,.3])
else
    lgd = legend(ll{:},'interpreter','latex');
    lgd.Location = 'west';
    if run_ex == "Mid_R_wB" 
        xlim([-.2,.3])
        lgd.Location = 'northwest';
    end
end
set(gca, 'Fontsize', fnt_sz)
box on 
%lgd.Location = 'west';
xlabel('$v$','Interpreter','latex')
ylabel('$\zeta$','Interpreter','latex')
set(gcf,'Position',[450 450 800 400])
pause(1)
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'v_profile_comp_n%i_nmo%i.png',n,nmo_max))
end

%%

fg = figure;
ll{1} = "Reference";
btmpref = Ufref{5}(:,ind1)./Ufref{1}(:,ind1);
plot(btmpref, zeta,'k.','markersize',12)
hold on 
btmp = Uf{1}(5,ind1)./Uf{1}(1,ind1)*ones(size(zeta));
%hold on
for nmo = 0:nmo_max
    btmp = Uf{nmo+1}(5,ind1)./Uf{nmo+1}(1,ind1)...
        *ones(size(zeta));
    for nn = 1:nmo
        ei = 5+3*nmo+nn;
        btmp = btmp + Uf{nmo+1}(ei,ind1)...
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
    
    if run_ex == "Error_Test_Quadratic" && nmo == 3 ...
            || run_ex == "Error_Test_Quadratic" && nmo == 1 ...
            || run_ex == "Mid_R_wB" && nmo == 2
        plot(btmp, zeta,'--','linewidth',2, 'color',lnco)
    else
        if (run_ex == "Low_R_wB" & nmo == 2 )
            disp(' ')
        else
            plot(btmp, zeta,'linewidth',2, 'color',lnco)
        end
    end
    %pause
    ll{nmo+2} = sprintf("$M = %i$", nmo);
end
if run_ex == "Low_R_wB" 
    lgd = legend(ll{[1:3,5]},'interpreter','latex');
    lgd.Location = 'southeast';
    if tfdr == "/t5/"
        lgd.Location = 'southwest';
    end
    xlim([.097,.101])
else
    lgd = legend(ll{:},'interpreter','latex');
    lgd.Location = 'southeast';
    if run_ex == "Mid_R_wB" 
        xlim([1.055,1.105])
        if tfdr == "/t10/"
            lgd.Location = 'southwest';
        end
    end
end
set(gca, 'Fontsize', fnt_sz)
box on 
%lgd.Location = 'southeast';
if run_ex == "Error_Test_Quadratic"
    lgd.Location = 'west';
end
xlabel('$b$','Interpreter','latex')
ylabel('$\zeta$','Interpreter','latex')
set(gcf,'Position',[450 450 800 400])
pause(.5)
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'b_profile_comp_n%i_nmo%i.png',n,nmo_max))
end

%% Compute L1 errors
err = zeros(5,nmo_max+1);
% Mean value errors
for nmo = 0:nmo_max
    err(1,nmo+1) = norm(Uf{nmo+1}(1,:) - Ufavg(1,:),1)...
                    /norm(Ufavg(1,:),1);
    for vi = 2:5
        err(vi,nmo+1) = norm(Uf{nmo+1}(vi,:)./Uf{nmo+1}(1,:)...
                       - Ufavg(vi,:)./Ufavg(1,:),1)...
                       /norm(Ufavg(vi,:)./Ufavg(1,:),1);
    end
end

fg = figure;
for vi = 1:2:5
    semilogy(0:3, err(vi,:), '*-','linewidth', 2 )
    hold on
end
xlabel('$M$','interpreter','latex')
ylabel('$L^1$ error', 'interpreter','latex')
lgd = legend('$\|h - h^{\rm ref}\|$', '$\|v_m - v_m^{\rm ref}\|$',...
        '$\|b_m - b_m^{\rm ref}\|$','interpreter','latex');

set(gca, 'Fontsize', fnt_sz)
box on 
xticks(0:3)

set(gcf,'Position',fig_pos)
if run_ex == "Mid_R_wB"
    lgd.Location = "east";
end
pause(.5)
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'error_overM_n%i_nmo%i.png',n,nmo_max))
end

