close all; clear all; clc;

%{
This code presents comparison plots of varying reference solutions
for example - for a single run, this shows the reference solutions for
different profiles, thus showing what we should expect for different cases

    Example 1: %{
This code presents comparison plots of moment model solutions against 
the reference solution, up to order nmo_max (Fortran code only set up for 
nmo_max <= 3)
Additionally computes and plots L1 error vs M between reference solution 
and moment models

Example 1:          n = 200 
                    m = 100
                    nmo_max = 3
                    run_ex = "Smooth_Bump";
                    tfdr = "/t2/"; 

Example 2:          n = 200
                    m = 100
                    nmo_max = 3
                    run_ex = "Smooth_Bump_wB"
                    tfdr = "/t2/"

%}

%%

tic

global n m nmo

n = 200;
m = 100;
nmo_max = 3;

main_fdr = "../1D/";

% Code type if have other versions
code_type = main_fdr + "./";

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
endflag = 0; % set to 1 to only show final time

% Figure Options 
save_fig = 0;

fig_pos = [200 100 800 600];
fnt_sz = 20;
ttl_sz = 24; % 0.1 Hides the titles well

% Folders
data_fdr = "2D_Ref/Results/" + run_ex;
fig_fdr = main_fdr+"Figures/"+run_ex + "/";
fdr = code_type+data_fdr;

%% reading data
for nmo = 0:nmo_max
    [x,z,tref,U0tmp,Uftmp,Dm0tmp, Dmftmp, Z] = ref_read_Tf_data(fdr,tfdr);
    Ufavg = zeros(5, n);
    U0avg = Ufavg;
    for i = 1:n
        for vi = 1:5
            U0avg(vi,i) = sum(U0tmp{vi}(:,i))/m;
            Ufavg(vi,i) = sum(Uftmp{vi}(:,i))/m;
        end
    end
    U0{nmo+1} = U0avg;
    Uf{nmo+1} = Ufavg;
    vtmp{nmo+1} = Uftmp{3}./Uftmp{1};
    vtmp0{nmo+1} = U0tmp{3}./U0tmp{1};
end
dx = x(2)-x(1);
x0 = x(1)-dx/2;
xN = x(end)+dx/2;

%% Averaging 
% for nmo = 0:nmo_max
%     for i = 1:n
%         U0{nmo+1}()
% end

%% plotting 

% h comparison ----------------------------------
ll{1} = "$h(t = 0,y)$";
fg = figure;
%plot(x,U0{1}(1,:)+Z','k--','linewidth',2)
hold on 
for nmo = 0:nmo_max
    if nmo == 0
        lnco = [0 0 1];
        ll{nmo+2} = "Constant";
    elseif nmo == 1
        lnco = [0.4660 0.6740 0.1880];
        ll{nmo+2} = "Linear";
    elseif nmo == 2
        lnco = [1 0 0];
        ll{nmo+2} = "Quadratic";
    elseif nmo == 3
        lnco = [0.9290 0.6940 0.1250];
        ll{nmo+2} = "Cubic";
    end
    plot(x,Uf{nmo+1}(1,:)+Z','.-','linewidth',1.5,...
        'color',lnco)
    %ll{nmo+2} = sprintf("$M = %i$", nmo);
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

if run_ex == "Smooth_Bump" || run_ex == "Smooth_Bump_wB"
    ylim([1,1.2])
    lgd.Location = 'south';
end
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'h_ref_comp_n%i_nmo%i.png',n,nmo_max))
end


% u comparison ----------------------------------
ll{1} = "$u(t = 0,y)$";
fg = figure; 
%plot(x,U0{1}(2,:)./U0{1}(1,:),'k--','linewidth',2)
hold on 
for nmo = 0:nmo_max
    if nmo == 0
        lnco = [0 0 1];
        ll{nmo+2} = "Constant";
    elseif nmo == 1
        lnco = [0.4660 0.6740 0.1880];
        ll{nmo+2} = "Linear";
    elseif nmo == 2
        lnco = [1 0 0];
        ll{nmo+2} = "Quadratic";
    elseif nmo == 3
        lnco = [0.9290 0.6940 0.1250];
        ll{nmo+2} = "Cubic";
    end
    plot(x,Uf{nmo+1}(2,:)./Uf{nmo+1}(1,:),...
        '.-','linewidth',1.5,...
        'color',lnco)
    %ll{nmo+2} = sprintf("$M = %i$", nmo);
end
set(gca, 'Fontsize', fnt_sz)
title("$u_m$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
lgd = legend(ll{2:end},'interpreter','latex');
if run_ex == "Smooth_Bump_wzf_wB" ...
        || run_ex == "Smooth_Bump_wzf"
    lgd.Location = 'southeast';
end
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'u_ref_comp_n%i_nmo%i.png',n,nmo_max))
end

% v comparison ----------------------------------
ll{1} = "$v(t = 0,y)$";
fg = figure; 
%plot(x,U0{1}(3,:)./U0{1}(1,:),'k--','linewidth',2)
hold on 
for nmo = 0:nmo_max
    if nmo == 0
        lnco = [0 0 1];
        ll{nmo+2} = "Constant";
    elseif nmo == 1
        lnco = [0.4660 0.6740 0.1880];
        ll{nmo+2} = "Linear";
    elseif nmo == 2
        lnco = [1 0 0];
        ll{nmo+2} = "Quadratic";
    elseif nmo == 3
        lnco = [0.9290 0.6940 0.1250];
        ll{nmo+2} = "Cubic";
    end
    plot(x,Uf{nmo+1}(3,:)./Uf{nmo+1}(1,:),...
        '.-','linewidth',1.5,...
        'color',lnco)
    %ll{nmo+2} = sprintf("$M = %i$", nmo);
end
set(gca, 'Fontsize', fnt_sz)
title("$v_m$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
lgd = legend(ll{2:end},'interpreter','latex');
if run_ex == "Mid_R_wB"
    lgd.Location = 'southeast';
elseif run_ex == "Smooth_Bump"
    ylim([.05,.45])
    lgd.Location = 'southeast';
elseif run_ex == "Smooth_Bump_wB"
    ylim([0,.5])
    lgd.Location = 'southeast';
end
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'v_ref_comp_n%i_nmo%i.png',n,nmo_max))
end


% a comparison ----------------------------------
ll{1} = "$a(t = 0,y)$";
fg = figure;
%plot(x,U0{1}(4,:)./U0{1}(1,:),'k--','linewidth',2)
hold on 
for nmo = 0:nmo_max
    if nmo == 0
        lnco = [0 0 1];
        ll{nmo+2} = "Constant";
    elseif nmo == 1
        lnco = [0.4660 0.6740 0.1880];
        ll{nmo+2} = "Linear";
    elseif nmo == 2
        lnco = [1 0 0];
        ll{nmo+2} = "Quadratic";
    elseif nmo == 3
        lnco = [0.9290 0.6940 0.1250];
        ll{nmo+2} = "Cubic";
    end
    plot(x,Uf{nmo+1}(4,:)./Uf{nmo+1}(1,:),...
        '.-','linewidth',1.5,...
        'color',lnco)
    %ll{nmo+2} = sprintf("$M = %i$", nmo);
end
set(gca, 'Fontsize', fnt_sz)
title("$a_m$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
lgd = legend(ll{2:end},'interpreter','latex');
if run_ex == "Mid_R_wB"
    lgd.Location = 'southeast';
elseif run_ex == "Smooth_Bump_wzf_wB"
    lgd.Location = 'southwest';
end
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'a_ref_comp_n%i_nmo%i.png',n,nmo_max))
end

% b comparison ---------------------------------
ll{1} = "$b(t = 0,y)$";
figure 
%plot(x,U0{1}(5,:)./U0{1}(1,:),'k--','linewidth',2)
hold on 
for nmo = 0:nmo_max
    if nmo == 0
        lnco = [0 0 1];
        ll{nmo+2} = "Constant";
    elseif nmo == 1
        lnco = [0.4660 0.6740 0.1880];
        ll{nmo+2} = "Linear";
    elseif nmo == 2
        lnco = [1 0 0];
        ll{nmo+2} = "Quadratic";
    elseif nmo == 3
        lnco = [0.9290 0.6940 0.1250];
        ll{nmo+2} = "Cubic";
    end
    plot(x,Uf{nmo+1}(5,:)./Uf{nmo+1}(1,:),...
        '.-','linewidth',1.5,...
        'color',lnco)
    %ll{nmo+2} = sprintf("$M = %i$", nmo);
end
set(gca, 'Fontsize', fnt_sz)
title("$b_m$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)
legend(ll{2:end},'interpreter','latex')


%% Initial profiles on zeta


%ind1 = find(max(U0{1}(1,:)) == U0{1}(1,:));
%ind1 = ind1(1);
ind1 = find(abs(x -(-0.4-dx/2))<1e-15);
figure
for nmo = 0:nmo_max
    if nmo == 0
        lnco = [0 0 1];
        ll{nmo+1} = "Constant";
    elseif nmo == 1
        lnco = [0.4660 0.6740 0.1880];
        ll{nmo+1} = "Linear";
    elseif nmo == 2
        lnco = [1 0 0];
        ll{nmo+1} = "Quadratic";
    elseif nmo == 3
        lnco = [0.9290 0.6940 0.1250];
        ll{nmo+1} = "Cubic";
    end
    hold on
    plot(vtmp0{nmo+1}(:,ind1), z,'linewidth',1.5, 'color',lnco)
    %ll{nmo+1} = sprintf("$M = %i$", nmo);
end
lgd = legend(ll{:},'interpreter','latex');
set(gca, 'Fontsize', fnt_sz)
box on 
lgd.Location = 'west';
xlabel('$v$','Interpreter','latex')
ylabel('$\zeta$','Interpreter','latex')
set(gcf,'Position',[450 450 600 300])
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'v0_ref_prof_n%i_nmo%i.png',n,nmo_max))
end

figure
for nmo = 0:nmo_max
    if nmo == 0
        lnco = [0 0 1];
        ll{nmo+1} = "Constant";
    elseif nmo == 1
        lnco = [0.4660 0.6740 0.1880];
        ll{nmo+1} = "Linear";
    elseif nmo == 2
        lnco = [1 0 0];
        ll{nmo+1} = "Quadratic";
    elseif nmo == 3
        lnco = [0.9290 0.6940 0.1250];
        ll{nmo+1} = "Cubic";
    end
    hold on
    plot(vtmp{nmo+1}(:,ind1), z,'linewidth',1.5, 'color',lnco)
    %ll{nmo+1} = sprintf("$M = %i$", nmo);
end
lgd = legend(ll{:},'interpreter','latex');
set(gca, 'Fontsize', fnt_sz)
box on 
lgd.Location = 'west';
xlabel('$v$','Interpreter','latex')
ylabel('$\zeta$','Interpreter','latex')
set(gcf,'Position',[450 450 600 300])
if save_fig == 1
    saveas(fg,sprintf(...
        fig_fdr+'v_ref_prof_n%i_nmo%i.png',n,nmo_max))
end



