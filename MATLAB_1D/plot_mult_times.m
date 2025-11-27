close all; clear all; clc; 

% Solution of single moment model - not used in paper

%%

tic

global n nmo

n = 1000;
nmo = 0;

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

% Timeslice folder
tfdr = "/t10/";
endflag = 0; % set to 1 to only show final time

% Figure Options 
save_fig = 0;
plotmoments = 0;

fig_pos = [200 100 600 600];
fnt_sz = 20;
ttl_sz = 24; % 0.1 Hides the titles well

% Folders
data_fdr = "Results/" + run_ex;
fig_fdr = main_fdr+"Figures/"+run_ex;
fdr = code_type+data_fdr;

%% Reading data
% data
[x,t,U0,Uf,Dm0, Dmf, Z] = read_Tf_data(fdr,tfdr);

dx = x(2)-x(1);
x0 = x(1)-dx/2;
xN = x(end)+dx/2;

%% Plotting

% h plot-----------------------------------------
figure
plot(x,U0(1,:)+Z','k--','linewidth',2)
hold on 
plot(x,Uf(1,:)+Z','b.-','linewidth',1.5)
%plot(x,Z','k-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
if max(abs(Z))<1e-10
    title("$h$", "Interpreter", "Latex",'fontsize',ttl_sz)
else
    title("$h+Z$", "Interpreter", "Latex",'fontsize',ttl_sz)
end
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)

% u plot-----------------------------------------
figure
plot(x,U0(2,:)./U0(1,:),'k--','linewidth',2)
hold on 
plot(x,Uf(2,:)./Uf(1,:),'b.-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
title("$u$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)

% v plot-----------------------------------------
figure
plot(x,U0(3,:)./U0(1,:),'k--','linewidth',2)
hold on 
plot(x,Uf(3,:)./Uf(1,:),'b.-','linewidth',1.5)
set(gca, 'Fontsize',  fnt_sz)
title("$v$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)

% a plot-----------------------------------------
figure
plot(x,U0(4,:)./U0(1,:),'k--','linewidth',2)
hold on 
plot(x,Uf(4,:)./Uf(1,:),'b.-','linewidth',1.5)
set(gca, 'Fontsize', fnt_sz)
title("$a$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)

% b plot-----------------------------------------
% figure
% plot(x,U0(5,:)./U0(1,:),'k--','linewidth',2)
% hold on 
% plot(x,Uf(5,:)./Uf(1,:),'b.-','linewidth',2)
% set(gca, 'Fontsize', fnt_sz)
% title("$b$", "Interpreter", "Latex",'fontsize',ttl_sz)
% box on
% xlabel("$y$",'interpreter', 'latex')
% set(gcf,'Position',fig_pos)

%% Moment plotting

if (plotmoments == 1) && nmo > 0 
    for i = 1:nmo
        % Alpha moments -------------------------
        figure
        plot(x,U0(5+i,:)./U0(1,:),'k--','linewidth',2)
        hold on 
        plot(x,Uf(5+i,:)./Uf(1,:),'b.-','linewidth',1.5)
        set(gca, 'Fontsize', fnt_sz)
        title("$\alpha"+sprintf("_%i$",i),...
            "Interpreter", "Latex",'fontsize',ttl_sz)
        box on
        xlabel("$y$",'interpreter', 'latex')
        set(gcf,'Position',fig_pos)
    end

    for i = 1:nmo
        % Beta moments --------------------------
        figure
        plot(x,U0(5+nmo+i,:)./U0(1,:),'k--','linewidth',2)
        hold on 
        plot(x,Uf(5+nmo+i,:)./Uf(1,:),'b.-','linewidth',1.5)
        set(gca, 'Fontsize', fnt_sz)
        title("$\beta"+sprintf("_%i$",i),...
            "Interpreter", "Latex",'fontsize',ttl_sz)
        box on
        xlabel("$y$",'interpreter', 'latex')
        set(gcf,'Position',fig_pos)
    end

    for i = 1:nmo

        % Gamma moments -------------------------
        figure
        plot(x,U0(5+2*nmo+i,:)./U0(1,:),'k--','linewidth',2)
        hold on 
        plot(x,Uf(5+2*nmo+i,:)./Uf(1,:),'b.-','linewidth',1.5)
        set(gca, 'Fontsize', fnt_sz)
        title("$\gamma"+sprintf("_%i$",i),...
            "Interpreter", "Latex",'fontsize',ttl_sz)
        box on
        xlabel("$y$",'interpreter', 'latex')
        set(gcf,'Position',fig_pos)
    end

    for i = 1:nmo

        % Eta moments ---------------------------
        figure
        plot(x,U0(5+3*nmo+i,:)./U0(1,:),'k--','linewidth',2)
        hold on 
        plot(x,Uf(5+3*nmo+i,:)./Uf(1,:),'b.-','linewidth',1.5)
        set(gca, 'Fontsize', fnt_sz)
        title("$\eta"+sprintf("_%i$",i),...
            "Interpreter", "Latex",'fontsize',ttl_sz)
        box on
        xlabel("$y$",'interpreter', 'latex')
        set(gcf,'Position',fig_pos)

    end
end

%% Dm plotting
figure
plot(x,Dm0(1,:),'k--','linewidth',2)
hold on 
plot(x,Dmf(1,:),'b.-','linewidth',2)
set(gca, 'Fontsize', fnt_sz)
title("$(hb)_y$", "Interpreter", "Latex",'fontsize',ttl_sz)
box on
xlabel("$y$",'interpreter', 'latex')
set(gcf,'Position',fig_pos)


%% Initial profiles 
%U0 = U0';
% zeta = linspace(0,1,100);
% phi{1} = ones(size(zeta)) - 2*zeta;
% phi{2} = ones(size(zeta)) - 6*zeta + 6*zeta.^2;
% phi{3} = ones(size(zeta)) - 12*zeta + 30*zeta.^2 - 20*zeta.^3;
% xmesh = zeros(length(zeta),length(x));
% zmesh = xmesh;
% u2D0 = xmesh;
% v2D0 = xmesh;
% a2D0 = xmesh;
% hb2D0 = xmesh;
% for i = 1:length(zeta)
%     xmesh(i,:) = x;
% end
% for i = 1:length(x)
%     z = zeta*U0(1,i);
%     zmesh(:,i) = z; 
%     u2D0(:,i) = U0(2,i)/U0(1,i);
%     v2D0(:,i) = U0(3,i)/U0(1,i);
%     a2D0(:,i) = U0(4,i)/U0(1,i);
%     hb2D0(:,i) = U0(5,i);
%     if nmo == 1
%         u2D0(:,i) = u2D0(:,i)+U0(6,i)/U0(1,i)*phi{1};
%         v2D0(:,i) = v2D0(:,i)+U0(7,i)/U0(1,i)*phi{1};
%         a2D0(:,i) = a2D0(:,i)+U0(8,i)/U0(1,i)*phi{1};
%         hb2D0(:,i) = hb2D0(:,i)+U0(9,i)*phi{1};
%     elseif nmo == 2
%         u2D0(:,i) = u2D0(:,i)+U0(6,i)/U0(1,i)*phi{1}'...
%                            +U0(7,i)/U0(1,i)*phi{2}';
%         v2D0(:,i) = v2D0(:,i)+U0(8,i)/U0(1,i)*phi{1}'...
%                            +U0(9,i)/U0(1,i)*phi{2}';
%         a2D0(:,i) = a2D0(:,i)+U0(10,i)/U0(1,i)*phi{1}'...
%                            +U0(11,i)/U0(1,i)*phi{2}';
%         hb2D0(:,i) = hb2D0(:,i)+U0(12,i)*phi{1}'+U0(13,i)*phi{2}';
%     elseif nmo == 3
%         u2D0(:,i) = u2D0(:,i)+U0(6,i)/U0(1,i)*phi{1}'...
%                            +U0(7,i)/U0(1,i)*phi{2}'...
%                            +U0(8,i)/U0(1,i)*phi{3}';
%         v2D0(:,i) = v2D0(:,i)+U0(9,i)/U0(1,i)*phi{1}'...
%                            +U0(10,i)/U0(1,i)*phi{2}'...
%                            +U0(11,i)/U0(1,i)*phi{3}';
%         a2D0(:,i) = a2D0(:,i)+U0(12,i)/U0(1,i)*phi{1}'...
%                            +U0(13,i)/U0(1,i)*phi{2}'...
%                            +U0(14,i)/U0(1,i)*phi{3}';
%         hb2D0(:,i) = hb2D0(:,i)+U0(15,i)*phi{1}'...
%                            +U0(16,i)*phi{2}'...
%                            +U0(17,i)*phi{3}';
%     end
% end
% figure
% surf(xmesh,zmesh,u2D0)
% shading interp
% %view(0,90)
% xlabel('y')
% ylabel('z')
% title('u')
% colorbar
% colormap(jet)
% % 
% figure
% surf(xmesh,zmesh,v2D0)
% shading interp
% xlabel('y')
% ylabel('z')
% title('v')
% colorbar
% colormap(jet)
% 
% figure
% surf(xmesh,zmesh,a2D0)
% shading interp
% xlabel('y')
% ylabel('z')
% title('a')
% colorbar
% colormap(jet)
% 
% figure
% surf(xmesh,zmesh,hb2D0)
% shading interp
% xlabel('y')
% ylabel('z')
% title('hb')
% colorbar
% colormap(jet)

%% 2D plotting 
zeta = linspace(0,1,100);
phi{1} = ones(size(zeta)) - 2*zeta;
phi{2} = ones(size(zeta)) - 6*zeta + 6*zeta.^2;
phi{3} = ones(size(zeta)) - 12*zeta + 30*zeta.^2 - 20*zeta.^3;
xmesh = zeros(length(zeta),length(x));
zmesh = xmesh;
u2D = xmesh;
v2D = xmesh;
a2D = xmesh;
hb2D = xmesh;
for i = 1:length(zeta)
    xmesh(i,:) = x;
end
for i = 1:length(x)
    z = zeta*Uf(1,i)+Z(i);
    zmesh(:,i) = z; 
    u2D(:,i) = Uf(2,i)/Uf(1,i);
    v2D(:,i) = Uf(3,i)/Uf(1,i);
    a2D(:,i) = Uf(4,i)/Uf(1,i);
    hb2D(:,i) = Uf(5,i);
    if nmo == 1
        u2D(:,i) = u2D(:,i)+Uf(6,i)/Uf(1,i)*phi{1}';
        v2D(:,i) = v2D(:,i)+Uf(7,i)/Uf(1,i)*phi{1}';
        a2D(:,i) = a2D(:,i)+Uf(8,i)/Uf(1,i)*phi{1}';
        hb2D(:,i) = hb2D(:,i)+Uf(9,i)*phi{1}';
    elseif nmo == 2
        u2D(:,i) = u2D(:,i)+Uf(6,i)/Uf(1,i)*phi{1}'...
                           +Uf(7,i)/Uf(1,i)*phi{2}';
        v2D(:,i) = v2D(:,i)+Uf(8,i)/Uf(1,i)*phi{1}'...
                           +Uf(9,i)/Uf(1,i)*phi{2}';
        a2D(:,i) = a2D(:,i)+Uf(10,i)/Uf(1,i)*phi{1}'...
                           +Uf(11,i)/Uf(1,i)*phi{2}';
        hb2D(:,i) = hb2D(:,i)+Uf(12,i)*phi{1}'+Uf(13,i)*phi{2}';
    elseif nmo == 3
        u2D(:,i) = u2D(:,i)+Uf(6,i)/Uf(1,i)*phi{1}'...
                           +Uf(7,i)/Uf(1,i)*phi{2}'...
                           +Uf(8,i)/Uf(1,i)*phi{3}';
        v2D(:,i) = v2D(:,i)+Uf(9,i)/Uf(1,i)*phi{1}'...
                           +Uf(10,i)/Uf(1,i)*phi{2}'...
                           +Uf(11,i)/Uf(1,i)*phi{3}';
        a2D(:,i) = a2D(:,i)+Uf(12,i)/Uf(1,i)*phi{1}'...
                           +Uf(13,i)/Uf(1,i)*phi{2}'...
                           +Uf(14,i)/Uf(1,i)*phi{3}';
        hb2D(:,i) = hb2D(:,i)+Uf(15,i)*phi{1}'...
                           +Uf(16,i)*phi{2}'...
                           +Uf(17,i)*phi{3}';
    end
end
% figure
% surf(xmesh,u2D,zmesh)
% shading interp
% %view(0,90)
% xlabel('y')
% ylabel('h')
% title('u')
% colorbar
% colormap(jet)
% % 
% figure
% surf(xmesh,v2D,zmesh)
% shading interp
% xlabel('y')
% ylabel('h')
% title('v')
% colorbar
% colormap(jet)
% 
% figure
% surf(xmesh,a2D, zmesh)
% shading interp
% xlabel('y')
% ylabel('h')
% title('a')
% colorbar
% colormap(jet)
% 
% figure
% surf(xmesh,hb2D, zmesh)
% shading interp
% xlabel('y')
% ylabel('h')
% title('hb')
% colorbar
% colormap(jet)

%% 1D profile slices
%figure



