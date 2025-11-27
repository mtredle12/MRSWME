close all; clear all; clc; 

% Forms hyperbolicity region for first order system

%% declare b, h, beta, eta values

b = linspace(-2,2,300);
h = 1;
beta = linspace(-4,4,300);
eta = beta;

g = 1;

%% heatmap
heatmap = zeros(length(beta),length(eta),length(b));

for l = 1:length(b)
    %heatmap{l} = zeros(length(beta));
    for k = 1:length(h)
        for i = 1:length(beta)
            for j = 1:length(eta)
                coefvct = [1;
                    0;
                    -3*(3*b(l)^2/(b(l)^2+g*h(k))+1+ 3*beta(i)^2 + eta(j)^2);
                    -72*b(l)*beta(i)*eta(j);
                    27*b(l)^2*(3-beta(i)^2 -3* eta(j)^2)];
                x = roots(coefvct);  
                if max(imag(x)) <1e-12
                    heatmap(i,j,l) = 1;
                end
            end
        end
    end
    disp(l)
end

%% Figures

% for l = 1:length(b)
%     figure
%     pcolor(beta,eta,heatmap{l});
%     shading interp
%     title(sprintf('$b = %i$', b(l)),...
%         "FontSize",20,'interpreter','latex')
%     caxis([0,1])
%     colormap jet
% end

[be,ee,bb] = meshgrid(beta,eta,b);

pldata = [be(:).*heatmap(:),ee(:).*heatmap(:),bb(:).*heatmap(:)];
pldata(pldata(:,1)==0,:) = [];

% figure
dotsize = 10;
scatter3(pldata(:,1),pldata(:,2),pldata(:,3),...
    dotsize,pldata(:,3),'filled');
colormap jet
xlabel('$\widetilde{\beta}_1$','interpreter','latex')
ylabel('$\widetilde{\eta}_1$','interpreter','latex')
zlabel('$b_m$','interpreter','latex')
set(gca,'fontsize',20)
view(55,20)
%view(0,90)
%view(90,0)
axis equal
xlim([min(beta),max(beta)])
ylim([min(eta),max(eta)])
zlim([min(b),max(b)])
box on

% figure
% %p = patch(pldata(:,1),pldata(:,2),pldata(:,3),'g');
% pp = pointCloud(pldata);
% p = pcshow(pp);
% colormap jet
% %shading interp
% axis on
% set(gcf,'color','w')
% set(gca,'color','w')
% set(gca,'Xcolor','k')
% set(gca,'Ycolor','k')
% set(gca,'Zcolor','k')
% xlabel('$\widetilde{\beta}_1$','interpreter','latex')
% ylabel('$\widetilde{\eta}_1$','interpreter','latex')
% zlabel('$b$','interpreter','latex')
% set(gca,'fontsize',20)
% view(55,20)