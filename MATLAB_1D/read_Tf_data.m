function [x,t,U0,Uf,Dm0, Dmf, Z] = read_Tf_data(fdr,tfdr)
%{
Reads the output data of a single moment model
x = spatial grid
t = temporal grid

U = (h, hu, hv, ha, hb, h alpha_1, h alpha_2, ...
                        h beta_1, h beta_2, ...
                        h gamma_1, h gamma_2, ...
                        h eta_1, h eta_2 )
U0 = U initial conditions 
Uf = U solution at time t(end)

Dm = evolution of (hb)_y: In 1D, always 0
Dm0 = Dm initial conditions
Dmf = Dm solution at time t(end)

Z = bottom topography
%}

global n nmo 

x = zeros(1,n);
U0 = zeros(5+4*nmo,n);
Uf = U0;
Dm0 = x;
Dmf = x;

% reading time
file = sprintf( fullfile(fdr,'/sol_t_%i_nmo%i.txt'), n,nmo);
t = load(file);

% reading ICs
file = sprintf( fullfile(fdr,'/U0_%i_nmo%i.txt'), n,nmo);
tmp = load(file);
x = tmp(:,1);
for vi = 1:(5+4*nmo)
    U0(vi,:) = tmp(:,vi+1);
end

% reading Dm ICs
file = sprintf( fullfile(fdr,'/Dm0_%i_nmo%i.txt'), n,nmo);
tmp = load(file);
Dm0 = tmp(:,2);

% reading U at tfdr time
file = sprintf( fullfile(fdr,tfdr,'/U_%i_nmo%i.txt'), n,nmo);
tmp = load(file);
for vi = 1:(5+4*nmo)
    Uf(vi,:) = tmp(:,vi+1);
end

% reading Dm at tfdr time
file = sprintf( fullfile(fdr,tfdr,'/Dm_%i_nmo%i.txt'), n,nmo);
tmp = load(file);
Dmf = tmp(:,2);

% reading bottom topography if it exists
file = sprintf( fullfile(fdr,'/Z_%i_nmo%i.txt'), n,nmo);
if exist(file) == 2
    tmp = load(file);
    Z = tmp(:,2);
else
    Z = zeros(size(x));
end




