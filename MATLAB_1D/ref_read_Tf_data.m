function [x,z,t,U0,Uf,Dm0, Dmf, hB] = ref_read_Tf_data(fdr,tfdr)
%{
Reads the output data of the reference solution
x = spatial grid in y
z = spatial grid in zeta
t = temporal grid

U{:} = {h, hu, hv, ha, hb}
U0 = U initial conditions 
Uf = U solution at time t(end)

Dm{1} = evolution of (hb)_y: In 1D, always 0
Dm0 = Dm initial conditions
Dmf = Dm solution at time t(end)

hB = bottom topography
%}

global n m nmo

x = zeros(1,n);
z = zeros(1,m);
Dm0 = zeros(n,m);
Dmf = zeros(n,m);
hB = Dm0;

% reading time
file = sprintf( fullfile(fdr,'/sol_t_%i_%i_nmo%i.txt'), n,m,nmo);
t = load(file);

% reading ICs
file = sprintf( fullfile(fdr,'/U0_%i_%i_nmo%i.txt'), n,m,nmo);
tmp = load(file);
x = tmp(1:n,1);
for vi = 1:5
    U0{vi} = zeros(m,n);
    Uf{vi} = U0{vi};
    for j = 1:m
        z(j) = tmp((j-1)*n+1,2);
        for i = 1:n
            ind = (j-1)*n+i;
            U0{vi}(j,i) = tmp(ind,vi+2);
        end
    end
end

% reading Dm ICs
file = sprintf( fullfile(fdr,'/Dm0_%i_%i_nmo%i.txt'), n,m,nmo);
tmp = load(file);
for j = 1:m
    for i = 1:n
        ind = (j-1)*n+i;
        Dm0(j,i) = tmp(ind,3);
    end
end

% reading U at tfdr time
file = sprintf( fullfile(fdr,tfdr,'/U_%i_%i_nmo%i.txt'), n,m,nmo);
tmp = load(file);
for vi = 1:5
    for j = 1:m
        for i = 1:n
            ind = (j-1)*n+i;
            Uf{vi}(j,i) = tmp(ind,vi+2);
        end
    end
end

% reading Dm ICs
file = sprintf( fullfile(fdr,tfdr,'/Dm_%i_%i_nmo%i.txt'), n,m,nmo);
tmp = load(file);
for j = 1:m
    for i = 1:n
        ind = (j-1)*n+i;
        Dmf(j,i) = tmp(ind,3);
    end
end

% reading bottom topography if it exists
file = sprintf( fullfile(fdr,'/Z_%i_%i_nmo%i.txt'), n,m,nmo);
if exist(file) == 2
    tmp = load(file);
    hB = tmp(:,2);
else
    hB = zeros(size(x));
end
