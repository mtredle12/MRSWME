close all; clear; clc;

% Code was briefly used to help find eigenvalues of first order system

%%
syms h u v a b alpha1 beta1 gamma1 eta1 g x
%u = 0;
%v = 0;
%a = 0;
%b = 0;
%alpha1 = 0;
%beta1 = 0;
%gamma1 = 0;
%eta1 = 0;
%syms h u v a b g x 
%alpha1 = 2*beta1;

A = sym([
    0, 1, 0, 0, 0, 0, 0, 0, 0;
    g*h - u^2 + a^2 - (1/3)*(alpha1^2 - gamma1^2), 2*u, 0, -a - gamma1, 0, (2/3)*alpha1, 0, (-2/3)*gamma1, 0;
    a*b - u*v - (1/3)*(alpha1*beta1 - gamma1*eta1), v, u, -eta1, -a, (1/3)*beta1, (1/3)*alpha1, (-1/3)*eta1, (-1/3)*gamma1;
    0, 0, 0, u - alpha1, 0, 0, 0, 0, 0;
    a*v - b*u - (1/3)*(alpha1*eta1 - beta1*gamma1), b, -a, -beta1, u, (1/3)*eta1, (-1/3)*gamma1, (1/3)*beta1, (1/3)*alpha1;
    2*(a*gamma1 - u*alpha1), 2*alpha1, 0, 0, 0, u, 0, -a, 0;
    a*eta1 + b*gamma1 - u*beta1 - v*alpha1, beta1, alpha1, eta1, -gamma1, 0, u, 0, -a;
    0, 0, 0, 2*alpha1, 0, -a, 0, u, 0;
    a*beta1 + v*gamma1 - b*alpha1 - u*eta1, eta1, -gamma1, beta1, alpha1, 0, -a, 0, u
]);
A0 = A(1:5,1:5);

p = simplify(charpoly(A));
g = simplify(eig(A));

p0 = charpoly(A0);
g0 = eig(A0);
