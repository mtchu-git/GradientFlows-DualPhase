%%
% This section is to check the weights Xi for general BDF methods.

leading = [1, 3, 11, 25, 137, 147];
alpha = diag(1./leading)* ...
    [1,    0,  0,   0, 0,  0;
     4,   -1,  0,   0, 0,  0; ...
    18,   -9,  2,   0, 0,  0; ...
    48,  -36, 16,  -3, 0,  0; ...
    300,-300,200, -75,12,  0; ...
    360,-450,400,-225,72,-10];
beta = [1,2,6,12,60,60]./leading;

sum(alpha')
Xi(:,1) = 1;
Xi(:,2) = 1-alpha(:,1);
for j = 3:5,Xi(:,j+1) = (1-sum(alpha(:,1:j)'))';end
weight = diag(1./beta)*Xi;

[N,D]=rat(w);
%% 
% This section is for checking the eigenvalues of the one-step Newtonization
% of the Nordsieck-BDF2 method

n = 2;
S = randn(n); S = -1*S*S';
[V,D] = eig(S);

h = 10^5;
rho = (3/(2*h)*eye(n)-S)^(-1);

Psi = [eye(n),rho*3/(2*h),rho*(-1/(2*h)); ...
    h*S, h*S*rho*3/(2*h), h*S*rho*(-1/(2*h)); ...
    h*S/3, h*S*rho*3/(2*h)/3 - 1/3*eye(n), h*S*rho*(-1/(2*h))/3+1/3*eye(n)];

format short e
eig(Psi)

Z = [V', zeros(n), zeros(n); ...
    zeros(n), V', zeros(n); ...
    zeros(n),zeros(n),V'];

W = Z*Psi*Z';
W([1:2:6,2:2:6],[1:2:6,2:2:6])

Sold = S;
rhoold = rho;

S = D;
rho = (3/(2*h)*eye(n)-S)^(-1);

PsiD = [eye(n),rho*3/(2*h),rho*(-1/(2*h)); ...
    h*S, h*S*rho*3/(2*h), h*S*rho*(-1/(2*h)); ...
    h*S/3, h*S*rho*3/(2*h)/3 - 1/3*eye(n), h*S*rho*(-1/(2*h))/3+1/3*eye(n)];

PsiD([1:2:6,2:2:6],[1:2:6,2:2:6])