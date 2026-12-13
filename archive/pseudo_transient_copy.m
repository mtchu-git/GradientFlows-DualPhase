function [Solutions,F,Epsilon,Increment,Gradient,Nsteps] = pseudo_transient_copy;
%
% This code is a copy of pseudo-transient with slight test on gradient as stopping criteria.
%
% These are the generalized pseudo-transident methods of order 1 to 6
% based on BDF
%
%% Universal data

clear all, close all, clc

% Want gradient to be nearly zero at the stationary point

gradient_tol = 1.e-11;
Nsteps = [];

% The choice of epsilon below affects the convergence. Too small is
% antagonistic. This is counter intuitive because small h should mean
% following the gradient flow.
%
% epsilon = 1.e-2;

leading = [1, 3, 11, 25, 137, 147];
alpha = diag(1./leading)* ...
    [1,    0,  0,   0, 0,  0;
     4,   -1,  0,   0, 0,  0; ...
    18,   -9,  2,   0, 0,  0; ...
    48,  -36, 16,  -3, 0,  0; ...
    300,-300,200, -75,12,  0; ...
    360,-450,400,-225,72,-10];
beta = [1,2,6,12,60,60]./leading;

Solutions = [];


%% Choose the problem and define the variables

example = 'example_02'

switch lower(example)
    
    case 'example_peaks'
        disp('This is Example Peaks')
        m = 2;
        
    case 'example_01'
        disp('This is Equilibrium Combustion')
        m = 5;
        
    case 'example_02'
        disp('This is for Reaction Rate Equations')
        m = 6;
        
    case 'example_03'
        disp('This is Circuit Design Problem')
        m = 9;
        
end

x = sym(zeros(m,1));
f = sym(zeros(1,1));
for k = 1:m
    x(k) = sym(sprintf('x%d', k));
end

Id = eye(m);

%% Define the objective function and the initial value

switch lower(example)
    
    case 'example_peaks'
        
        f =  3*(1-x(1))^2.*exp(-(x(1)^2) - (x(2)+1)^2) ...
            - 10*(x(1)/5 - x(1)^3 - x(2)^5)*exp(-x(1)^2-x(2)^2) ...
            - 1/3*exp(-(x(1)+1)^2 - x(2)^2);
        
        z0 = 1.5*randn(m,1);
        
    case 'example_01'
        
        r = 10;
        r5 = 0.193;
        r6 = 4.10622e-4;
        r7 = 5.45177e-4;
        r8 = 4.4975e-7;
        r9 = 3.40735e-5;
        r10 = 9.615e-7;
        
        phi = sym(zeros(m,1));
        
        phi(1) = x(1)*x(2) + x(1) - 3*x(5);
        phi(2) = 2*x(1)*x(2) + x(1) + 3*r10*x(2)^2 + x(2)*x(3)^2 ...
            + r7*x(2)*x(3) + r9*x(2)*x(4) + r8*x(2) - r*x(5);
        phi(3) = 2*x(2)*x(3)^2 + r7*x(2)*x(3) + 2*r5*x(3)^2 +r6*x(3) - 8*x(5);
        phi(4) = r9*x(2)*x(4) + 2*x(4)^2 - 4*r*x(5);
        phi(5) = x(1)*x(2) + x(1) + r10*x(2)^2 + x(2)*x(3)^2 + r7*x(2)*x(3) ...
            + r9*x(2)*x(4) + r8*x(2) + r5*x(3)^2 + r6*x(3) + x(4)^2 -1;
        
        f = .5*norm(phi)^2;
        %z0 = [1,0,10.5,5.5,0.05]';
        z0 = [1,1,10.5,0.5,0.05]';
        z0 = [1,1,10.5,0.5,10.05]';
        z0 = [1,1,10.15,0.5,10.05]';
        z0 = [21,1,10.5,1.5,1.05]';
        
    case 'example_02'
        
        k1 = 31.24;
        k2 = 0.272;
        k3 = 303.03;
        r1 = 2.062;
        r2 = 0.02;
        
        phi = sym(zeros(m,1));
        
        phi(1) = 1 - x(1) - k1*x(1)*x(6) + r1*x(4);
        phi(2) = 1 - x(2) - k2*x(2)*x(6) + r2*x(5);
        phi(3) = -x(3) + 2*k3*x(4)*x(6);
        phi(4) = k1*x(1)*x(6)-r1*x(4) - k3*x(4)*x(5);
        phi(5) = 1.5*(k2*x(2)*x(6)-r2*x(5)) - k3*x(4)*x(5);
        phi(6) = 1 - x(4) - x(5) - x(6);
        
        f = .5*norm(phi)^2;
        z0 = [1.09,1.05,0.05,0.99,0.05,0]';
        %z0 = [1.19,1.15,0.05,0.99,0.05,0.09]';
        %z0 = [2.19,3.15,0.05,0.99,0.05,1.09]';
        %z0 = [0.05,0.99,0.05,0.99,0.05,0.09]';
        
    case 'example_03'
        
        g = [0.4850 0.7520 0.8690 0.9820; 
            0.3690 1.2540 0.7030 1.4550; 
            5.2095 10.0677 22.9274 20.2153;
            23.3037 101.7790 111.4610 191.2670;
            28.5132 111.8467 134.3884 211.4823];
        
        phi = sym(zeros(m,1));
        
        for k = 1:4
            phi(k) = (1-x(1)*x(2))*x(3)*(exp...
                (x(5)*(g(1,k)-g(3,k)*x(7)*10^(-3)-g(5,k)*x(8)*10^(-3)))-1)...
                - g(5,k) + g(4,k)*x(2);
            phi(k+4) = (1-x(1)*x(2))*x(4)*(exp...
                (x(6)*(g(1,k)-g(2,k)-g(3,k)*x(7)*10^(-3)-g(4,k)*x(9)*10^(-3)))-1)...
                - g(5,k)*x(1) + g(4,k);
        end
        phi(9) = x(1)*x(3)-x(2)*x(4);
        
        f = .5*norm(phi)^2;
        %z0 = [ 0.7, 0.5,0.9, 1.9,8.1,8.1,5.9,   1, 1.9]';
        %z0 = [0.65,0.45,0.8, 1.8,8.5,8.5,5.9, 1.1, 1.5]';
        %z0 = [0.75,0.45,0.9,1.77,8.5,7.5,5.5,1.25,1.88]';
        z0 = [0.75,0.45,0.9,1.77,8.9,7.9,5.5,1.35,1.88]'; 
        
end

%% Prepare the gradient and the hessian

generator = input('Generate the derivative information? generator = ', 's')

if generator == 'y'
    
    grad = gradient(f,[x]);
    hess = hessian(f,[x]);
    
    matlabFunction(f,'file','original_f','vars',{x},'outputs',{'original_f'});
    matlabFunction(grad,'file','gradient_f','vars',{x},'outputs',{'grad'});
    matlabFunction(hess,'file','hessian_f','vars',{x},'outputs',{'hess'});
    
end
%% Use the chosen method

for p = 1:1
    %p = input('Specify the number of backsteps taken, p = ')
    
    p, epsilon = input('Specify the initial epsilon, epsilon = ')
    if isempty(epsilon)
        epsilon = 1.e-2;
    end
    
    Increment = [];
    Epsilon = [];
    F = [];
    Gradient = [];
    
    %% pseudo codes begin here
    %
    
    % Generate starting value
    X = [z0];
    initial_slop = gradient_f(z0);
    for i = 1:p-1
        X = [X,z0-i*(1.e-3)*initial_slop];
    end
    
    x = X(:,end);
    
    agradient = gradient_f(x);
    ahessian = hessian_f(x);
    ogradient = norm(agradient);
    
    val = original_f(x);
    F = [val];
    iter = 0;
    Epsilon = [epsilon];
    Gradient = [ogradient];
    
    while ogradient > gradient_tol & iter < 2000
        
        right = -agradient + (X*fliplr(alpha(p,1:p))'-x)/(beta(p)*epsilon);
        %delta = pinv(Id/(beta(p)*epsilon) + ahessian)*right;
        delta = (Id/(beta(p)*epsilon) + ahessian)\right;
        Increment = [Increment,norm(delta)];
        
        iter, x = x + delta, pause
        X = [X(:,2:end),x];
        
        agradient = gradient_f(x);
        ahessian = hessian_f(x);
        ngradient = norm(agradient);
        epsilon = epsilon*(ogradient/ngradient);
        ogradient = ngradient;
        
        val = original_f(x);
        F = [F,val];
        iter = iter + 1;
        Epsilon = [Epsilon,epsilon];
        Gradient = [Gradient,ogradient];
        
    end
    
    Solutions = [Solutions,x]
    Nsteps = [Nsteps,iter]
    
    figure(1), hold on
    set(1,'Position',[10,200,400,600])
    subplot(3,1,1),semilogy(F,'-'); hold on, grid on
    xlabel('t','fontsize',16)
    ylabel('Residual F','fontsize',16)
    
    subplot(3,1,2),semilogy(Gradient,'-'); hold on, grid on
    ylabel('Gradient Norm','fontsize',16)
    
    subplot(3,1,3),semilogy(Epsilon,'-')
    ylabel('Epsilon','fontsize',16);
    
end

legend('p=1','p=2','p=3','p=4','p=5')


end