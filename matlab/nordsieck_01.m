function [Solutions,F,Epsilon,Increment,Gradient,Nsteps] = nordsieck_01;
%
% These are the generalized pseudo-transident methods of order 1 to 6
% NDF-based Nordsieck methods
%
% Need to examine whether the inexact Newton method takes place and what
% the rate of convergence is shown
%
%% Universal data

clear all, close all, clc
format long e

% Want gradient to be nearly zero at the stationary point

gradient_tol = 1.e-11;
f_tol = 1.e-15;
x_tol = 1.e-15;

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

ell = diag(1./[1,3,11,50,274,1764])* ...
    [1, 1, 0, 0, 0, 0, 0; ...
    2, 3, 1, 0, 0, 0, 0; ...
    6, 11, 6, 1, 0, 0, 0; ...
    24, 50, 35, 10, 1, 0, 0; ...
    120, 274, 225, 85, 15, 1, 0; ...
    720, 1764, 1624, 735, 175, 21, 1];

P = [1     0     0     0     0     0     0; ...
    1     1     0     0     0     0     0; ...
    1     2     1     0     0     0     0; ...
    1     3     3     1     0     0     0; ...
    1     4     6     4     1     0     0; ...
    1     5    10    10     5     1     0; ...
    1     6    15    20    15     6     1];

T = cell(1,5);
T(1,1) = mat2cell([1,0; 1,-1]',2,2);
T(1,2) = mat2cell([1, 0, 0; ...
    3/2,  -2,  1/2; ...
    1/2, -1, 1/2]',3,3);
T(1,3) = mat2cell([1,   0,   0,   0; ...
    11/6,  -3, 3/2,-1/3; ...
    1,-5/2,   2,-1/2; ...
    1/6,-1/2, 1/2,-1/6]',4,4);
T(1,4) = mat2cell([1,   0,   0,   0,   0; ...
    25/12,-4,3,1/4,-4/3; ...
    35/24,-13/3,19/4,11/24,-7/3; ...
    5/12,-3/2,2,1/4,-7/6; ...
    1/24,-1/6,1/4,1/24,-1/6]',5,5);

T(1,5) = mat2cell([1, 0, 0, 0, 0, 0; ...
    -1/5,5/4,-10/3,5,-5,137/60; ...
    15/8,-77/12,107/12,61/24,-13/2,-5/12; ...
    17/24,-71/24,59/12,41/24,-49/12,-7/24; ...
    1/8,-7/12,13/12,11/24,-1,-1/12; ...
    1/120,-1/24,1/12,1/24,-1/12,-1/120]',6,6);



Solutions = [];


%% Choose the problem and define the variables

example = 'example_peaks'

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
        
    case 'linear_system'
        % This is only to show that the idea words. However, the
        % method requires a sequences of inversions which make it
        % more expensive to do things this way
        disp('This is Linear Equation')
        m = 4;
        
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
        %        z0 = [1,0,10.5,5.5,0.05]';
        %         z0 = [1,1,10.5,0.5,0.05]';
        %         z0 = [1,1,10.5,0.5,10.05]';
        z0 = [1,1,10.15,0.5,10.05]';
        %         z0 = [21,1,10.5,1.5,1.05]';
        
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
        %z0 = [1.09,1.05,0.05,0.99,0.05,0]';
        %z0 = [1.19,1.15,0.05,0.99,0.05,0.09]';
        %z0 = [2.19,3.15,0.05,0.99,0.05,1.09]';
        z0 = [0.05,0.99,0.05,0.99,0.05,0.09]';
        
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
        z0 = [ 0.7, 0.5,0.9, 1.9,8.1,8.1,5.9,   1, 1.9]';
        %z0 = [0.65,0.45,0.8, 1.8,8.5,8.5,5.9, 1.1, 1.5]';
        %z0 = [0.75,0.45,0.9,1.77,8.5,7.5,5.5,1.25,1.88]';
        %z0 = [0.75,0.45,0.9,1.77,8.9,7.9,5.5,1.35,1.88]';
        
    case 'linear_system'
        
        rng(09152015)
        A = randn(m);b=randn(m,1);
        f = (A*x-b)'*(A*x-b);
        z0 = ones(m,1);
        
        
end

%% Prepare the gradient and the hessian

generator = input('Generate the derivative information? generator = ', 's')

if generator == 'y'
    
    grad = gradient(f,x);
    hess = hessian(f,x);
    
    matlabFunction(f,'file','original_f','vars',{x},'outputs',{'original_f'});
    matlabFunction(grad,'file','gradient_f','vars',{x},'outputs',{'grad'});
    matlabFunction(hess,'file','hessian_f','vars',{x},'outputs',{'hess'});
    
end
%% Use the chosen method
% p is the order of the method

for p = 3:3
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
    
    % Generate starting values by using the RK method
    X0 = [z0];
    
   [tout,yout] = ode45(@mygradient,[0:epsilon:p*epsilon],z0);
    if p == 1
        X0 = [z0,yout(end,:)'];
    else
        X0 = yout', 
    end
    
    X0 = fliplr(X0);
    
%     epsilon_0 = 1.e-5;
%     initial_slop = gradient_f(z0);
%     for i = 1:p
%         X0 = [z0-i*epsilon*initial_slop,X0];
%     end
       
    
    % Convert to initial Nordsiedk vector
    X = X0*cell2mat(T(p)),pause
    
    x = X(:,1);
    
    agradient = gradient_f(x);
    ahessian = hessian_f(x);
    ogradient = norm(agradient);
    delta = inf;
    %f_delta = inf;
    
    val = original_f(x);
    F = [val];
    iter = 0;
    Epsilon = [epsilon];
    Gradient = [ogradient];
    
    %
    % Need to work on the stopping criteria more carefully. In particular,
    % need to know when the process is stopped for what
    %
    while iter < 2000
            
        right = X(:,2); % miss a beta here?
        for i = 2:p
            right = right + (1-i*beta(p))*X(:,i+1);
        end
        
%         right01 = right/(beta(p)*epsilon);
%         right02 = (X(:,2)-X(:,3)/3)/(beta(p)*epsilon);
%         check_right = norm(right-(X(:,2)-X(:,3)/3)), pause
%         delta = pinv(Id/(beta(p)*epsilon) + ahessian)*right;
%        delta = (Id/(beta(p)*epsilon) + ahessian)\right
        
        delta = (Id + beta(p)*epsilon*ahessian)\right; 
        normofdelta = norm(delta)      
        Increment = [Increment,norm(delta)];
        
        if normofdelta <x_tol*(1+norm(x))
            display('Improvement in x is smaller than x_tol; normal return!')
            break
        end
        
        % Update x, gradient_f(x), hessian_f(x)
        x = x + delta
        agradient = gradient_f(x);
        ahessian = hessian_f(x);
        ngradient = norm(agradient);
        
        % SER ratio
        ratio = ogradient/ngradient
        ogradient = ngradient;
        if ogradient < gradient_tol & ogradient < gradient_tol*(1+ogradient)
            display('Gradient is sufficiently small; Normal gradient return')
            terminating_gradient = agradient
            break
        end
        
        % Memory of the current vector
        Xold = X;
        
        % Advance to the new Nordsieck vector with old step size
        
        X(:,1) = x;
        X(:,2) = -epsilon*agradient;
        G = X(:,2);
        for i = 2:p+1
            G = G - (i-1)*Xold(:,i);
        end
        
%         check_X3 = norm(Xold*P(1:p+1,3:p+1)-Xold(:,3:p+1))
%         check_Gell = norm(G*ell(p,3:p+1)-(X(:,2) - Xold(:,2) -2*Xold(:,3))/3)
        
        X(:,3:p+1) = Xold*P(1:p+1,3:p+1) + G*ell(p,3:p+1);
        
%         temp = Xold(:,3:p+1) + (X(:,2) - Xold(:,2) -2*Xold(:,3))/3
%         check_temp = norm(X(:,3:p+1)-temp)
%         
%         check_X = norm(X(:,3:p+1)-(X(:,2) - Xold(:,2) + Xold(:,3))/3),
        %X(:,3) = (X(:,2) - Xold(:,2) + Xold(:,3))/3;
        
        % Update the scaling
        
        epsilon = epsilon*ratio;
        R = diag(ratio.^([0:p]));
        X = X*R;
        
        val = original_f(x);
        F = [F,val];
        if val < F(1)*f_tol+f_tol
            display('Objective value is relatively smaller than F(1); No break is issued.')
            %break
        end
        f_delta = abs(F(end)-F(end-1));
        iter = iter + 1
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
    
    subplot(3,1,2),semilogy(Gradient,'.'); hold on, grid on
    ylabel('Gradient Norm','fontsize',16)
    
    subplot(3,1,3),semilogy(Epsilon,'-')
    ylabel('Epsilon','fontsize',16);
    
    figure(2), hold on
    set(2,'Position',[20,250,400,600])
    subplot(2,1,1),semilogy(Gradient,'.'); hold on, grid on
    ylabel('Gradient Norm','fontsize',16)
    title('History of Gradient Reduction','fontsize',16)
    
    subplot(2,1,2),semilogy(Epsilon,'-'); hold on, grid on
    ylabel('Epsilon','fontsize',16);
    xlabel('k','fontsize',16);
    title('Step Sizes by SER Selection','fontsize',20);
    
end

legend('p=1','p=2','p=3','p=4','p=5')

    function dy = mygradient(t,y)
        dy = zeros(m,1);
        dy = -gradient_f(y);
    end

end