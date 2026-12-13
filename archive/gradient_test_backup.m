function [Tout,Nsteps,x] = gradient_test;
%
% This is a code for benchmark the performance of various integrators
% for gradient flows.
%
% The code gives a choice of problems and methods.
%
%% Initialization

clear all, close all, clc

rng(9281953);

Tout = [];
Nsteps = [];
gradient_tol = 1.e-9;
x_tol = 1.e-3;

%% Choose the problem

example = 'example_01'
use_method = 'ode'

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

%% Define the problem and the initial value
% (Be aware that not all starting values are random)


x = sym(zeros(m,1));
f = sym(zeros(1,1));
for k = 1:m
    x(k) = sym(sprintf('x%d', k));
end

switch lower(example)
    
    case 'example_peaks'
        
        f =  3*(1-x(1))^2.*exp(-(x(1)^2) - (x(2)+1)^2) ...
            - 10*(x(1)/5 - x(1)^3 - x(2)^5)*exp(-x(1)^2-x(2)^2) ...
            - 1/3*exp(-(x(1)+1)^2 - x(2)^2);
        
        z0 = 1.5*randn(1,m);
        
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
        z0 = [1,0,10.5,5.5,0.05];
        %         z0 = [1,1,10.5,0.5,0.05];
        %         z0 = [1,1,10.5,0.5,10.05];
        %         z0 = [1,1,10.15,0.5,10.05];
        %         z0 = [21,1,10.5,1.5,1.05];
        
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

generator = input('Need to generate the derivative information? (Slow, if yes!) generator = ', 's')

if generator == 'y'
    
    grad = gradient(f,[x]);
    hess = hessian(f,[x]);
    
    matlabFunction(f,'file','original_f','vars',{x},'outputs',{'original_f'});
    matlabFunction(grad,'file','gradient_f','vars',{x},'outputs',{'grad'});
    matlabFunction(hess,'file','hessian_f','vars',{x},'outputs',{'hess'});
    
end

%% Use the chosen method

if strcmp(use_method, 'ode')
    % ode codes begin here
    %
    % Note the things that can be adjusted in the options.
    %
    % Starting point is given in the objective function definition
    %
    
    continue_ok = 'y';
    tstart = 0;
    tstep = 10;
    tfinal = 1.e20;
    tol = input('enter your tolerance, tol = (1.e-12)? ');
    if isempty(tol)
        tol=1.e-2;
    end
    options = odeset('AbsTol',tol,'RelTol',tol,'Stats','on');
    options = odeset(options,'Jacobian',@flowjac);
    options = odeset(options,'MaxOrder',1);
    options = odeset(options,'BDF','on');
    options = odeset(options,'Refine',4);
    options = odeset(options,'Events',@events);
    MaxOrder = odeget(options,'MaxOrder')
    refine = odeget(options,'Refine')
    
    %
    % Main loop of integration
    %
    while continue_ok == 'y'
        
        old_gradient = norm(gradient_f(z0'));
        
        tstop = input('enter your tstop point, tstop =  ');
        tspan = [tstart,tstop];
        %sol = ode23s(@flow,tspan,z0,options);
        sol = ode15s(@flow,tspan,z0,options);
        Tout = [Tout,sol.x];
        Nsteps = [Nsteps,sol.stats.nsteps];
        
        tout = sol.x;
        zout = sol.y';
        
        if ~isempty(sol.xe)
            event_happens_at = sol.xe
            event_index = sol.ie
            return
            
        elseif (norm(zout(leg,:)-zout(leg-refine,:)) < x_tol);
            disp('Flow does not improve much. Convergence reached!')
            return
            
        else
            
            leg = length(tout);
            
            if (tout(leg) < tstop)
                disp('The integration is moved without event to tfinal = '), tout(leg)
            end
            
            % Preparation for restart
            
            tstart = tout(leg);
            z0 = zout(leg,:);
            options = odeset(options,'InitialStep',tout(leg)-tout(leg-refine),...
                'MaxStep',tout(leg)-tout(1));
            
            if tstop < tfinal
                continue_ok = 'y';
            else
                disp('Run out of time variable!!! '), return
            end
            
            figure(1)
            set(1,'Position',[10,400,400,400])
            plot(tout,zout,'r'); hold on
            xlabel('t','fontsize',16)
            ylabel('flows','fontsize',16)
            title('History of Flows','fontsize',20)
            
            [xout,fout,gout] = post(tout,zout);
            figure(2)
            set(2,'Position',[200,400,400,400])
            subplot(3,1,1), semilogy(tout,fout,'r-o'); hold on
            xlabel('t','fontsize',16)
            ylabel('Residual F','fontsize',16)
            title('History of F values','fontsize',20)
            subplot(3,1,2), semilogy(tout,gout,'g-o'); hold on
            xlabel('t','fontsize',16)
            ylabel('Gradient Norm','fontsize',16)
            title('Gradient Norm','fontsize',20)
            
            
            disp('Last reached point and derivative information')
            time = tout(leg)
            x = zout(leg,1:m)'
            f = original_f(x)
            df = gradient_f(x)
            
            if norm(df) <= gradient_tol
                continue_ok = 'n';
                display('Integration stopped with nearly zero gradient')
            else
                continue_ok = input('Continue the integration? Y/N [y]: ','s');
                if isempty(continue_ok)
                    continue_ok = 'y';
                end
            end
            
            if continue_ok == 'n'
                figure(2),
                subplot(3,1,3),semilogy(Tout(2:end-1)-Tout(1:end-2),'b-o'),hold on
                title('History of Step Sizes','fontsize',20)
            end
            
        end
        
    end
    
end

if strcmp(use_method, 'pseudo')
    %% pseudo codes begin here
    %
    % The choice of epsilon below affects the convergence. Too small is
    % antagonistic. This is counter intuitive because small h should mean
    % following the gradient flow.
    
    epsilon = 1.e-2;
    
    Increment = [];
    Epsilon = [];
    F = [];
    Gradient = [];
    Id = eye(m);
    x = z0;
    
    agradient = gradient_f(x);
    ahessian = hessian_f(x);
    ogradient = norm(agradient);
    
    val = original_f(x);
    F = [val];
    iter = 0;
    Epsilon = [epsilon];
    Gradient = [ogradient];
    
    while ogradient > gradient_tol & iter < 2000
        
        delta = -(Id/epsilon + ahessian)\agradient;
        Increment = [Increment,norm(delta)];
        
        x = x + delta;
        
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
    
    x
    
    Nsteps = iter;
    
    figure(1)
    set(1,'Position',[10,200,400,600])
    subplot(3,1,1),semilogy(F,'.'); hold on, grid on
    xlabel('t','fontsize',16)
    ylabel('Residual F','fontsize',16)
    
    subplot(3,1,2),semilogy(Gradient,'b'); hold on, grid on
    ylabel('Gradient Norm','fontsize',16)
    
    subplot(3,1,3),semilogy(Epsilon,'g')
    ylabel('Epsilon','fontsize',16);
end


%% Nested functions


    function zprime = flow(t,z);
        
        x = z(1:m);
        zprime = -gradient_f(x);
        
    end

    function zhessian = flowjac(t,z)
        
        x = z(1:m);
        zhessian = -hessian_f(x);
        
    end

    function [xout,fout,gout] = post(tout,zout);
        
        xout = zout(:,1:m)';
        fout = original_f(xout);
        for i = 1:length(tout)
            gout(i) = norm(gradient_f(xout(:,i)));
        end
        
    end

    function [value,isterminal,direction] = events(t,z)
        % Locate the time when objective value is less than ftol in a
        % decreasing direction and stop integration.
        
        x = z(1:m);
        derivative = norm(gradient_f(z));
        
        value(1) = double(derivative >= gradient_tol);
        isterminal(1) = 1;   % Stop the integration
        direction(1) = 0;
        
        value(2) = double(derivative > (1.e-9)*old_gradient + gradient_tol);
        isterminal(2) = 1;
        isterminal(2) = 0;
        
        
        
        
    end

end