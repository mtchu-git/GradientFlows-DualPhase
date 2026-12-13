function [Tout,Nsteps,x,z0,te,ie,tXall] = gradient_test;
%
% This is a code for benchmark the performance of various integrators
% for gradient flows.
%
% The code gives a choice of problems at Line 23 and methods "ode" or "pseudo" 
% at Line 24. The ode has a choice between standard ode23s
% or ode15s at Line 210). The pseudo-transient is BDF1 only.
%
% This code has a check for "events"
%
%% Initialization

clear all, close all, clc

rng(12121981);

tXall = [];

Tout = 0;
Nsteps = [];
Zrec = [];
gradient_tol = 1.e-9;
x_tol = 1.e-12;
%format long e

%% Choose the problem

example = 'example_05'
%example = 'tucs_03'

use_method = 'ode'

switch lower(example)
    
    case 'example_peaks'
        disp('This is Example Peaks')
        m = 2;
        
    case 'example_03'
        disp('This is Equilibrium Combustion')
        m = 5;
        
    case 'example_04'
        disp('This is for Reaction Rate Equations')
        m = 6;
        
    case 'example_05'
        disp('This is Circuit Design Problem')
        m = 9;
       
    case 'linear_system'
        disp('This is Linear Equation')
        m = 6;
        
    case 'example_01'
        disp('This is Muller-Brown')
        m = 2;
        
    case 'tucs_01'
        disp('This is Rosenbrock function')
        m = 2;
        
    case 'tucs_03'
        disp('This is Powell badly scaled function')
        m = 2;
        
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
        z0 = [1,-1];
        z0 = [0,0];
        z0 = [-1,1];
        
    case 'example_03'
        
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
        
    case 'example_04'
        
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
        z0 = [1.09,1.05,0.05,0.99,0.05,0];
        %z0 = [1.19,1.15,0.05,0.99,0.05,0.09]';
        %z0 = [2.19,3.15,0.05,0.99,0.05,1.09]';
        %z0 = [0.05,0.99,0.05,0.99,0.05,0.09]';
        
    case 'example_05'
        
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
        %z0 = [ 0.7, 0.5,0.9, 1.9,8.1,8.1,5.9,   1, 1.9];
        %z0 = [0.65,0.45,0.8, 1.8,8.5,8.5,5.9, 1.1, 1.5];
        z0 = [0.75,0.45,0.9,1.77,8.5,7.5,5.5,1.25,1.88];
        %z0 = [0.75,0.45,0.9,1.77,8.9,7.9,5.5,1.35,1.88];
        %z0 = 2*rand(1,9);
        
    case 'linear_system'
        
        rng(09152015)
        A = randn(m);b=randn(m,1);
        exact = A\b
        f = (A*x-b)'*(A*x-b);
        z0 = ones(m,1);
        
    case 'example_01'
        
        f = -200*exp(-(x(1)-1)^2 - 10*x(2)^2) ...
            -100*exp(-x(1)^2-10*(x(2)-.5)^2) ...
            - 170*exp(-6.5*(x(1)+.5)^2+11*(x(1)+.5)*(x(2)-1.5) - 6.5*(x(2)-1.5)^2) ...
            + 15*exp(.7*(x(1)+1)^2 + .6*(x(1)+1)*(x(2)-1)+0.7*(x(2)-1)^2);
        z0 = [-1.5,-0.5];
        %z0 = [-1.4,-0.4];
        %z0 = [2,2];
        %z0 = 3*randn(1,2);
     
    case 'tucs_01'
        
        phi(1) = 10*(x(2)-x(1)^2);
        phi(2) = 1 - x(1);
        f = .5*norm(phi)^2;
        z0 = [-1.2,1];
        % f = 0 at (1,1);
        
    case 'tucs_03'
        
        phi(1) = 10^4*x(1)*x(2)-1;
        phi(2) = exp(-x(1))+exp(-x(2))-1.0001;
        f = .5*norm(phi)^2;
        z0 = [0,1];
        % f = 0 at (1.098..e-5,9.106...);
        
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
    Zrec = [z0'];
    tol = input('enter your tolerance, tol = (1.e-12)? ');
    if isempty(tol)
        tol=1.e-2;
    end
    options = odeset('AbsTol',tol,'RelTol',tol,'Stats','on');
    options = odeset(options,'Jacobian',@flowjac);
    %options = odeset(options,'MaxOrder',2);
    %options = odeset(options,'BDF','on');
    options = odeset(options,'Refine',1);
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
  
        %%%%%%%% Choose ode23s or low order ode15s
        
        %[tout,zout,te,ye,ie,S] = ode23s(@flow,tspan,z0,options);
        [tout,zout,te,ye,ie,S] = ode15s(@flow,tspan,z0,options);
        
        %%%%%%%%%%%%%%%%
        
        tXall = [tXall; [tout,zout]]; 
        
        leg = length(tout)
        Tout = [Tout,tout(2:leg)'];
        
        % S = statistics
        Nsteps = [Nsteps;S'];
        
        % Capture result for the current window     
        
        leg = length(tout);
        disp('Last reached point and derivative information')
        time = tout(leg)
        x = zout(leg,:)';
        f = original_f(x)
        df = gradient_f(x)
        
        %% Graphic display of current results
        
        figure(1)
        set(1,'Position',[10,400,400,400])
        plot(tout,zout,'r'); hold on
        xlabel('t','fontsize',16)
        ylabel('flows','fontsize',16)
        title('History of Flows','fontsize',20)
        
        [xout,fout,gout] = post(tout,zout);
        
        figure(2)
        set(2,'Position',[200,400,400,400])
        subplot(3,1,1), plot(tout,fout,'r.'); hold on
        xlabel('t','fontsize',16)
        ylabel('Residual F^2','fontsize',16)
        title('History of F values','fontsize',20)
        subplot(3,1,2), semilogy(tout,gout,'g.'); hold on
        xlabel('t','fontsize',16)
        ylabel('Gradient Norm','fontsize',16)
        title('Gradient Norm','fontsize',20)
        subplot(3,1,3),semilogy(Tout(3:end-1)-Tout(2:end-2),'b.'),hold on
        title('History of Step Sizes','fontsize',20)
        
        %% Check stopping criteria
        
        if ~isempty(te)
            event_happens_at = te
            event_index = ie;
            continue_ok = 'n';
            if event_index == 1
                display('Integration stopped with ABSOLUTE nearly zero gradient')
            elseif event_index == 2
                display('Integration stopped with RELATIVE nearly zero gradient')
                Derivative_comparison = [derivative,old_gradient]
            else
                display('Terminated because internal flow improvement is too slow')
            end
            break
            
        elseif (norm(zout(leg,:)-zout(leg-1,:)) < x_tol);
            continue_ok = 'n';
            disp('Flow does not improve much. Convergence reached!')
            break
            
        else
            
            if (tout(leg) < tstop)
                disp('The integration is moved without event to tfinal = '), tout(leg)
            end
            
            % Preparation for restart
            
            tstart = tout(leg);
            z0 = zout(leg,:);
            options = odeset(options,'InitialStep',max(tout(leg-refine)-tout(leg-2*refine),...
                tout(leg)-tout(leg-refine)));
            InitialStep = odeget(options,'InitialStep');
            tout(end-5:end)'-tout(end-6:end-1)';
            
            if tstop >= tfinal
                disp('Run out of time variable!!! '),
                return
            end
            
            continue_ok = input('Continue the integration? Y/N [y]: ','s');
            if isempty(continue_ok)
                continue_ok = 'y';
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
    x = z0';
    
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
    
    figure(2)
    set(2,'Position',[20,250,400,600])
    subplot(2,1,1),semilogy(Gradient,'bo'); hold on, grid on
    ylabel('Gradient Norm','fontsize',16)
    
    subplot(2,1,2),semilogy(Epsilon,'ro')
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
        % Locate the time when objective value is less than ftol or the 
        % improvement in the flow is less than xtol in 
        % an decreasing (1 to 0) direction and stop integration.
        %
        % When an event is found, it usually takes several more iterations
        % to pinpoint the exact location. The return is not going to happen
        % immediately!!! But, this does not due to a delay.
        
        
        x = z(1:m);
        derivative = norm(gradient_f(z));
        
        value(1) = double(derivative >= gradient_tol);
        isterminal(1) = 1;   % Stop the integration
        direction(1) = -1;
        
        value(2) = double(derivative > old_gradient*gradient_tol);
        isterminal(2) = 1;
        direction(2) = -1;
        
        value(3) = 1;
        isterminal(3) = 0;
        direction(3) = 0;
        
%         % Zrec is kept at length 5
        if size(Zrec,2) < 10
            Zrec = [Zrec,z];
            size(Zrec);
        else
            Zrec = [Zrec(:,2:end),z];
            Improve = norm(z-Zrec(:,2));
            value(3) = double(Improve > x_tol);
            %[t,value(3)];
            isterminal(3) = 1;
            direction(3) = -1;
        end
        
    end

end