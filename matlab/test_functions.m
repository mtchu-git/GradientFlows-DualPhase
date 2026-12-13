% This script is to test whether gradient and hessian can be generated 
% analytically/symbolically by the matlab. This is not numerical gradient.

clear all, clf, clc

%%

example = 'example_01';

switch lower(example)
    
    case 'example_01'
        disp('This is Equilibrium Combustion')
        m = 5
        x = sym(zeros(m,1));
        for k = 1:m
            x(k) = sym(sprintf('x%d', k));
        end
        
        r = 10;
        r5 = 0.193;
        r6 = 4.10622e-4;
        r7 = 5.45177e-4;
        r8 = 4.4975e-7;
        r9 = 3.40735e-5;
        r10 = 9.615e-7;
        
        r = sym(zeros(m,1));
        
        r(1) = x(1)*x(2) + x(1) - 3*x(5);
        r(2) = 2*x(1)*x(2) + x(1) + 3*r10*x(2)^2 + x(2)*x(3)^2 + r7*x(2)*x(3)...
            + r9*x(2)*x(4) + r8*x(2) - r*x(5);
        r(3) = 2*x(2)*x(3)^2 + r7*x(2)*x(3) + 2*r5*x(3)^2 +r6*x(3) - 8*x(5);
        r(4) = r9*x(2)*x(4) + 2*x(4)^2 - 4*r*x(5);
        r(5) = x(1)*x(2) + x(1) + r10*x(2)^2 + x(2)*x(3)^2 + r7*x(2)*x(3) ...
            + r9*x(2)*x(4) + r8*x(2) + r5*x(3)^2 + r6*x(3) + x(4)^2 -1;

    end

%% Prepare the functions

f = .5* norm(r)^2;

grad = gradient(f,[x]);
hess = hessian(f,[x]);

matlabFunction(f,'file','original_r','vars',{x},'outputs',{'original_f'});
matlabFunction(grad,'file','gradieng_Phi','vars',{x},'outputs',{'grad'});
matlabFunction(hess,'file','hessian_Phi','vars',{x},'outputs',{'hess'});

