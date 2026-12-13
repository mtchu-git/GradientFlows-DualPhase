function [T,Y,S,Z] = test_refine;

% The purpose of this scrip is to demonstrate how the option "Refine" 
% works.
%
% It does increase the output points, but it should not have 
% affect the true step sizes used internally.


options = odeset('RelTol',1e-4,'AbsTol',[1e-4 1e-4 1e-5]);
options = odeset(options,'Stats','on');
options = odeset(options,'Refine',10);

sol = ode15s(@rigid,[0 12],[0 1 1],options);

T = sol.x;
Y = sol.y';
Nsteps = sol.stats.nsteps
[T(1,end),T(1,end-1),T(1,end-10)]

% Conclusion for the above experiments:
%
% When the structured output "sol" is used, sol.x stores only the step-sized 
% points, not those of refined points. In other words, "Refine" has no effect 
% on sol solutions.

disp('Output without using the sol array')

options02 = odeset('RelTol',1e-4,'AbsTol',[1e-4 1e-4 1e-5]);
options02 = odeset(options02,'Stats','on');
options02 = odeset(options02,'Refine',10);
[S,Z] = ode15s(@rigid,[0 12],[0 1 1],options02);
[S(end,1),S(end-1,1),S(end-10,1)]

% Cnclusion for the above experiments:
%
% When the output "[S,Z]" is used, S stores both step-sized points as well
% as those refined points, whereas the refined solutions are obtained
% perhaps by interpolation methods. It does NOT affect the total "stats"
% data.


plot(T,Y(:,1),'-',T,Y(:,2),'-.',T,Y(:,3),'.')

function dy = rigid(t,y)
dy = zeros(3,1);    % a column vector
dy(1) = y(2) * y(3);
dy(2) = -y(1) * y(3);
dy(3) = -0.51 * y(1) * y(2);
end

end