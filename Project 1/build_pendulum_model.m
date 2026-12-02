function build_pendulum_model
% Builds the Simulink "environment" pendulum_rl.slx for part (b).
% Structure follows Fig. 4.7 of the design projects book (Demo 4.3):
%
%   0 --> (+) Sum --> State-Space (A,B,C=I,D=0, x0) --+--> x  (To Workspace)
%          (-)^                                        |
%           |                                          |
%           +----------- Gain  F*u  <------------------+      (feedback, policy F_k)
%
%   u = 0 - F*x is the Sum output (logged as u).  Clock is logged as t.
%   Upper reward loop (Fig. 1.1 of the book), added to measure the cost:
%       rho = 0.5*(x'*R1*x + u'*R2*u)  -->  Integrator  -->  J(t)
%
% Workspace variables the model uses (defined by pendulum_partB.m):
%   A, B, x0, F, R1, R2
mdl='pendulum_rl';
if bdIsLoaded(mdl), close_system(mdl,0); end
if exist([mdl '.slx'],'file'), delete([mdl '.slx']); end
new_system(mdl); open_system(mdl);

% ---------------- main loop (as in Fig. 4.7) ----------------
add_block('simulink/Sources/Constant',[mdl '/Reference 0'], ...
    'Value','zeros(2,1)','Position',[30 95 80 125]);
add_block('simulink/Math Operations/Sum',[mdl '/Sum'], ...
    'Inputs','+-','Position',[130 90 160 130]);
add_block('simulink/Continuous/State-Space',[mdl '/Plant'], ...
    'A','A','B','B','C','eye(6)','D','zeros(6,2)','X0','x0', ...
    'Position',[220 85 350 135]);
add_block('simulink/Math Operations/Gain',[mdl '/Gain F'], ...
    'Gain','F','Multiplication','Matrix(K*u)', ...
    'Orientation','left','Position',[220 200 350 250]);

% ---------------- logging ----------------
add_block('simulink/Sources/Clock',[mdl '/Clock'],'Position',[220 20 250 40]);
add_block('simulink/Sinks/To Workspace',[mdl '/log_t'], ...
    'VariableName','t','SaveFormat','Array','Position',[290 15 360 45]);
add_block('simulink/Sinks/To Workspace',[mdl '/log_x'], ...
    'VariableName','x','SaveFormat','Array','Position',[460 90 530 120]);
add_block('simulink/Sinks/To Workspace',[mdl '/log_u'], ...
    'VariableName','u','SaveFormat','Array','Position',[130 160 200 190]);

% ---------------- reward (cost) loop ----------------
add_block('simulink/Math Operations/Gain',[mdl '/R1'], ...
    'Gain','R1','Multiplication','Matrix(K*u)','Position',[460 300 520 330]);
add_block('simulink/Math Operations/Dot Product',[mdl '/xRx'], ...
    'Position',[570 295 610 345]);
add_block('simulink/Math Operations/Gain',[mdl '/R2'], ...
    'Gain','R2','Multiplication','Matrix(K*u)','Position',[460 380 520 410]);
add_block('simulink/Math Operations/Dot Product',[mdl '/uRu'], ...
    'Position',[570 375 610 425]);
add_block('simulink/Math Operations/Sum',[mdl '/Sum cost'], ...
    'Inputs','++','Position',[660 335 690 385]);
add_block('simulink/Math Operations/Gain',[mdl '/half'], ...
    'Gain','0.5','Position',[720 345 760 375]);
add_block('simulink/Continuous/Integrator',[mdl '/Jint'], ...
    'Position',[790 340 830 380]);
add_block('simulink/Sinks/To Workspace',[mdl '/log_J'], ...
    'VariableName','J','SaveFormat','Array','Position',[870 345 940 375]);

% ---------------- wiring ----------------
ar={'autorouting','on'};
add_line(mdl,'Reference 0/1','Sum/1',ar{:});
add_line(mdl,'Sum/1','Plant/1',ar{:});           % u = 0 - F*x enters the plant
add_line(mdl,'Plant/1','Gain F/1',ar{:});        % x -> agent (policy)
add_line(mdl,'Gain F/1','Sum/2',ar{:});          % F*x -> subtracted at the Sum
add_line(mdl,'Plant/1','log_x/1',ar{:});
add_line(mdl,'Sum/1','log_u/1',ar{:});
add_line(mdl,'Clock/1','log_t/1',ar{:});
% reward loop
add_line(mdl,'Plant/1','R1/1',ar{:});
add_line(mdl,'R1/1','xRx/1',ar{:});
add_line(mdl,'Plant/1','xRx/2',ar{:});
add_line(mdl,'Sum/1','R2/1',ar{:});
add_line(mdl,'R2/1','uRu/1',ar{:});
add_line(mdl,'Sum/1','uRu/2',ar{:});
add_line(mdl,'xRx/1','Sum cost/1',ar{:});
add_line(mdl,'uRu/1','Sum cost/2',ar{:});
add_line(mdl,'Sum cost/1','half/1',ar{:});
add_line(mdl,'half/1','Jint/1',ar{:});
add_line(mdl,'Jint/1','log_J/1',ar{:});

% ---------------- solver: fixed step 1 ms, 5 s ----------------
% (the closed loops of the first policies are stiff, poles near -80)
set_param(mdl,'Solver','ode4','FixedStep','0.001','StopTime','5', ...
    'ReturnWorkspaceOutputs','on');
save_system(mdl);
disp('pendulum_rl.slx created. Open it to screenshot the block diagram for the report.');
end