%
% Copyright (c) The acados authors.
%
% This file is part of acados.
%
% Licensed under the 2-Clause BSD License.

%
% Test solver options given as tunable S-function (mask) parameters:
% they are changed between simulations without recompiling the S-function.

clear all;
check_acados_requirements()

%% OCP
ocp = create_pendulum_ocp();
ocp.name = 'sfun_solver_opts';
% start closer to the upright position than the default x0 = [0; pi; 0; 0] (swing-up):
% the solver is initialized with x0, so this also gives a better initial guess
ocp.constraints.x0 = [0; pi/2; 0; 0];
ocp.solver_options.nlp_solver_max_iter = 50;
ocp.solver_options.nlp_solver_tol_stat = 1e-5;
ocp.solver_options.nlp_solver_tol_eq = 1e-5;
ocp.solver_options.nlp_solver_tol_ineq = 1e-5;
ocp.solver_options.nlp_solver_tol_comp = 1e-5;

% set all input port flags to zero, we use the fixed x0 from code generation
ocp.simulink_opts = AcadosOcpSimulinkOptions();
input_names = properties(ocp.simulink_opts.inputs);
for i = 1:numel(input_names)
    ocp.simulink_opts.inputs.(input_names{i}) = 0;
end

% set all output port flags to zero.
output_names = properties(ocp.simulink_opts.outputs);
for i = 1:numel(output_names)
    ocp.simulink_opts.outputs.(output_names{i}) = 0;
end

% we only check solver status and number of SQP iterations, so we add them as outputs
ocp.simulink_opts.outputs.solver_status = 1;
ocp.simulink_opts.outputs.sqp_iter = 1;

%% reference solve
ocp_solver = AcadosOcpSolver(ocp);
ocp_solver.solve();
status_ref = ocp_solver.get('status');
sqp_iter_ref = ocp_solver.get('sqp_iter');
if status_ref ~= 0
    error('Reference solve failed with status %d.', status_ref);
end
if sqp_iter_ref < 3
    error('Reference solve needs at least 3 SQP iterations for this test, got %d.', sqp_iter_ref);
end
fprintf('reference solve: status %d, sqp_iter %d\n', status_ref, sqp_iter_ref);

%% generate S-function and Simulink block (only once)
original_directory = pwd;
cd(ocp.code_gen_options.code_export_directory);
simulink_model = [ocp.name '_ocp_solver_simulink_block'];
if bdIsLoaded(simulink_model)
    close_system(simulink_model, 0);
end
make_sfun;

load_system(fullfile(pwd, [simulink_model '.slx']));
sfun_block = [simulink_model '/' ocp.name '_ocp_solver'];

add_block('simulink/Sinks/To Workspace', [simulink_model '/status_sink'], ...
    'VariableName', 'status_sim', 'SaveFormat', 'Array');
add_block('simulink/Sinks/To Workspace', [simulink_model '/sqp_iter_sink'], ...
    'VariableName', 'sqp_iter_sim', 'SaveFormat', 'Array');
add_line(simulink_model, [ocp.name '_ocp_solver/1'], 'status_sink/1', 'autorouting', 'on');
add_line(simulink_model, [ocp.name '_ocp_solver/2'], 'sqp_iter_sink/1', 'autorouting', 'on');

sfun_file = dir(['acados_solver_sfunction_' ocp.name '.' mexext]);
sfun_timestamp = sfun_file.datenum;

%% check mask parameters
mask_names = get_param(sfun_block, 'MaskNames');
for name = {'nlp_solver_max_iter', 'tol_stat', 'tol_eq', 'tol_ineq', 'tol_comp', 'qp_tol_stat', 'qp_mu0', 'print_level'}
    if ~any(strcmp(mask_names, name{1}))
        error('Mask parameter %s missing.', name{1});
    end
end
if any(strcmp(mask_names, 'rti_phase'))
    error('rti_phase should only be available for SQP_RTI.');
end

%% 1) all NaN: options from code generation
[status, sqp_iter] = run_sim(simulink_model);
fprintf('all NaN: status %d, sqp_iter %d\n', status, sqp_iter);
if status ~= status_ref || sqp_iter ~= sqp_iter_ref
    error('All parameters NaN: expected status %d, sqp_iter %d, got %d, %d.', ...
        status_ref, sqp_iter_ref, status, sqp_iter);
end

%% 2) reduce nlp_solver_max_iter
max_iter = 2;
set_param(sfun_block, 'nlp_solver_max_iter', num2str(max_iter));
[status, sqp_iter] = run_sim(simulink_model);
fprintf('nlp_solver_max_iter = %d: status %d, sqp_iter %d\n', max_iter, status, sqp_iter);
if status ~= 2 || sqp_iter ~= max_iter
    error('nlp_solver_max_iter = %d: expected status 2 (max iter), sqp_iter %d, got %d, %d.', ...
        max_iter, max_iter, status, sqp_iter);
end
set_param(sfun_block, 'nlp_solver_max_iter', 'NaN');

%% 3) loose NLP tolerances
for name = {'tol_stat', 'tol_eq', 'tol_ineq', 'tol_comp'}
    set_param(sfun_block, name{1}, '1e-1');
end
[status, sqp_iter] = run_sim(simulink_model);
fprintf('loose tolerances: status %d, sqp_iter %d\n', status, sqp_iter);
if status ~= 0 || sqp_iter >= sqp_iter_ref
    error('loose tolerances: expected status 0 and less than %d iterations, got %d, %d.', ...
        sqp_iter_ref, status, sqp_iter);
end
for name = {'tol_stat', 'tol_eq', 'tol_ineq', 'tol_comp'}
    set_param(sfun_block, name{1}, 'NaN');
end

%% 4) back to all NaN: same as code generation
[status, sqp_iter] = run_sim(simulink_model);
if status ~= status_ref || sqp_iter ~= sqp_iter_ref
    error('reset to NaN: expected status %d, sqp_iter %d, got %d, %d.', ...
        status_ref, sqp_iter_ref, status, sqp_iter);
end

%% 5) invalid value is rejected
% Simulink calls mdlCheckParameters already in set_param, otherwise at the start of the simulation
caught = false;
try
    set_param(sfun_block, 'nlp_solver_max_iter', num2str(ocp.solver_options.nlp_solver_max_iter + 1));
    run_sim(simulink_model);
catch err
    caught = true;
    fprintf('invalid nlp_solver_max_iter rejected as expected:\n  %s\n', err.message);
end
if ~caught
    error('increasing nlp_solver_max_iter above the code generation value should raise an error.');
end
set_param(sfun_block, 'nlp_solver_max_iter', 'NaN');

%% 6) block without parameters (backwards compatible): options from code generation
set_param(sfun_block, 'Parameters', '');
[status, sqp_iter] = run_sim(simulink_model);
if status ~= status_ref || sqp_iter ~= sqp_iter_ref
    error('No parameters: expected status %d, sqp_iter %d, got %d, %d.', ...
        status_ref, sqp_iter_ref, status, sqp_iter);
end

%% S-function was not recompiled
sfun_file = dir(['acados_solver_sfunction_' ocp.name '.' mexext]);
if sfun_file.datenum ~= sfun_timestamp
    error('S-function was recompiled.');
end

close_system(simulink_model, 0);
cd(original_directory);
disp('Solver options as S-function parameters work as expected.');


function [status, sqp_iter] = run_sim(simulink_model)
    % first sample only: later samples are warm started
    sim_output = sim(simulink_model, 'StopTime', '0', 'ReturnWorkspaceOutputs', 'on');
    status = sim_output.get('status_sim');
    sqp_iter = sim_output.get('sqp_iter_sim');
    status = status(1);
    sqp_iter = sqp_iter(1);
end
