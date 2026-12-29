%
% Copyright (c) The acados authors.
%
% This file is part of acados.
%
% Licensed under the 2-Clause BSD License.

clear all
addpath(fullfile('..','getting_started'));

% extensive_example_ocp;


%% get available simulink_opts with default options
simulink_opts = AcadosOcpSimulinkOptions();

% manipulate simulink_opts

% inputs
simulink_opts.inputs.cost_W_0 = 1;
simulink_opts.inputs.cost_W = 1;
simulink_opts.inputs.cost_W_e = 1;
simulink_opts.inputs.x_init = 1;
simulink_opts.inputs.reset_solver = 1;
simulink_opts.inputs.reset_flags = 1;

% outputs
simulink_opts.outputs.utraj = 1;
simulink_opts.outputs.xtraj = 1;
simulink_opts.outputs.cost_value = 1;

simulink_opts.samplingtime = '-1';
    % 't0' (default) - use time step between shooting node 0 and 1
    % '-1' - inherit sampling time from other parts of simulink model

% set time step for code generated integrator - default is length of first
% time step of ocp object

%% run minimal example
minimal_example_ocp;


%% Compile Sfunctions
cd(ocp.code_gen_options.code_export_directory);

make_sfun_sim; % integrator
make_sfun; % ocp solver

%% Copy Simulink example blocks into code_export_directory
source_folder = fullfile(pwd, '..', '..', 'getting_started');
target_folder = pwd;
copyfile( fullfile(source_folder, 'simulink_model_advanced_closed_loop.slx'), target_folder );

%% Run Simulink example block
out_sim = sim('simulink_model_advanced_closed_loop', 'SaveOutput', 'on');

disp('successfully ran simulink_model_advanced_closed_loop');

cd ..

%% reference
% uncomment to store
% u_signal = out_sim.logsout.getElement('u');
% simulink_u_traj_ref = u_signal.Values.Data;
% save('simulink_u_traj_ref.mat', 'simulink_u_traj_ref');
load('simulink_u_traj_ref.mat')

%% evaluate output
u_signal = out_sim.logsout.getElement('u');
uvals = u_signal.Values.Data;

fprintf('\nTest results on SIMULINK simulation.\n')

% compare u trajectory
err_vs_ref = norm(simulink_u_traj_ref - uvals);
TOL = 5e-5;
disp(['Norm of control traj. wrt. reference solution is: ',...
    num2str(err_vs_ref, '%e'), ' test TOL = ', num2str(TOL)]);

if err_vs_ref > TOL
    error('Failed.')
end

% sanity check on cost values
cost_signal = out_sim.logsout.getElement('cost_val');
cost_vals = cost_signal.Values.Data;

if ~issorted(cost_vals,'strictdescend')
    error('cost_values should be monotonically decreasing for this example.');
else
    disp('cost_values are monotonically decreasing.');
end

% sanity check on status values
status_signal = out_sim.logsout.getElement('ocp_solver_status');
status_vals = status_signal.Values.Data;
if any(status_vals)
    error('OCP solver status should be always zero on this example');
else
    disp('OCP solver status is always zero.');
end


