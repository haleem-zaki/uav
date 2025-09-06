```matlab
function [results] = run_aero_project(run_options)
% RUN_AERO_PROJECT - High-level runner that sets all options and executes the project.
%
% This is the "third function" you requested: it assembles all options (all sections),
% runs the generator/optimizer/evaluation/export flow, and returns a results struct.
%
% Usage:
%   results = run_aero_project();           % runs with defaults
%   results = run_aero_project(options);    % run with custom options struct
%
% The function calls aero_toolbox(...) (the consolidated single-file toolbox).
%
% Output:
%   results - struct with fields: tables, optimal_params, metrics, output_dir

% ---------------------- Defaults / full options -------------------------
if nargin < 1 || isempty(run_options)
    run_options = struct();
end

% Output dir
if ~isfield(run_options, 'output_dir') || isempty(run_options.output_dir)
    run_options.output_dir = fullfile(pwd, 'aero_project_results');
end
if ~isfolder(run_options.output_dir), mkdir(run_options.output_dir); end

% Aero table options (all sections)
run_options.aero_options = struct();
run_options.aero_options.include_unsteady_lift = false;
run_options.aero_options.engine_time_constant = 0.2;
run_options.aero_options.interp_method = 'linear';
run_options.aero_options.extrap_method = 'clamp';
run_options.aero_options.save_mat = true;
run_options.aero_options.filename = fullfile(run_options.output_dir, 'aero_tables_baseline.mat');

% Design ranges example (you can replace with custom arrays)
run_options.aero_options.design.alpha_range = (-15:0.5:25);
run_options.aero_options.design.de_range = (-25:2.5:25);
run_options.aero_options.design.Mach_range = [0 0.05 0.1 0.15 0.2 0.25 0.3 0.4 0.5 0.6 0.75 0.85];
run_options.aero_options.uav_specs.mass_empty = 220;
run_options.aero_options.uav_specs.mass_payload = 320;
run_options.aero_options.uav_specs.max_thrust = 3500;

% Physical bounds and slope bounds
run_options.aero_options.phys_bounds.CL = [-3.5, 3.5];
run_options.aero_options.phys_bounds.CD = [1e-4, 1.5];
run_options.aero_options.slope_bounds.dCL_dalpha = [3.0, 7.0];
run_options.aero_options.slope_bounds.dCm_dalpha = [-1.0, -0.1];

% Optimizer options (full)
run_options.solver = 'fmincon';    % or 'patternsearch'
run_options.max_evals = 200;
run_options.weights.trim = 10;
run_options.weights.deflection = 0.5;
run_options.weights.smoothness = 1e-3;
run_options.weights.physical = 100;
run_options.output_dir = run_options.output_dir;
run_options.aero_options = run_options.aero_options; % pass-through

% Initial params (optional)
run_options.initial_params = []; % zeros by default inside optimizer

% ---------------------- Run sequence -------------------------
fprintf('RUN_AERO_PROJECT: Generating baseline tables...\n');
baseline_tables = aero_toolbox('generate_tables', run_options.aero_options);

fprintf('RUN_AERO_PROJECT: Running optimization (solver: %s)...\n', run_options.solver);
opt_opts = run_options;
opt_opts.solver = run_options.solver;
opt_opts.max_evals = run_options.max_evals;
opt_opts.weights = run_options.weights;
opt_opts.output_dir = run_options.output_dir;
[optimized_tables, optimal_params, metrics] = aero_toolbox('optimize', opt_opts);

fprintf('RUN_AERO_PROJECT: Evaluating optimized tables...\n');
eval_results = aero_toolbox('evaluate', optimized_tables);

fprintf('RUN_AERO_PROJECT: Exporting CSV and generating report...\n');
csv_dir = fullfile(run_options.output_dir, 'csv_export');
aero_toolbox('export_csv', optimized_tables, csv_dir);
aero_toolbox('report', optimized_tables, optimal_params, metrics, run_options, run_options.output_dir);

% Assemble results
results = struct();
results.output_dir = run_options.output_dir;
results.baseline_tables = baseline_tables;
results.optimized_tables = optimized_tables;
results.optimal_params = optimal_params;
results.metrics = metrics;
results.eval_results = eval_results;
results.csv_dir = csv_dir;

fprintf('RUN_AERO_PROJECT: Completed. Results saved in %s\n', run_options.output_dir);
end
```