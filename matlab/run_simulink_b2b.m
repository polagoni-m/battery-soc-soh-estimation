function run_simulink_b2b()
%RUN_SIMULINK_B2B Simulate batt_ekf_sim.slx on the cases exported by
% scripts/export_matlab_refs.py and compare with the Python reference outputs.
% Writes results/matlab/summary.json.
here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(here);
work = fullfile(here, 'work');
build_model(here);
tbl = batt_tables(root);
cases = jsondecode(fileread(fullfile(work, 'cases.json')));
res = struct('case', {}, 'steps', {}, 'max_abs_diff_soc', {}, 'max_abs_diff_x', {}, ...
    'max_abs_diff_ecm_v', {}, 'ecm_rmse_vs_measured_mv', {}, 'sim_wall_s', {});
load_system(fullfile(here, 'batt_ekf_sim.slx'));
for k = 1:numel(cases)
    c = cases(k);
    in = readmatrix(fullfile(work, [c.name '_in.csv']));
    ref = readmatrix(fullfile(work, [c.name '_py.csv']));
    n = size(in, 1);
    cfg = struct('q_ah', c.q_ah, 'sigma_v', c.sigma_v, 'sigma_i', c.sigma_i, 'sigma_vrc', c.sigma_vrc, ...
        'soc0', c.soc0, 'p0_soc', c.p0_soc, 'soc0_plant', c.soc0_plant);
    simIn = Simulink.SimulationInput('batt_ekf_sim');
    simIn = simIn.setVariable('u_in', [(0:n-1)', in]);
    simIn = simIn.setVariable('stop_time', n - 1);
    simIn = simIn.setVariable('cfg', cfg);
    simIn = simIn.setVariable('tbl', tbl);
    tic;
    out = sim(simIn);
    wall = toc;
    soc = out.soc_out(:);
    x = out.x_out;
    x = squeeze(x);
    if size(x, 1) ~= n, x = x.'; end
    vm = out.v_out(:);
    r.case = c.name;
    r.steps = n;
    r.max_abs_diff_soc = max(abs(soc - ref(:, 1)));
    r.max_abs_diff_x = max(max(abs(x - ref(:, 2:4))));
    r.max_abs_diff_ecm_v = max(abs(vm - ref(:, 5)));
    r.ecm_rmse_vs_measured_mv = 1e3 * sqrt(mean((vm - in(:, 2)).^2));
    r.sim_wall_s = round(wall, 2);
    res(end + 1) = r; %#ok<AGROW>
    fprintf('%s: n=%d soc diff %.3g, x diff %.3g, ecm v diff %.3g\n', c.name, n, ...
        r.max_abs_diff_soc, r.max_abs_diff_x, r.max_abs_diff_ecm_v);
end
close_system('batt_ekf_sim', 0);
v = ver;
names = {v.Name};
used = {'MATLAB', 'Simulink'};
prod = struct('name', {}, 'version', {});
for k = 1:numel(used)
    j = find(strcmp(names, used{k}), 1);
    prod(end + 1) = struct('name', used{k}, 'version', v(j).Version); %#ok<AGROW>
end
summary = struct('matlab_release', version('-release'), 'products_used', prod, ...
    'licence_check', struct('MATLAB', license('test', 'MATLAB'), 'Simulink', license('test', 'Simulink')), ...
    'model', 'matlab/batt_ekf_sim.slx (MATLAB Function blocks, fixed-step discrete 1 s)', 'cases', res);
outdir = fullfile(root, 'results', 'matlab');
if ~exist(outdir, 'dir'), mkdir(outdir); end
fid = fopen(fullfile(outdir, 'summary.json'), 'w');
fwrite(fid, jsonencode(summary, 'PrettyPrint', true));
fprintf(fid, '\n');
fclose(fid);
end
