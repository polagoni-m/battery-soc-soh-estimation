function tbl = batt_tables(root)
%BATT_TABLES Load the identified OCV and 2RC tables (results/ecm) into a struct.
ocv = jsondecode(fileread(fullfile(root, 'results', 'ecm', 'ocv_table.json')));
p = jsondecode(fileread(fullfile(root, 'results', 'ecm', 'ecm_2rc.json')));
tbl.ocv_T = ocv.temps(:)';
tbl.ocv_tab = ocv.ocv;                 % nT x nS
tbl.ocv_h = ocv.soc(2) - ocv.soc(1);
tbl.q_ah = ocv.q_ah(:)';
tbl.par_T = p.temps(:)';
tbl.par_h = p.soc(2) - p.soc(1);
tbl.r0 = p.r0;                         % nT x nS
tbl.r1 = squeeze(p.r(1, :, :));
tbl.r2 = squeeze(p.r(2, :, :));
tbl.tau1 = squeeze(p.tau(1, :, :));
tbl.tau2 = squeeze(p.tau(2, :, :));
end
