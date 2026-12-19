function [v, soc, vrc] = ecm_step(soc, vrc, i, T, dt, q_ah, tbl)
%ECM_STEP Open-loop 2RC Thevenin model: terminal voltage at this sample, then advance.
[ocv, ~, r0, r, tau] = cell_lookup(soc, T, tbl);
v = ocv - r0 * i - (vrc(1) + vrc(2));
a = exp(-dt ./ tau);
vrc = [a(1) * vrc(1) + r(1) * (1 - a(1)) * i; a(2) * vrc(2) + r(2) * (1 - a(2)) * i];
soc = soc - dt * i / (3600 * q_ah);
end
