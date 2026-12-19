function [soc_post, x, P] = ekf_step(x, P, i, v, T, dt, cfg, tbl)
%EKF_STEP 2RC EKF step: correct with v, return the posterior SOC, predict with i.
% Mirrors batt/estimators.py (EKF) and c/src/batt_ekf.c operation by operation.
[~, ~, r0, r, tau] = cell_lookup(x(1), T, tbl);
a = [1, exp(-dt / tau(1)), exp(-dt / tau(2))];
b = [r(1) * (1 - a(2)), r(2) * (1 - a(3))];
[~, slope] = cell_lookup(min(max(x(1), 0), 1), T, tbl);
[ocv, ~] = cell_lookup(x(1), T, tbl);
C = [slope, -1, -1];
innov = v - ((ocv - r0 * i) - (x(2) + x(3)));
CP = zeros(1, 3);
for n = 1:3
    CP(n) = C(1) * P(1, n) + C(2) * P(2, n) + C(3) * P(3, n);
end
S = CP(1) * C(1) + CP(2) * C(2) + CP(3) * C(3) + cfg.sigma_v * cfg.sigma_v;
K = zeros(3, 1);
for m = 1:3
    K(m) = (P(m, 1) * C(1) + P(m, 2) * C(2) + P(m, 3) * C(3)) / S;
end
x = x + K * innov;
P = P - K * CP;
P = 0.5 * (P + P');
soc_post = x(1);
x = [x(1) - dt * i / (3600 * cfg.q_ah); a(2) * x(2) + b(1) * i; a(3) * x(3) + b(2) * i];
t = dt * cfg.sigma_i / (3600 * cfg.q_ah);
qd = [t * t, cfg.sigma_vrc^2, cfg.sigma_vrc^2];
for m = 1:3
    for n = 1:3
        P(m, n) = (a(m) * P(m, n)) * a(n) + (m == n) * qd(m);
    end
end
end
