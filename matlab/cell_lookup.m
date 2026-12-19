function [ocv, slope, r0, r, tau] = cell_lookup(s, T, tbl)
%CELL_LOOKUP Same bilinear lookups as batt.estimators.FastTables / c/src/batt_ekf.c.
[jt, wt] = tidx(tbl.ocv_T, T);
sc = min(max(s, 0), 1);
[k, ws] = sidx(sc, tbl.ocv_h, size(tbl.ocv_tab, 2));
lo = tbl.ocv_tab(jt, :); hi = tbl.ocv_tab(jt + 1, :);
y0 = (1 - wt) * lo(k) + wt * hi(k);
y1 = (1 - wt) * lo(k + 1) + wt * hi(k + 1);
slope = (y1 - y0) / tbl.ocv_h;
ocv = y0 + ws * (y1 - y0);
if s > 1 || s < 0
    ocv = ocv + (s - sc) * slope;
end
[jt, wt] = tidx(tbl.par_T, T);
[k, ws] = sidx(sc, tbl.par_h, size(tbl.r0, 2));
r0 = bil(tbl.r0, jt, wt, k, ws);
r = [bil(tbl.r1, jt, wt, k, ws), bil(tbl.r2, jt, wt, k, ws)];
tau = [bil(tbl.tau1, jt, wt, k, ws), bil(tbl.tau2, jt, wt, k, ws)];
end

function v = bil(tab, jt, wt, k, ws)
a = tab(jt, :); b = tab(jt + 1, :);
v = (1 - wt) * ((1 - ws) * a(k) + ws * a(k + 1)) + wt * ((1 - ws) * b(k) + ws * b(k + 1));
end

function [j, w] = tidx(temps, T)
n = numel(temps);
if T <= temps(1)
    j = 1; w = 0; return
end
if T >= temps(n)
    j = n - 1; w = 1; return
end
j = 1;
while T > temps(j + 1)
    j = j + 1;
end
w = (T - temps(j)) / (temps(j + 1) - temps(j));
end

function [k, w] = sidx(s, h, n)
% 1-based version of the Python/C index: k0 = floor(s/h) (0-based)
if s <= 0
    k = 1; w = 0; return
end
k0 = floor(s / h);   % s >= 0 here, so floor == C int truncation
if k0 > n - 2
    k = n - 1; w = 1; return
end
k = k0 + 1;
w = (s - k0 * h) / h;
end
