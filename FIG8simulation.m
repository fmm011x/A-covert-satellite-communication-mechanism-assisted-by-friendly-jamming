
FIX_CASE1 = true;   CLAMP_ALPHA = true;

Rab = 0.5; ub = 2 ^ Rab - 1;
Rac = 1; uc = 2 ^ Rac - 1;

Ga_dBi = 30; Ga = 10 ^ (Ga_dBi / 10);
Gc_dBi = 15; Gc = 10 ^ (Gc_dBi / 10);
Gb_dBi = 15; Gb = 10 ^ (Gb_dBi / 10);
Gw_dBi = 15; Gw = 10 ^ (Gw_dBi / 10);

dc = 6e5; db = 6e5; dw = 6e5;
tao = 2; c = 3e8; fc = 2e10;
cc = ((Ga * Gc) / (dc ^ tao)) * (c / (4 * pi * fc)) ^ 2;
cw = ((Ga * Gw) / (dw ^ tao)) * (c / (4 * pi * fc)) ^ 2;
cb = ((Ga * Gb) / (db ^ tao)) * (c / (4 * pi * fc)) ^ 2;
Hab = [sqrt(cb); sqrt(cb)]; Haw = [sqrt(cw); sqrt(cw)];
ga = Hab' / norm(Hab); hw2 = ga * Haw * Haw' * ga';
Hac = [sqrt(cc); sqrt(cc)];
hc2 = ga * Hac * Hac' * ga';
hb2 = ga * Hab * Hab' * ga';

a = 3;
djw = 15e3; hjw2 = djw ^ (-a);

Pb_dBW = 20; Pb = 10 ^ (Pb_dBW / 10);
Pc_dBW = linspace(6, 14, 1000);
Pc_list = 10 .^ (Pc_dBW / 10);
Pj_dBW = 30; Pj = 10 ^ (Pj_dBW / 10);
oc2_dBW = -120; oc2 = 10 ^ (oc2_dBW / 10);
ob2_dBW = -120; ob2 = 10 ^ (ob2_dBW / 10);

Pc_v8 = Pc_list;  Pb_v8 = Pb*ones(size(Pc_list));

nb1 = zeros(size(Pc_list));
nb2 = zeros(size(Pc_list));
nb3 = zeros(size(Pc_list));
nb4 = zeros(size(Pc_list));

%%
w = 0.2; e = 0.2;
for idx = 1:length(Pc_list)
    Pc = Pc_list(idx);

    Y1 = (Pc * hc2 - uc * oc2) / (uc * Pb * hc2);
    Y2 = ub * (Pc * hb2 + ob2) / (Pb * hb2);

    k1 = Pc * hc2 - uc * oc2;
    k2 = ub * (Pc * hb2 + ob2) - Pb * hb2;

    X = e * Pj * hjw2 - Pb * hw2;
    if (k1 <= 0) || (k2 >= 0) || (e * Pj * hjw2 <= Pb * hw2)
        n = 0;
        continue;
    end

    X1 = Y1 * (e * Pj * hjw2 - Pb * hw2) - ...
    Y2 * (e * Pj * hjw2 - w * Pb * hw2);
    X2 = (Y1 * e * Pj * hjw2 - e * Pj * hjw2 + w * Pb * hw2);
    X3 = Y2 * (1 - w) - Y1;
    X4 = Y1 - 1 + w;

    cond1 = (Y2 <= Y1) && ...
    (Y1 * (e * Pj * hjw2 - Pb * hw2) < ...
    Y2 * (e * Pj * hjw2 - w * Pb * hw2)) && ...
    (Y1 * e * Pj * hjw2 <= e * Pj * hjw2 - w * Pb * hw2);
    cond2 = (Y2 > Y1) && (Y2 * (1 - w) < Y1) && ...
    (Y1 <= 1 - w);

    if cond1
        n = Rab * (e * Pj * hjw2 * (Y1 - Y2) + w * Pb * hw2 * Y2) / (Pb * hw2 * Y1);
    elseif cond2
        n = Rab * (1 - Y2 * (1 - w) / Y1);
    else
        n = 0;
    end

    nb1(idx) = n;
end
figure;
if FIX_CASE1
    nbz = reshape(nb1, 1, []);
    nbz = add_case1(nbz, Pc_v8, Pb_v8, Pj, hc2, hb2, hw2, hjw2, ub, uc, oc2, ob2, w, e, Rab);
    nb1 = reshape(nbz, size(nb1));
end
h1 = plot(Pc_list, nb1, '-', 'Color', 'r', 'LineWidth', 1.2);
hold on;

%%
w = 0.2; e = 0.3;
for idx = 1:length(Pc_list)
    Pc = Pc_list(idx);

    Y1 = (Pc * hc2 - uc * oc2) / (uc * Pb * hc2);
    Y2 = ub * (Pc * hb2 + ob2) / (Pb * hb2);

    k1 = Pc * hc2 - uc * oc2;
    k2 = ub * (Pc * hb2 + ob2) - Pb * hb2;

    X = e * Pj * hjw2 - Pb * hw2;
    if (k1 <= 0) || (k2 >= 0) || (e * Pj * hjw2 <= Pb * hw2)
        n = 0;
        continue;
    end

    X1 = Y1 * (e * Pj * hjw2 - Pb * hw2) - ...
    Y2 * (e * Pj * hjw2 - w * Pb * hw2);
    X2 = (Y1 * e * Pj * hjw2 - e * Pj * hjw2 + w * Pb * hw2);
    X3 = Y2 * (1 - w) - Y1;
    X4 = Y1 - 1 + w;

    cond1 = (Y2 <= Y1) && ...
    (Y1 * (e * Pj * hjw2 - Pb * hw2) < ...
    Y2 * (e * Pj * hjw2 - w * Pb * hw2)) && ...
    (Y1 * e * Pj * hjw2 <= e * Pj * hjw2 - w * Pb * hw2);
    cond2 = (Y2 > Y1) && (Y2 * (1 - w) < Y1) && ...
    (Y1 <= 1 - w);

    if cond1
        n = Rab * (e * Pj * hjw2 * (Y1 - Y2) + w * Pb * hw2 * Y2) / (Pb * hw2 * Y1);
    elseif cond2
        n = Rab * (1 - Y2 * (1 - w) / Y1);
    else
        n = 0;
    end

    nb2(idx) = n;
end
if FIX_CASE1
    nbz = reshape(nb2, 1, []);
    nbz = add_case1(nbz, Pc_v8, Pb_v8, Pj, hc2, hb2, hw2, hjw2, ub, uc, oc2, ob2, w, e, Rab);
    nb2 = reshape(nbz, size(nb2));
end
h2 = plot(Pc_list, nb2, '--', 'Color', 'b', 'LineWidth', 1.2);
hold on;

%%
w = 0.3; e = 0.2;
for idx = 1:length(Pc_list)
    Pc = Pc_list(idx);

    Y1 = (Pc * hc2 - uc * oc2) / (uc * Pb * hc2);
    Y2 = ub * (Pc * hb2 + ob2) / (Pb * hb2);

    k1 = Pc * hc2 - uc * oc2;
    k2 = ub * (Pc * hb2 + ob2) - Pb * hb2;

    X = e * Pj * hjw2 - Pb * hw2;
    if (k1 <= 0) || (k2 >= 0) || (e * Pj * hjw2 <= Pb * hw2)
        n = 0;
        continue;
    end

    X1 = Y1 * (e * Pj * hjw2 - Pb * hw2) - ...
    Y2 * (e * Pj * hjw2 - w * Pb * hw2);
    X2 = (Y1 * e * Pj * hjw2 - e * Pj * hjw2 + w * Pb * hw2);
    X3 = Y2 * (1 - w) - Y1;
    X4 = Y1 - 1 + w;

    cond1 = (Y2 <= Y1) && ...
    (Y1 * (e * Pj * hjw2 - Pb * hw2) < ...
    Y2 * (e * Pj * hjw2 - w * Pb * hw2)) && ...
    (Y1 * e * Pj * hjw2 <= e * Pj * hjw2 - w * Pb * hw2);
    cond2 = (Y2 > Y1) && (Y2 * (1 - w) < Y1) && ...
    (Y1 <= 1 - w);

    if cond1
        n = Rab * (e * Pj * hjw2 * (Y1 - Y2) + w * Pb * hw2 * Y2) / (Pb * hw2 * Y1);
    elseif cond2
        n = Rab * (1 - Y2 * (1 - w) / Y1);
    else
        n = 0;
    end

    nb3(idx) = n;
end
if FIX_CASE1
    nbz = reshape(nb3, 1, []);
    nbz = add_case1(nbz, Pc_v8, Pb_v8, Pj, hc2, hb2, hw2, hjw2, ub, uc, oc2, ob2, w, e, Rab);
    nb3 = reshape(nbz, size(nb3));
end
h3 = plot(Pc_list, nb3, ':', 'Color', 'k', 'LineWidth', 1.4);
hold on;

%%
w = 0.3; e = 0.3;
for idx = 1:length(Pc_list)
    Pc = Pc_list(idx);

    Y1 = (Pc * hc2 - uc * oc2) / (uc * Pb * hc2);
    Y2 = ub * (Pc * hb2 + ob2) / (Pb * hb2);

    k1 = Pc * hc2 - uc * oc2;
    k2 = ub * (Pc * hb2 + ob2) - Pb * hb2;

    X = e * Pj * hjw2 - Pb * hw2;
    if (k1 <= 0) || (k2 >= 0) || (e * Pj * hjw2 <= Pb * hw2)
        n = 0;
        continue;
    end

    X1 = Y1 * (e * Pj * hjw2 - Pb * hw2) - ...
    Y2 * (e * Pj * hjw2 - w * Pb * hw2);
    X2 = (Y1 * e * Pj * hjw2 - e * Pj * hjw2 + w * Pb * hw2);
    X3 = Y2 * (1 - w) - Y1;
    X4 = Y1 - 1 + w;

    cond1 = (Y2 <= Y1) && ...
    (Y1 * (e * Pj * hjw2 - Pb * hw2) < ...
    Y2 * (e * Pj * hjw2 - w * Pb * hw2)) && ...
    (Y1 * e * Pj * hjw2 <= e * Pj * hjw2 - w * Pb * hw2);
    cond2 = (Y2 > Y1) && (Y2 * (1 - w) < Y1) && ...
    (Y1 <= 1 - w);

    if cond1
        n = Rab * (e * Pj * hjw2 * (Y1 - Y2) + w * Pb * hw2 * Y2) / (Pb * hw2 * Y1);
    elseif cond2
        n = Rab * (1 - Y2 * (1 - w) / Y1);
    else
        n = 0;
    end

    nb4(idx) = n;
end
if FIX_CASE1
    nbz = reshape(nb4, 1, []);
    nbz = add_case1(nbz, Pc_v8, Pb_v8, Pj, hc2, hb2, hw2, hjw2, ub, uc, oc2, ob2, w, e, Rab);
    nb4 = reshape(nbz, size(nb4));
end
h4 = plot(Pc_list, nb4, '-.', 'Color', 'm', 'LineWidth', 1.2);


%% ================== 独立数值解 ==================
% 对式(33) 做一维精确数值搜索（见文件末尾 opt_numeric 说明），
% 不使用定理1 的分支划分与闭式最优解。实心黑点 = 数值解。
ng_opt = 2001;
combos = [0.2 0.2; 0.2 0.3; 0.3 0.2; 0.3 0.3];
hnum   = gobjects(1, 1);
nb_num = zeros(4, numel(Pc_list));
for kk = 1:4
    for ii = 1:numel(Pc_list)
        nb_num(kk, ii) = opt_numeric(Pc_list(ii), Pb, Pj, hc2, hb2, hw2, hjw2, ...
            ub, uc, oc2, ob2, combos(kk,1), combos(kk,2), Rab, ng_opt);
    end
end
hnum(1) = plot(Pc_list, nb_num(1,:), 'o', 'Color', 'k', 'MarkerFaceColor', 'none', ...
    'MarkerSize', 3, 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, ...
    'LineStyle', 'none', 'MarkerIndices', 1:40:numel(Pc_list));
for kk = 2:4
    plot(Pc_list, nb_num(kk,:), 'o', 'Color', 'k', 'MarkerFaceColor', 'none', ...
        'MarkerSize', 3, 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, ...
        'LineStyle', 'none', 'HandleVisibility', 'off', ...
        'MarkerIndices', 1:40:numel(Pc_list));
end
th_all = [nb1; nb2; nb3; nb4];
fprintf('fig8 : closed-form vs numerical  max|diff| = %.4f\n', ...
    max(abs(th_all(:) - nb_num(:))));

xlim([6, 22]);
ylim([0, 0.5]);
xlabel('P_c (W)', 'FontName', 'Times New Roman', 'FontSize', 12);
ylabel('最优隐蔽通信速率 (bit/s/Hz)', 'FontSize', 10);
legend([h1 h2 h3 h4 hnum(1)], '\omega = 0.2, \epsilon = 0.2', '\omega = 0.2, \epsilon = 0.3', ...
    '\omega = 0.3, \epsilon = 0.2', '\omega = 0.3, \epsilon = 0.3', ...
    '{\fontname{SimSun}数值验证}', 'Location', 'southeast', ...
    'FontName', 'Times New Roman', 'FontSize', 9);
% grid on;

%% ------------------------ 本文件局部函数 ------------------------
function [eta, a1b, a2b] = opt_numeric(Pc, Pb, Pj, hc2, hb2, hw2, hjw2, ...
                                       ub, uc, oc2, ob2, w, e, Rab, N)
% 式(33) 的数值解：固定 alpha_min 时 eta 关于 alpha_max 单调递增（式(32)），
% 故 alpha_max 取可行上界 min(1, (Upsilon_1-omega*alpha_min)/(1-omega))，
% 只需对 alpha_min 做一维密集搜索并局部细化。
% 不使用定理1 的任何分支划分，也不使用定理1 的闭式最优解。
B  = Pb*hw2;   J = Pj*hjw2;
eta = 0;  a1b = NaN;  a2b = NaN;
if e*J <= B, return; end
U1 = (Pc*hc2 - uc*oc2) / (uc*Pb*hc2);
U2 = ub*(Pc*hb2 + ob2) / (Pb*hb2);
if U1 <= 0, return; end
eJ = e*J;
s1 = eJ / (eJ - B);
g  = linspace(0, 1, N);  g = g(1:end-1);
[eta, a1b, a2b] = scan1d(g, U1, U2, eJ, B, w, Rab);
if isnan(a1b), eta = 0;  return; end
h = 2/(N - 1);
[et2, a1, a2] = scan1d(linspace(max(0, a1b-h), min(1, a1b+h), 401), ...
                       U1, U2, eJ, B, w, Rab);
if isfinite(et2) && et2 >= eta
    eta = et2;  a1b = a1;  a2b = a2;
end
if eta <= 1e-12
    eta = 0;  a1b = 0;  a2b = 0;  return;
end
if eta >= Rab - 1e-9 && s1*U2 <= 1
    a1b = U2;  a2b = min(s1*U2, 1);
end
end

function [best, a1b, a2b] = scan1d(am, U1, U2, eJ, B, w, Rab)
ax = min(1, (U1 - w*am) / (1 - w));
ok = (ax > am) & (ax*(eJ - B) >= eJ*am*(1 - 1e-9));
Vs = ax - am;  Vs(~ok) = 1;
db = (U2 - am) ./ Vs;
db = min(max(db, 0), 1);
et = Rab * (1 - db);
et(~ok) = -Inf;
[best, k] = max(et);
if ~isfinite(best)
    best = -Inf;  a1b = NaN;  a2b = NaN;
else
    a1b = am(k);  a2b = ax(k);
end
end

function eta = add_case1(eta, Pc_v, Pb_v, Pj, hc2, hb2, hw2, hjw2, ...
                         ub, uc, oc2, ob2, w, e, Rab)
% 定理1 未列出的情形1：delta_b = 0 时 eta = R_ab
for i = 1:numel(eta)
    B = Pb_v(i)*hw2;  J = Pj*hjw2;
    if e*J <= B, continue; end
    U1 = (Pc_v(i)*hc2 - uc*oc2) / (uc*Pb_v(i)*hc2);
    U2 = ub*(Pc_v(i)*hb2 + ob2) / (Pb_v(i)*hb2);
    s1 = e*J / (e*J - B);
    if U1 <= 0, continue; end
    if (U2 < U1) && (s1*U2 <= 1) && (U2*(s1*(1-w) + w) <= U1)
        eta(i) = max(eta(i), Rab);
    end
end
end

function [bmax_s, bmin_s] = add_case1_alpha(bmax_s, bmin_s, Pc_v, Pb_v, Pj, ...
              hc2, hb2, hw2, hjw2, ub, uc, oc2, ob2, w, e)
% 情形1 可行时，alpha 取最简代表点：alpha_min = U2，alpha_max = s1*U2
for i = 1:numel(bmax_s)
    B = Pb_v(i)*hw2;  J = Pj*hjw2;
    if e*J <= B, continue; end
    U1 = (Pc_v(i)*hc2 - uc*oc2) / (uc*Pb_v(i)*hc2);
    U2 = ub*(Pc_v(i)*hb2 + ob2) / (Pb_v(i)*hb2);
    s1 = e*J / (e*J - B);
    if U1 <= 0, continue; end
    if (U2 < U1) && (s1*U2 <= 1) && (U2*(s1*(1-w) + w) <= U1)
        bmin_s(i) = U2;
        bmax_s(i) = s1*U2;
    end
end
end
