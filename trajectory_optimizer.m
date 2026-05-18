import casadi.*
 
fprintf('\n=== Trajectory Optimizer ===\n');
 
%% ── Параметры ────────────────────────────────────────────────────────────────
m   = P.vehicle.mass;
g   = 9.81;
mu  = P.tires.mu_base * P.weather.grip_factor;
 
rho = P.weather.air_density;
A   = P.aero.frontal_area;
Cd  = P.aero.Cd;
Cl  = abs(P.aero.Cl);   % знак снят: Cl > 0 = прижим вниз
 
if isfield(P.vehicle, 'v_max')
    v_max = P.vehicle.v_max;
else
    v_max = 212 / 3.6;   % ~212 км/ч для Supra GT4
end
v_min   = 5.0;                     % [м/с]
n_limit = track.width / 2 * 0.85;  % 15% отступ от бордюра
ax_max  = mu * g;
ay_max  = mu * g;
 
%% ── Дискретизация ────────────────────────────────────────────────────────────
N   = length(track.s) - 1;   % число интервалов
ds  = diff(track.s);          % N×1
kap = track.curvature(1:N);   % кривизна осевой, N×1
grd = track.grade(1:N);       % уклон, N×1
 
%% ── Символьные переменные (MX) ───────────────────────────────────────────────
n_var  = MX.sym('n',  N+1, 1);
xi_var = MX.sym('xi', N+1, 1);
v_var  = MX.sym('v',  N+1, 1);
ax_var = MX.sym('ax', N,   1);
ay_var = MX.sym('ay', N,   1);
 
%% ── Целевая функция: min T = ∫ ds/v ─────────────────────────────────────────
v_mid = (v_var(1:N) + v_var(2:N+1)) / 2;
J     = sum(ds ./ v_mid);
 
%% ── Ограничения ──────────────────────────────────────────────────────────────
g_dyn  = cell(3*N, 1);   % равенства:    динамика
g_fric = cell(N,   1);   % неравенства:  круг трения ≤ 1
 
for k = 1:N
    n_k  = n_var(k);   xi_k = xi_var(k);  v_k  = v_var(k);
    ax_k = ax_var(k);  ay_k = ay_var(k);
 
    q_k    = 0.5 * rho * v_k^2;
    F_drag = q_k * Cd * A / m;   % [м/с²]
    F_down = q_k * Cl * A / m;   % [м/с²] — прижим
 
    % Уравнения движения в криволинейных координатах Френе–Серре
    denom  = 1 - n_k * kap(k);
    dn_ds  =  xi_k / (denom + 1e-6);
    dxi_ds =  ay_k / (v_k^2 + 1e-6) - kap(k);
    dv_ds  = (ax_k - g * sin(grd(k)) - F_drag) / (v_k + 1e-6);
 
    g_dyn{3*(k-1)+1} = n_var(k+1)  - (n_k  + ds(k) * dn_ds);
    g_dyn{3*(k-1)+2} = xi_var(k+1) - (xi_k + ds(k) * dxi_ds);
    g_dyn{3*(k-1)+3} = v_var(k+1)  - (v_k  + ds(k) * dv_ds);
 
    % Расширенный круг трения с аэродинамическим прижимом
    mu_eff    = mu * (1 + F_down / g);
    g_fric{k} = (ax_k / (mu_eff * g))^2 + (ay_k / (mu_eff * g))^2;
end
 
G_all = [vertcat(g_dyn{:}); vertcat(g_fric{:})];
 
%% ── Вектор решения и индексы ─────────────────────────────────────────────────
w   = [n_var; xi_var; v_var; ax_var; ay_var];
n_w = 3*(N+1) + 2*N;
 
idx_n  = 1           : (N+1);
idx_xi = (N+1)+1     : 2*(N+1);
idx_v  = 2*(N+1)+1   : 3*(N+1);
idx_ax = 3*(N+1)+1   : 3*(N+1)+N;
idx_ay = 3*(N+1)+N+1 : 3*(N+1)+2*N;
 
assert(idx_ay(end) == n_w, 'idx_ay(end)=%d ~= n_w=%d', idx_ay(end), n_w);
 
%% ── Границы переменных ───────────────────────────────────────────────────────
lbw = -inf(n_w, 1);   ubw = inf(n_w, 1);
 
lbw(idx_n)  = -n_limit;   ubw(idx_n)  =  n_limit;
lbw(idx_xi) = -0.35;       ubw(idx_xi) =  0.35;
lbw(idx_v)  =  v_min;      ubw(idx_v)  =  v_max;
lbw(idx_ax) = -ax_max;     ubw(idx_ax) =  ax_max;
lbw(idx_ay) = -ay_max;     ubw(idx_ay) =  ay_max;
 
% Граничные условия замкнутого круга
lbw(idx_n(1))    = 0;  ubw(idx_n(1))    = 0;
lbw(idx_xi(1))   = 0;  ubw(idx_xi(1))   = 0;
lbw(idx_n(end))  = 0;  ubw(idx_n(end))  = 0;
lbw(idx_xi(end)) = 0;  ubw(idx_xi(end)) = 0;
 
lbg = [zeros(3*N, 1); -inf(N, 1)];
ubg = [zeros(3*N, 1);  ones(N, 1)];
 
%% ── Начальное приближение (осевая линия, скорость из кривизны) ───────────────
v0 = sqrt(mu * g ./ (abs(track.curvature) + 1e-4));   % N+1 элементов
v0 = min(v_max, max(v_min, v0));
 
w0 = [zeros(N+1,1); zeros(N+1,1); v0; zeros(N,1); zeros(N,1)];
assert(length(w0) == n_w, 'w0 size %d ~= n_w %d', length(w0), n_w);
 
%% ── Решение NLP ──────────────────────────────────────────────────────────────
nlp  = struct('f', J, 'x', w, 'g', G_all);
opts = struct();
opts.ipopt.max_iter              = 3000;
opts.ipopt.tol                   = 1e-5;
opts.ipopt.constr_viol_tol       = 1e-5;
opts.ipopt.print_level           = 3;
opts.ipopt.linear_solver         = 'mumps';
opts.ipopt.warm_start_init_point = 'yes';
opts.ipopt.nlp_scaling_method    = 'gradient-based';
 
solver = nlpsol('solver', 'ipopt', nlp, opts);
fprintf('  NLP: %d переменных, %d ограничений\n', n_w, length(ubg));
 
tic;
sol     = solver('x0', w0, 'lbx', lbw, 'ubx', ubw, 'lbg', lbg, 'ubg', ubg);
t_solve = toc;
 
stats = solver.stats();
fprintf('  IPOPT: %s  (%.1f с, %d итераций)\n', ...
    stats.return_status, t_solve, stats.iter_count);
 
if ~strcmp(stats.return_status, 'Solve_Succeeded') && ...
   ~strcmp(stats.return_status, 'Solved_To_Acceptable_Level')
    warning('IPOPT не сошёлся: %s. Возвращаю осевую линию.', stats.return_status);
    traj = fallback_traj(track);
    return;
end
 
%% ── Извлечение решения ───────────────────────────────────────────────────────
w_opt  = full(sol.x);
n_opt  = w_opt(idx_n);
xi_opt = w_opt(idx_xi);
v_opt  = w_opt(idx_v);
ax_opt = w_opt(idx_ax);
ay_opt = w_opt(idx_ay);
 
% Кривизна оптимальной траектории: kap_traj = kap_ref + dxi/ds
kap_traj        = kap + diff(xi_opt) ./ (ds + 1e-9);
kap_traj(end+1) = kap_traj(end);   % дублируем → N+1
 
%% ── Выходная структура (совместима с simulator.m) ────────────────────────────
traj.s              = track.s;
traj.curvature      = kap_traj;
traj.lateral_offset = n_opt;
traj.elevation      = track.elevation;
traj.grade          = track.grade;
traj.width          = track.width;
traj.sector         = track.sector;
traj.length         = track.length;
traj.n_corners      = track.n_corners;
traj.name           = track.name;
traj.ds             = track.ds;
traj.v_opt          = v_opt;
traj.ax_opt         = ax_opt;
traj.ay_opt         = ay_opt;
traj.xi_opt         = xi_opt;
traj.lap_time_est   = full(sol.f);
traj.solver_status  = stats.return_status;
traj.solve_time_s   = t_solve;
 
fprintf('  Оценка времени круга:      %.3f с\n', traj.lap_time_est);
fprintf('  Макс. смещение от осевой:  %.2f м (из %.2f доступных)\n', ...
    max(abs(n_opt)), mean(n_limit));
fprintf('  Использование µ (среднее): %.1f%%\n', ...
    100 * mean(sqrt((ax_opt/(mu*g)).^2 + (ay_opt/(mu*g)).^2)));
 
%% ── Визуализация ─────────────────────────────────────────────────────────────
if isfield(P.simulation, 'plot') && P.simulation.plot
    plot_racing_line(track, traj, P, mu, g);
end
 
% ═══════════════════════════ конец trajectory_optimizer ══════════════════
 
 
%% ════════════════════════════════════════════════════════════════════════════
%%  plot_racing_line — гоночная траектория поверх карты трассы
%% ════════════════════════════════════════════════════════════════════════════
function plot_racing_line(track, traj, P, mu, g)
%
% Восстановление XY из кривизны (интегрирование уравнений Френе–Серре):
%
%   θ(s) = ∫ κ(s) ds          — угол курса осевой линии
%   x(s) = ∫ cos θ(s) ds      — X-координата осевой
%   y(s) = ∫ sin θ(s) ds      — Y-координата осевой
%
% Точка на расстоянии n влево от осевой (n > 0 = влево, т.е. в сторону +θ⊥):
%   x_pt = x(s) − n · sin θ(s)
%   y_pt = y(s) + n · cos θ(s)
 
s     = track.s;
kap   = track.curvature;
w     = track.width;
n_opt = traj.lateral_offset;
v_opt = traj.v_opt;
ax_opt = traj.ax_opt;
ay_opt = traj.ay_opt;
 
%% ── Шаг 1: восстановление XY осевой линии ───────────────────────────────────
theta = cumtrapz(s, kap);          % угол курса [рад]
x_c   = cumtrapz(s, cos(theta));   % осевая X [м]
y_c   = cumtrapz(s, sin(theta));   % осевая Y [м]
 
%% ── Шаг 2: границы трассы ────────────────────────────────────────────────────
half_w  = w / 2;
sin_th  = sin(theta);
cos_th  = cos(theta);
 
x_left  = x_c - half_w .* sin_th;   % левая граница
y_left  = y_c + half_w .* cos_th;
x_right = x_c + half_w .* sin_th;   % правая граница
y_right = y_c - half_w .* cos_th;
 
%% ── Шаг 3: гоночная траектория ──────────────────────────────────────────────
x_line = x_c - n_opt .* sin_th;
y_line = y_c + n_opt .* cos_th;
 
%% ── Подготовка цветовых данных ───────────────────────────────────────────────
v_kmh = v_opt * 3.6;
v_lo  = floor(min(v_kmh) / 10) * 10;
v_hi  = ceil( max(v_kmh) / 10) * 10;
cmap  = jet(256);
 
fric_use = sqrt((ax_opt/(mu*g)).^2 + (ay_opt/(mu*g)).^2);
 
%% ── Фигура ───────────────────────────────────────────────────────────────────
figure('Name', sprintf('Racing Line — %s', track.name), ...
       'NumberTitle', 'off', 'Color', 'w', ...
       'Position', [80, 60, 1280, 720]);
 
%% ════════════════════════════════════════════
%%  ЛЕВАЯ ПАНЕЛЬ: карта трассы (большая)
%% ════════════════════════════════════════════
ax1 = axes('Position', [0.03, 0.07, 0.54, 0.88]);
hold(ax1, 'on');
 
% Заливка полотна трассы
fill(ax1, [x_left; flipud(x_right)], [y_left; flipud(y_right)], ...
    [0.80 0.80 0.80], 'EdgeColor', 'none', 'FaceAlpha', 1.0);
 
% Границы
plot(ax1, x_left,  y_left,  'k-', 'LineWidth', 1.4);
plot(ax1, x_right, y_right, 'k-', 'LineWidth', 1.4);
 
% Осевая пунктиром
plot(ax1, x_c, y_c, '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8);
 
% Гоночная траектория — цвет = скорость
N_pts = length(x_line) - 1;
for k = 1:N_pts
    ci  = round(1 + 255 * (v_kmh(k) - v_lo) / max(v_hi - v_lo, 1));
    ci  = max(1, min(256, ci));
    plot(ax1, x_line(k:k+1), y_line(k:k+1), '-', ...
        'Color', cmap(ci,:), 'LineWidth', 2.5);
end
 
% Маркеры поворотов
kap_abs = abs(track.curvature);
corner_mask = kap_abs > 0.015;
corner_on   = find(diff([0; corner_mask; 0]) == 1);   % начала поворотов
for k = 1:length(corner_on)
    idx = corner_on(k);
    plot(ax1, x_c(idx), y_c(idx), 'wo', ...
        'MarkerSize', 5, 'MarkerFaceColor', [0.2 0.2 0.2]);
end
 
% Линия старта/финиша (перпендикуляр к осевой в точке s=0)
plot(ax1, [x_left(1), x_right(1)], [y_left(1), y_right(1)], ...
    'g-', 'LineWidth', 2.5);
text(ax1, x_c(1)+8, y_c(1)+8, 'Старт/Финиш', ...
    'Color', 'k', 'FontSize', 8, 'FontWeight', 'bold');
 
% Цветовая шкала скорости
colormap(ax1, jet);
clim(ax1, [v_lo, v_hi]);
cb = colorbar(ax1, 'Location', 'eastoutside');
cb.Label.String   = 'Скорость [км/ч]';
cb.Label.FontSize = 10;
cb.Ticks          = v_lo : 20 : v_hi;
 
axis(ax1, 'equal', 'tight');
ax1.XAxis.Visible = 'off';
ax1.YAxis.Visible = 'off';
ax1.Color = [0.93 0.93 0.93];
title(ax1, sprintf('%s  |  Оптимальная траектория  |  T ≈ %.3f с  |  %s', ...
    track.name, traj.lap_time_est, traj.solver_status), ...
    'FontSize', 11, 'FontWeight', 'bold');
 
%% ════════════════════════════════════════════
%%  ПРАВЫЙ ВЕРХНИЙ: скоростной профиль
%% ════════════════════════════════════════════
ax2 = axes('Position', [0.62, 0.55, 0.35, 0.37]);
hold(ax2, 'on');
 
% Фоновые полосы секторов
sec_clr = {[1.0 0.93 0.93], [0.93 1.0 0.93], [0.93 0.93 1.0]};
for sec = 1:3
    idx_s = find(track.sector == sec);
    if ~isempty(idx_s)
        xl = [track.s(idx_s(1)), track.s(idx_s(end))];
        fill(ax2, [xl(1) xl(2) xl(2) xl(1)], ...
            [v_lo-5 v_lo-5 v_hi+10 v_hi+10], ...
            sec_clr{sec}, 'EdgeColor', 'none', 'FaceAlpha', 0.7);
    end
end
 
% Линия скорости раскрашена по скорости (те же цвета, что на карте)
for k = 1:N_pts
    ci = round(1 + 255 * (v_kmh(k) - v_lo) / max(v_hi - v_lo, 1));
    ci = max(1, min(256, ci));
    plot(ax2, s(k:k+1), v_kmh(k:k+1), '-', 'Color', cmap(ci,:), 'LineWidth', 2);
end
 
% Линии поворотов
for k = 1:length(corner_on)
    idx = corner_on(k);
    xline(ax2, track.s(idx), ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.6);
end
 
ylim(ax2, [v_lo-5, v_hi+10]);
xlim(ax2, [0, track.length]);
grid(ax2, 'on');
xlabel(ax2, 'Дистанция [м]', 'FontSize', 9);
ylabel(ax2, 'v [км/ч]', 'FontSize', 9);
title(ax2, 'Скоростной профиль', 'FontSize', 10, 'FontWeight', 'bold');
text(ax2, 20, v_hi+4, 'Сектор 1', 'Color', [0.7 0.3 0.3], 'FontSize', 7);
text(ax2, track.length*0.37, v_hi+4, 'Сектор 2', 'Color', [0.2 0.6 0.2], 'FontSize', 7);
text(ax2, track.length*0.72, v_hi+4, 'Сектор 3', 'Color', [0.2 0.2 0.7], 'FontSize', 7);
 
%% ════════════════════════════════════════════
%%  ПРАВЫЙ НИЖНИЙ: g–g диаграмма
%% ════════════════════════════════════════════
ax3 = axes('Position', [0.62, 0.07, 0.35, 0.37]);
hold(ax3, 'on');
 
% Точки раскрашены по скорости
scatter(ax3, ay_opt/g, ax_opt/g, 10, v_kmh, 'filled', 'MarkerFaceAlpha', 0.65);
colormap(ax3, jet);
clim(ax3, [v_lo, v_hi]);
cb3 = colorbar(ax3, 'Location', 'eastoutside');
cb3.Label.String = 'v [км/ч]';
cb3.Label.FontSize = 9;
 
% Круг трения µ (базовый)
theta_c = linspace(0, 2*pi, 360);
plot(ax3, cos(theta_c), sin(theta_c), 'r--', 'LineWidth', 1.4);
 
% Аэродинамический прижим при v = v_max_plot
rho_air = P.weather.air_density;
Cl_val  = abs(P.aero.Cl);
A_val   = P.aero.frontal_area;
v_ref   = v_hi / 3.6;
mu_aero = mu * (1 + 0.5 * rho_air * v_ref^2 * Cl_val * A_val / (m_val(P) * g));
mu_aero = min(2.5, mu_aero);
plot(ax3, mu_aero * cos(theta_c), mu_aero * sin(theta_c), 'g:', 'LineWidth', 1.2);
 
% Оси
xline(ax3, 0, 'k-', 'LineWidth', 0.4, 'Alpha', 0.3);
yline(ax3, 0, 'k-', 'LineWidth', 0.4, 'Alpha', 0.3);
 
axis(ax3, 'equal');  grid(ax3, 'on');
lim = max(1.2, mu_aero * 1.05);
xlim(ax3, [-lim, lim]);  ylim(ax3, [-lim, lim*0.7]);
xlabel(ax3, 'ay [g]', 'FontSize', 9);
ylabel(ax3, 'ax [g]', 'FontSize', 9);
title(ax3, sprintf('g–g диаграмма  (µ_avg = %.2f)', mean(fric_use)), ...
    'FontSize', 10, 'FontWeight', 'bold');
legend(ax3, 'Точки круга', sprintf('µ=%.2f (без аэро)', mu), ...
    sprintf('µ_{eff}=%.2f @ %.0f км/ч', mu_aero, v_hi), ...
    'Location', 'southwest', 'FontSize', 7);
 
end  % plot_racing_line
 
 
%% ── Вспомогательная: масса из P ─────────────────────────────────────────────
function m = m_val(P)
m = P.vehicle.mass;
end
 
 
%% ── Fallback при отказе решателя ─────────────────────────────────────────────
function traj = fallback_traj(track)
traj                = track;
N                   = length(track.s);
traj.lateral_offset = zeros(N, 1);
traj.v_opt          = [];
traj.ax_opt         = [];
traj.ay_opt         = [];
traj.xi_opt         = zeros(N, 1);
traj.lap_time_est   = NaN;
traj.solver_status  = 'fallback';
traj.solve_time_s   = 0;
fprintf('  [fallback] Используется осевая линия трассы.\n');
end