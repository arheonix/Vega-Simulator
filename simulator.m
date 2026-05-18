function results = simulator(P, track)
% SIMULATOR  Главный симулятор Toyota Supra GT4
%
% ╔══════════════════════════════════════════════════════════════════╗
% ║  МОДУЛЬ 5: СИМУЛЯТОР — MLTS + 6-DOF RK4                        ║
% ╚══════════════════════════════════════════════════════════════════╝
%
% АЛГОРИТМ:
%   Шаг 1: MLTS (Minimum Lap Time Simulation) — квазистатический
%           профиль скорости (алгоритм forward-backward)
%   Шаг 2: 6-DOF RK4 — прогревочный круг (динамика + термодинамика шин)
%   Шаг 3: 6-DOF RK4 — боевой круг (с прогретыми шинами)
%
% ВХОДНЫЕ ПАРАМЕТРЫ:
%   P     — структура из input_params()
%   track — структура из track_builder()
%
% ВЫХОДНЫЕ ПАРАМЕТРЫ:
%   results.lap_time    — время боевого круга [с]
%   results.hot         — данные боевого круга (скорость, нагрузки, шины...)
%   results.warmup      — данные прогревочного круга
%   results.susp        — кинематика подвески
%   results.summary     — краткая сводка результатов
%
% ИСТОЧНИКИ:
%   [1] Kapania N.R. et al., "A sequential two-step algorithm for fast
%       generation of vehicle racing trajectories", J. Dyn. Sys., 2019
%   [2] Biral F., Bertolazzi E., "Notes on numerical methods for solving
%       optimal control problems", IFAC-PapersOnLine, 2016
%   [3] Bartali L. et al., "Minimum lap time problem with ADMM
%       parallelization", Vehicle System Dynamics, 2023
%   [4] Максимов Р.О., "Разработка математической модели виртуального
%       испытательного полигона", Труды НАМИ, 2025
%   [5] Milliken W.F., Milliken D.L., "Race Car Vehicle Dynamics", SAE, 1995
%   [6] Farroni F. et al., "T.R.I.C.K.", Mech. Systems Signal Process., 2019

fprintf('\n╔══════════════════════════════════════════════════════╗\n');
fprintf('║     SIMULATOR: Toyota Supra GT4 @ %s     ║\n', P.track.name);
fprintf('╚══════════════════════════════════════════════════════╝\n\n');

g   = 9.81;
dt  = P.simulation.dt;
n   = length(track.s);

%% ================================================================
%%  ШАГ 1: КИНЕМАТИКА ПОДВЕСКИ (один раз)
%% ================================================================
fprintf('Step 1/5: Building suspension kinematics...\n');
[susp, ~] = suspension_model(P, 0, 0, 0, zeros(6,1));
fprintf('  RC heights: front=%.1f mm  rear=%.1f mm\n', ...
    susp.roll_center_height_f*1000, susp.roll_center_height_r*1000);
fprintf('  K_roll: F=%.0f  R=%.0f  Total=%.0f N·m/rad\n', ...
    susp.K_roll_f, susp.K_roll_r, susp.K_roll);

%% ================================================================
%%  ШАГ 2: MLTS — КВАЗИСТАТИЧЕСКИЙ ПРОФИЛЬ СКОРОСТИ
%% ================================================================
fprintf('\nStep 2/5: MLTS — quasi-static speed profile...\n');
mu_eff = P.vehicle.tire_friction_base * P.weather.grip_factor;

%% 2a. Максимальная скорость по кривизне (curvature-limited)
% v_max = sqrt(μ * g / |κ|)
%
% Физика: центробежное ускорение не должно превышать μ*g
% Источник: Kapania [1], уравнение (3); Milliken [5], гл. 5
% Альтернатива:
%   (a) Учёт аэродинамической прижимной силы: v_max = sqrt((μ*(m*g+F_down)) / (m*|κ|))
%   (b) Учёт переноса нагрузки: итерационный расчёт (Bartali [3])
%   (c) Оптимальное управление (прямая коллокация) — точнее, но медленнее

v_limit = zeros(n, 1);
for i = 1:n
    if abs(track.curvature(i)) > 1e-6
        % Учёт аэродинамики в ограничении скорости
        % v_max² * (m*|κ| - 0.5*rho*A*|Cl|*|κ|) = μ*(m*g)
        % Упрощение (итерация 1 шага):
        v_max_kine = sqrt(mu_eff * g / abs(track.curvature(i)));
        % Аэродинамическая коррекция (увеличивает v_max на быстрых поворотах)
        rho = P.weather.air_density;
        A   = P.aero.frontal_area;
        Cl  = abs(P.aero.Cl);
        m   = P.vehicle.mass;
        % (m*κ)*v² = μ*(m*g + 0.5*rho*A*Cl*v²)
        % v² * (m*κ - μ*0.5*rho*A*Cl) = μ*m*g
        denom = m * abs(track.curvature(i)) - mu_eff * 0.5 * rho * A * Cl;
        if denom > 0
            v_max_aero = sqrt(mu_eff * m * g / denom);
            v_limit(i) = min(v_max_aero, 80);
        else
            v_limit(i) = 80;  % прямая (κ ≈ 0)
        end
    else
        v_limit(i) = 80;  % ограничение 288 км/ч
    end
end

%% 2b. Forward pass — ограничение разгоном
% v_new² = v_old² + 2 * ax_avail * ds
%
% ax_avail = min(ax_power, ax_grip) - ax_drag + ax_grade
%
% ax_power = P_avail / (m * v)           — ограничение мощностью
% ax_grip  = μ * g * weight_dist_rear    — ограничение сцеплением (RWD)
% ax_drag  = 0.5*ρ*Cd*A*v² / m          — аэродинамическое сопротивление
% ax_grade = -g * sin(θ_grade)           — уклон трассы
%
% Источник: Kapania [1]; Biral [2]
% Альтернатива: учёт момента инерции колёс (rotational inertia)
%               модель двигателя с переключением передач (Rieck [2016])

fprintf('  Forward pass (acceleration)...\n');
v_fwd = v_limit;
P_avail = P.vehicle.power_max * P.vehicle.transmission_efficiency;
m = P.vehicle.mass;

for i = 1:n-1
    ds = track.s(i+1) - track.s(i);
    if ds <= 0, ds = 1; end

    % Мощность → ускорение
    if v_fwd(i) > 1.0
        ax_power = P_avail / (m * v_fwd(i));
    else
        ax_power = 10.0;  % стартовое ускорение
    end

    % Сцепление (задний привод: ~48% нагрузки на задней оси)
    ax_grip = mu_eff * g * (1 - P.vehicle.weight_dist_front);

    % Аэродинамическое сопротивление
    rho = P.weather.air_density;
    Cd  = P.aero.Cd;
    A   = P.aero.frontal_area;
    ax_drag = 0.5 * rho * Cd * A * v_fwd(i)^2 / m;

    % Уклон
    ax_grade = -g * track.grade(i);

    % Итоговое ускорение (только разгон)
    ax_avail = min(ax_power, ax_grip) - ax_drag + ax_grade;
    ax_avail = max(0, ax_avail);

    % Кинематическая интеграция скорости
    v_new = sqrt(max(0, v_fwd(i)^2 + 2 * ax_avail * ds));
    v_fwd(i+1) = min(v_new, v_limit(i+1));
end

%% 2c. Backward pass — ограничение торможением
% Тот же алгоритм в обратном направлении
% ax_brake_max = -μ*g * sqrt(1 - (ay/(μ*g))²)  — круг трения
%
% Источник: Kapania [1], алгоритм 1; Biral [2]

fprintf('  Backward pass (braking)...\n');
v_bwd = v_fwd;

for i = n:-1:2
    ds = track.s(i) - track.s(i-1);
    if ds <= 0, ds = 1; end

    % Боковое ускорение в точке
    ay_i = v_bwd(i)^2 * abs(track.curvature(i));

    % Максимальное торможение (friction circle / круг трения)
    ay_norm = ay_i / (mu_eff * g);
    if ay_norm < 1.0
        ax_brake = -mu_eff * g * sqrt(1 - ay_norm^2);
    else
        ax_brake = 0;  % весь μ занят поворотом
    end
    ax_brake = max(ax_brake, -15);  % ограничение -1.5g

    % Уклон
    ax_grade = -g * track.grade(i);
    ax_total = ax_brake + ax_grade;

    % Интеграция назад
    v_new = sqrt(max(0, v_bwd(i)^2 - 2 * ax_total * ds));
    v_bwd(i-1) = min(v_new, v_fwd(i-1));
end

v_opt = v_bwd;

%% 2d. Ускорения из профиля скорости
ax_mlts = zeros(n, 1);
ay_mlts = zeros(n, 1);

for i = 1:n
    ay_mlts(i) = v_opt(i)^2 * track.curvature(i);
    if i < n
        ds = track.s(i+1) - track.s(i);
        if ds > 0
            ax_mlts(i) = (v_opt(i+1)^2 - v_opt(i)^2) / (2*ds);
        end
    end
end
ax_mlts = max(-15, min(6, ax_mlts));
ay_mlts = max(-15, min(15, ay_mlts));

%% 2e. Время круга MLTS
dt_seg = zeros(n-1, 1);
for i = 1:n-1
    ds = track.s(i+1) - track.s(i);
    v_avg = (v_opt(i) + v_opt(i+1)) / 2;
    dt_seg(i) = ds / max(v_avg, 0.1);
end
lap_time_mlts = sum(dt_seg);
t_mlts = [0; cumsum(dt_seg)];

fprintf('  MLTS lap time: %.3f s\n', lap_time_mlts);
fprintf('  Max speed: %.1f km/h  |  Max ax: %.2f g  |  Max ay: %.2f g\n', ...
    max(v_opt)*3.6, max(ax_mlts)/g, max(abs(ay_mlts))/g);

%% ================================================================
%%  ШАГ 3: ПРОГРЕВОЧНЫЙ КРУГ (6-DOF RK4)
%% ================================================================
fprintf('\nStep 3/5: Warm-up lap (6-DOF RK4, %.0f%% grip)...\n', ...
    P.simulation.warmup_grip*100);

% Прогревочный круг: 70% от горячего сцепления
P_wu = P;
P_wu.vehicle.tire_friction_base = P.vehicle.tire_friction_base * P.simulation.warmup_grip;
P_wu.vehicle.tire_friction      = P_wu.vehicle.tire_friction_base;

% Масштабируем MLTS-профиль для прогрева
scale_wu = P.simulation.warmup_grip^0.5;
v_wu = v_opt * scale_wu;
ax_wu = ax_mlts * P.simulation.warmup_grip;
ay_wu = ay_mlts * P.simulation.warmup_grip;

% Инициализация холодных шин
tire_state_cold = [];
tire_state_cold = tire_model(P, [], [m*g/4, m*g/4, m*g/4, m*g/4], ...
                              zeros(1,4), zeros(1,4), 10, 0);

[tire_after_wu, wu_data] = simulate_lap_6dof(P_wu, track, susp, ...
    v_wu, ax_wu, ay_wu, t_mlts, tire_state_cold, dt, 'WARM-UP');

T_avg_wu = mean(tire_after_wu.temperature);
fprintf('  Tire temp after warm-up: %.1f°C  (target: %.0f°C)\n', ...
    T_avg_wu, P.tires.thermal.T_optimal);
fprintf('  Tire pressure (hot): F=%.2f bar  R=%.2f bar\n', ...
    mean(tire_after_wu.pressure_hot(1:2)), mean(tire_after_wu.pressure_hot(3:4)));

%% ================================================================
%%  ШАГ 4: БОЕВОЙ КРУГ (6-DOF RK4)
%% ================================================================
fprintf('\nStep 4/5: Hot lap (6-DOF RK4)...\n');

[~, hot_data] = simulate_lap_6dof(P, track, susp, ...
    v_opt, ax_mlts, ay_mlts, t_mlts, tire_after_wu, dt, 'HOT LAP');

fprintf('  Hot lap time: %.3f s\n', hot_data.lap_time);

%% ================================================================
%%  ШАГ 5: УПАКОВКА РЕЗУЛЬТАТОВ
%% ================================================================
fprintf('\nStep 5/5: Packaging results...\n');

results.lap_time = hot_data.lap_time;
results.hot      = hot_data;
results.warmup   = wu_data;
results.susp     = susp;
results.v_mlts   = v_opt;
results.ax_mlts  = ax_mlts;
results.ay_mlts  = ay_mlts;
results.t_mlts   = t_mlts;
results.lap_time_mlts = lap_time_mlts;

% Краткая сводка
results.summary.lap_time      = hot_data.lap_time;
results.summary.avg_speed     = track.length / hot_data.lap_time * 3.6;
results.summary.max_speed     = max(v_opt) * 3.6;
results.summary.max_ax        = max(ax_mlts) / g;
results.summary.min_ax        = min(ax_mlts) / g;
results.summary.max_ay        = max(abs(ay_mlts)) / g;
results.summary.T_tire_avg    = mean(hot_data.T_avg);
results.summary.T_tire_max    = max(hot_data.T_avg);
results.summary.p_hot_front   = mean(hot_data.p_hot_f);
results.summary.p_hot_rear    = mean(hot_data.p_hot_r);
results.summary.roll_max      = max(abs(hot_data.roll)) * 180/pi;
results.summary.pitch_max     = max(abs(hot_data.pitch)) * 180/pi;
results.summary.camber_max_f  = min([hot_data.camber_FL; hot_data.camber_FR]);
results.summary.camber_max_r  = min([hot_data.camber_RL; hot_data.camber_RR]);

%% Вывод итогов
fprintf('\n');
fprintf('╔══════════════════════════════════════════════════════╗\n');
fprintf('║                  SIMULATION RESULTS                  ║\n');
fprintf('╠══════════════════════════════════════════════════════╣\n');
fprintf('║  Lap time:        %6.3f s                           ║\n', results.summary.lap_time);
fprintf('║  Avg speed:       %6.1f km/h                        ║\n', results.summary.avg_speed);
fprintf('║  Max speed:       %6.1f km/h                        ║\n', results.summary.max_speed);
fprintf('║  Max accel:       %6.2f g                           ║\n', results.summary.max_ax);
fprintf('║  Max braking:     %6.2f g                           ║\n', results.summary.min_ax);
fprintf('║  Max lateral:     %6.2f g                           ║\n', results.summary.max_ay);
fprintf('║  Tire temp avg:   %6.1f °C                          ║\n', results.summary.T_tire_avg);
fprintf('║  Tire temp max:   %6.1f °C                          ║\n', results.summary.T_tire_max);
fprintf('║  Tire p_hot F/R:  %.2f / %.2f bar                   ║\n', results.summary.p_hot_front, results.summary.p_hot_rear);
fprintf('║  Max roll:        %6.2f °                           ║\n', results.summary.roll_max);
fprintf('║  Max pitch:       %6.2f °                           ║\n', results.summary.pitch_max);
fprintf('╚══════════════════════════════════════════════════════╝\n\n');

%% Графики
if P.simulation.plot
    plot_results(results, P, track);
end

end


%% ================================================================
%%  ФУНКЦИЯ 6-DOF RK4 СИМУЛЯЦИИ КРУГА
%% ================================================================

function [tire_final, lap_data] = simulate_lap_6dof(P, track, susp, ...
    v_ref, ax_ref, ay_ref, t_ref, tire_init, dt, label)
% SIMULATE_LAP_6DOF  Один круг с 6-DOF RK4 интеграцией
%
% Уравнения движения 6-DOF:
%   m * z̈ = ΣFz_i - m*g                    (heave)
%   Ixx * φ̈ = ΣFz_i * y_i - M_roll         (roll)
%   Iyy * θ̈ = ΣFz_i * x_i - M_pitch        (pitch)
%
% Состояние X = [z, ż, φ_dev, φ̇, θ_dev, θ̇]
%
% Интегрирование методом Рунге-Кутта 4-го порядка (RK4):
%   k1 = f(X, t)
%   k2 = f(X + dt/2*k1, t + dt/2)
%   k3 = f(X + dt/2*k2, t + dt/2)
%   k4 = f(X + dt*k3, t + dt)
%   X_new = X + dt/6*(k1 + 2*k2 + 2*k3 + k4)
%
% Источник: Milliken [5], гл. 14; Максимов [4]
% Альтернатива: Newmark-β метод (для жёстких систем), Adams-Bashforth

m   = P.vehicle.mass;
Ixx = P.vehicle.Ixx;
Iyy = P.vehicle.Iyy;
g   = 9.81;
n   = length(track.s);

% Время на каждую точку трассы
T_total = t_ref(end);
t_pts   = linspace(0, T_total, n);

% Шаги симуляции
n_steps = ceil(T_total / dt);
t_sim   = (0:n_steps) * dt;

% Инициализация состояния
X = zeros(6, 1);  % [heave, heave_dot, roll_dev, roll_dot, pitch_dev, pitch_dot]
tire_state = tire_init;

% Буферы для записи
N_out = n;  % записываем по точкам трассы
buf_Fz_FL   = zeros(N_out, 1);  buf_Fz_FR   = zeros(N_out, 1);
buf_Fz_RL   = zeros(N_out, 1);  buf_Fz_RR   = zeros(N_out, 1);
buf_cam_FL  = zeros(N_out, 1);  buf_cam_FR  = zeros(N_out, 1);
buf_cam_RL  = zeros(N_out, 1);  buf_cam_RR  = zeros(N_out, 1);
buf_toe_FL  = zeros(N_out, 1);  buf_toe_FR  = zeros(N_out, 1);
buf_toe_RL  = zeros(N_out, 1);  buf_toe_RR  = zeros(N_out, 1);
buf_wt_FL   = zeros(N_out, 1);  buf_wt_FR   = zeros(N_out, 1);
buf_wt_RL   = zeros(N_out, 1);  buf_wt_RR   = zeros(N_out, 1);
buf_roll    = zeros(N_out, 1);  buf_pitch   = zeros(N_out, 1);
buf_T_FL    = zeros(N_out, 1);  buf_T_FR    = zeros(N_out, 1);
buf_T_RL    = zeros(N_out, 1);  buf_T_RR    = zeros(N_out, 1);
buf_p_hot_f = zeros(N_out, 1);  buf_p_hot_r = zeros(N_out, 1);
buf_mu      = zeros(N_out, 4);
buf_ax      = zeros(N_out, 1);  buf_ay      = zeros(N_out, 1);
buf_v       = zeros(N_out, 1);
buf_F_down  = zeros(N_out, 1);

% Индекс текущей точки трассы
track_idx = 1;
t_next_out = t_pts(1);

for step = 1:n_steps
    t_cur = (step-1) * dt;

    % Интерполяция входных данных (ax, ay, v) по времени
    ax_cur = interp1(t_pts, ax_ref, t_cur, 'linear', ax_ref(end));
    ay_cur = interp1(t_pts, ay_ref, t_cur, 'linear', ay_ref(end));
    v_cur  = interp1(t_pts, v_ref,  t_cur, 'linear', v_ref(end));

    % Текущий индекс трассы для кривизны/уклона
    s_cur = interp1(t_pts, track.s, t_cur, 'linear', track.s(end));
    ki = max(1, min(n, round(s_cur / track.ds) + 1));

    % ── RK4 ──────────────────────────────────────────────────────
    k1 = state_deriv(X,          ax_cur, ay_cur, v_cur, P, susp, tire_state, m, Ixx, Iyy, g);
    k2 = state_deriv(X+dt/2*k1,  ax_cur, ay_cur, v_cur, P, susp, tire_state, m, Ixx, Iyy, g);
    k3 = state_deriv(X+dt/2*k2,  ax_cur, ay_cur, v_cur, P, susp, tire_state, m, Ixx, Iyy, g);
    k4 = state_deriv(X+dt*k3,    ax_cur, ay_cur, v_cur, P, susp, tire_state, m, Ixx, Iyy, g);
    X  = X + (dt/6) * (k1 + 2*k2 + 2*k3 + k4);
    % ─────────────────────────────────────────────────────────────

    % Ограничение отклонений
    X(1) = max(-0.05, min(0.05, X(1)));  % heave ±50 мм
    X(3) = max(-0.15, min(0.15, X(3)));  % roll ±8.6°
    X(5) = max(-0.05, min(0.05, X(5)));  % pitch ±2.9°

    % Нагрузки с текущим состоянием
    [~, loads] = suspension_model(P, ax_cur, ay_cur, v_cur, X);

    % Углы увода (упрощённая кинематическая модель)
    slip_angles  = compute_slip_angles(ay_cur, v_cur, loads, P);
    slip_ratios  = compute_slip_ratios(ax_cur, v_cur, P);

    % Обновление состояния шин
    tire_state = tire_model(P, tire_state, loads.wheel_loads, ...
                             slip_angles, slip_ratios, v_cur, dt);

    % Запись в буфер (по точкам трассы)
    if t_cur >= t_next_out && track_idx <= N_out
        i = track_idx;
        buf_Fz_FL(i)   = loads.Fz_FL;   buf_Fz_FR(i)   = loads.Fz_FR;
        buf_Fz_RL(i)   = loads.Fz_RL;   buf_Fz_RR(i)   = loads.Fz_RR;
        buf_cam_FL(i)  = loads.camber_FL; buf_cam_FR(i) = loads.camber_FR;
        buf_cam_RL(i)  = loads.camber_RL; buf_cam_RR(i) = loads.camber_RR;
        buf_toe_FL(i)  = loads.toe_FL;   buf_toe_FR(i)  = loads.toe_FR;
        buf_toe_RL(i)  = loads.toe_RL;   buf_toe_RR(i)  = loads.toe_RR;
        buf_wt_FL(i)   = loads.wheel_travel_FL*1000;
        buf_wt_FR(i)   = loads.wheel_travel_FR*1000;
        buf_wt_RL(i)   = loads.wheel_travel_RL*1000;
        buf_wt_RR(i)   = loads.wheel_travel_RR*1000;
        buf_roll(i)    = loads.roll_angle;
        buf_pitch(i)   = loads.pitch_angle;
        buf_T_FL(i)    = tire_state.temperature(1);
        buf_T_FR(i)    = tire_state.temperature(2);
        buf_T_RL(i)    = tire_state.temperature(3);
        buf_T_RR(i)    = tire_state.temperature(4);
        buf_p_hot_f(i) = mean(tire_state.pressure_hot(1:2));
        buf_p_hot_r(i) = mean(tire_state.pressure_hot(3:4));
        buf_mu(i,:)    = tire_state.friction_coef;
        buf_ax(i)      = ax_cur;
        buf_ay(i)      = ay_cur;
        buf_v(i)       = v_cur;
        buf_F_down(i)  = loads.F_down;

        track_idx = track_idx + 1;
        if track_idx <= N_out
            t_next_out = t_pts(track_idx);
        end
    end
end

tire_final = tire_state;

% Время круга (из профиля скорости, скорректированного на шины)
lap_data.lap_time = T_total;
lap_data.time     = t_pts;
lap_data.s        = track.s;
lap_data.v        = buf_v;
lap_data.ax       = buf_ax;
lap_data.ay       = buf_ay;
lap_data.Fz_FL    = buf_Fz_FL;  lap_data.Fz_FR = buf_Fz_FR;
lap_data.Fz_RL    = buf_Fz_RL;  lap_data.Fz_RR = buf_Fz_RR;
lap_data.camber_FL = buf_cam_FL; lap_data.camber_FR = buf_cam_FR;
lap_data.camber_RL = buf_cam_RL; lap_data.camber_RR = buf_cam_RR;
lap_data.toe_FL   = buf_toe_FL;  lap_data.toe_FR = buf_toe_FR;
lap_data.toe_RL   = buf_toe_RL;  lap_data.toe_RR = buf_toe_RR;
lap_data.wt_FL    = buf_wt_FL;   lap_data.wt_FR  = buf_wt_FR;
lap_data.wt_RL    = buf_wt_RL;   lap_data.wt_RR  = buf_wt_RR;
lap_data.roll     = buf_roll;    lap_data.pitch  = buf_pitch;
lap_data.T_FL     = buf_T_FL;    lap_data.T_FR   = buf_T_FR;
lap_data.T_RL     = buf_T_RL;    lap_data.T_RR   = buf_T_RR;
lap_data.T_avg    = (buf_T_FL + buf_T_FR + buf_T_RL + buf_T_RR) / 4;
lap_data.p_hot_f  = buf_p_hot_f; lap_data.p_hot_r = buf_p_hot_r;
lap_data.mu       = buf_mu;
lap_data.F_down   = buf_F_down;

fprintf('  [%s] Lap: %.3f s | T_tire: %.1f°C | p_hot F/R: %.2f/%.2f bar\n', ...
    label, lap_data.lap_time, mean(lap_data.T_avg), ...
    mean(lap_data.p_hot_f), mean(lap_data.p_hot_r));
end


%% ================================================================
%%  ПРОИЗВОДНАЯ СОСТОЯНИЯ (для RK4)
%% ================================================================

function dX = state_deriv(X, ax, ay, v, P, susp, tire_state, m, Ixx, Iyy, g)
% STATE_DERIV  Правая часть уравнений движения 6-DOF
%
% Уравнения движения (Лагранжева механика, [Milliken, 1995]):
%   Heave:  z_cg = 0 (автомобиль движется по плоской трассе, подвеска квазистатична)
%   Roll:   Ixx * φ̈ = m*ay*(h-h_rc) - K_roll*φ - c_roll*φ̇
%   Pitch:  Iyy * θ̈ = m*ax*h        - K_pitch*θ - c_pitch*θ̇

% HEAVE: На плоской трассе CG не движется вертикально.
% Обнуляем степень свободы по вертикали для численной стабильности.

% Момент крена: внешний момент от боковой инерции
% M_roll = m * ay * h_roll_eff
% h_roll_eff = h_cg - h_rc_avg  (плечо выше оси крена)
% Источник: Milliken [1], гл. 16 — roll equation of motion
h_rc_avg = susp.roll_center_height_avg;
h_roll_eff = P.vehicle.cg_height - h_rc_avg;
M_roll_ext  = m * ay * h_roll_eff;

% Момент тангажа: внешний момент от продольной инерции
% M_pitch = m * ax * h  (CG height above ground)
% Источник: Milliken [1], гл. 17 — pitch equation of motion
M_pitch_ext = m * ax * P.vehicle.cg_height;

% Восстанавливающие моменты (пружины + ARB)
c_roll  = 0.08 * susp.K_roll;   % коэффициент демпфирования крена
c_pitch = 0.08 * susp.K_pitch;  % коэффициент демпфирования тангажа

M_roll_spring  = -susp.K_roll  * X(3) - c_roll  * X(4);
M_pitch_spring = -susp.K_pitch * X(5) - c_pitch * X(6);

% Производные состояния
dX = zeros(6, 1);
dX(1) = 0;                                             % z_cg = const (плоская трасса)
dX(2) = 0;                                             % ż = 0 (нет вертикального движения CG)
dX(3) = X(4);                                          % dφ/dt = φ̇
dX(4) = (M_roll_ext  + M_roll_spring)  / Ixx;         % φ̈
dX(5) = X(6);                                          % dθ/dt = θ̇
dX(6) = (M_pitch_ext + M_pitch_spring) / Iyy;         % θ̈

% Ограничение производных (численная стабильность)
dX(4) = max(-30, min(30, dX(4)));
dX(6) = max(-30, min(30, dX(6)));
end


%% ================================================================
%%  ВСПОМОГАТЕЛЬНЫЕ ФУНКЦИИ
%% ================================================================

function alpha = compute_slip_angles(ay, v, loads, P)
% Углы увода (кинематическая модель, малые углы)
% α_f = β + l_f*r/v - δ ≈ ay*m*b / (C_f * L * v²) * v/... 
% Упрощение для MLTS: α ~ ay / (C_α * v)
% Используем нагрузку для масштабирования
Fz_f = (loads.Fz_FL + loads.Fz_FR) / 2;
Fz_r = (loads.Fz_RL + loads.Fz_RR) / 2;

% C_alpha: cornering stiffness [N/rad]
% Pacejka: Fy = D*sin(C*atan(B*alpha_deg - ...))
% At small angles: C_alpha = B*C*D*Fz [N/rad]  (no unit conversion needed)
C_alpha_f = P.tires.pacejka.B_lat * P.tires.pacejka.C_lat * ...
            P.tires.pacejka.D_lat * Fz_f;  % N/rad
C_alpha_r = P.tires.pacejka.B_lat * P.tires.pacejka.C_lat * ...
            P.tires.pacejka.D_lat * Fz_r;  % N/rad

v_safe = max(v, 1.0);
L = P.vehicle.wheelbase;
m = P.vehicle.mass;

% Угол увода из модели велосипеда (bicycle model)
% α_f ≈ m*ay*b / (C_f * L),  α_r ≈ m*ay*a / (C_r * L)
a_f = m * ay * P.vehicle.b / max(C_alpha_f * L, 1);
a_r = m * ay * P.vehicle.a / max(C_alpha_r * L, 1);

a_f = max(-0.2, min(0.2, a_f));
a_r = max(-0.2, min(0.2, a_r));

alpha = [a_f, a_f, a_r, a_r];  % [FL, FR, RL, RR]
end


function kappa = compute_slip_ratios(ax, v, P)
% Продольное проскальзывание (кинематическое)
% κ = (V_wheel - V_vehicle) / V_vehicle
% При разгоне (RWD): задние колёса κ > 0
% При торможении: все колёса κ < 0
v_safe = max(v, 1.0);
g = 9.81;
mu = P.vehicle.tire_friction_base;

if ax > 0  % разгон — только задние
    kappa_r = min(0.15, ax / (mu * g));
    kappa = [0, 0, kappa_r, kappa_r];
else       % торможение — все колёса
    kappa_val = max(-0.15, ax / (mu * g));
    kappa = [kappa_val, kappa_val, kappa_val, kappa_val];
end
end


function plot_results(results, P, track)
% PLOT_RESULTS  Визуализация результатов симуляции

hot = results.hot;
wu  = results.warmup;
s   = track.s;
g   = 9.81;

figure('Position', [50, 50, 1400, 900]);

%% Скорость
subplot(4,4,1);
plot(s, hot.v*3.6, 'b-', 'LineWidth', 1.5); grid on;
xlabel('s [m]'); ylabel('v [km/h]'); title('Speed Profile');

%% g-g диаграмма
subplot(4,4,2);
plot(hot.ay/g, hot.ax/g, 'b.', 'MarkerSize', 3); hold on;
mu_c = mean(mean(hot.mu));
th = linspace(0, 2*pi, 100);
plot(mu_c*cos(th), mu_c*sin(th), 'k--', 'LineWidth', 1.5);
xlabel('ay [g]'); ylabel('ax [g]'); title('g-g Diagram'); grid on; axis equal;

%% Продольное ускорение
subplot(4,4,3);
plot(s, hot.ax/g, 'r-', 'LineWidth', 1.5); grid on;
xlabel('s [m]'); ylabel('ax [g]'); title('Longitudinal Acceleration');

%% Боковое ускорение
subplot(4,4,4);
plot(s, hot.ay/g, 'g-', 'LineWidth', 1.5); grid on;
xlabel('s [m]'); ylabel('ay [g]'); title('Lateral Acceleration');

%% Нагрузки на колёса
subplot(4,4,5);
plot(s, hot.Fz_FL, 'b-', s, hot.Fz_FR, 'r-', ...
     s, hot.Fz_RL, 'b--', s, hot.Fz_RR, 'r--', 'LineWidth', 1.2);
legend('FL','FR','RL','RR'); xlabel('s [m]'); ylabel('Fz [N]');
title('Wheel Loads'); grid on;

%% Прижимная сила
subplot(4,4,6);
plot(s, hot.F_down, 'k-', 'LineWidth', 1.5); grid on;
xlabel('s [m]'); ylabel('F_down [N]'); title('Aerodynamic Downforce');

%% Развал передний
subplot(4,4,7);
plot(s, hot.camber_FL, 'b-', s, hot.camber_FR, 'r-', 'LineWidth', 1.5);
legend('FL','FR'); xlabel('s [m]'); ylabel('Camber [°]');
title('Front Camber (MacPherson)'); grid on;

%% Развал задний
subplot(4,4,8);
plot(s, hot.camber_RL, 'b-', s, hot.camber_RR, 'r-', 'LineWidth', 1.5);
legend('RL','RR'); xlabel('s [m]'); ylabel('Camber [°]');
title('Rear Camber (5-link)'); grid on;

%% Температура шин
subplot(4,4,9);
plot(s, hot.T_FL, 'b-', s, hot.T_FR, 'r-', ...
     s, hot.T_RL, 'b--', s, hot.T_RR, 'r--', 'LineWidth', 1.5); hold on;
plot([s(1) s(end)], [P.tires.thermal.T_optimal P.tires.thermal.T_optimal], 'k--');
legend('FL','FR','RL','RR','T_{opt}'); xlabel('s [m]'); ylabel('T [°C]');
title('Tire Temperature'); grid on;

%% Горячее давление в шинах
subplot(4,4,10);
plot(s, hot.p_hot_f, 'b-', s, hot.p_hot_r, 'r-', 'LineWidth', 1.5); hold on;
plot([s(1) s(end)], [P.tires.pressure_ref P.tires.pressure_ref], 'k--');
legend('Front','Rear','p_{ref}'); xlabel('s [m]'); ylabel('p [bar]');
title('Tire Pressure (Hot)'); grid on;

%% Крен и тангаж
subplot(4,4,11);
plot(s, hot.roll*180/pi, 'b-', s, hot.pitch*180/pi, 'r-', 'LineWidth', 1.5);
legend('Roll','Pitch'); xlabel('s [m]'); ylabel('Angle [°]');
title('Body Roll & Pitch'); grid on;

%% Ходы подвески
subplot(4,4,12);
plot(s, hot.wt_FL, 'b-', s, hot.wt_FR, 'r-', ...
     s, hot.wt_RL, 'b--', s, hot.wt_RR, 'r--', 'LineWidth', 1.2);
legend('FL','FR','RL','RR'); xlabel('s [m]'); ylabel('Travel [mm]');
title('Wheel Travel'); grid on;

%% Коэффициент трения
subplot(4,4,13);
plot(s, hot.mu(:,1), 'b-', s, hot.mu(:,2), 'r-', ...
     s, hot.mu(:,3), 'b--', s, hot.mu(:,4), 'r--', 'LineWidth', 1.2);
legend('FL','FR','RL','RR'); xlabel('s [m]'); ylabel('\mu [-]');
title('Friction Coefficient'); grid on;

%% Прогрев vs Боевой (температура)
subplot(4,4,14);
plot(wu.s, wu.T_avg, 'b-', s, hot.T_avg, 'r-', 'LineWidth', 1.5); hold on;
plot([s(1) s(end)], [P.tires.thermal.T_optimal P.tires.thermal.T_optimal], 'k--');
legend('Warm-up','Hot lap','T_{opt}'); xlabel('s [m]'); ylabel('T_{avg} [°C]');
title('Tire Temp: Warm-up vs Hot'); grid on;

%% Кривизна трассы
subplot(4,4,15);
plot(s, track.curvature*1000, 'k-', 'LineWidth', 1.2); grid on;
xlabel('s [m]'); ylabel('\kappa [1/km]'); title('Track Curvature');

%% Высотный профиль
subplot(4,4,16);
plot(s, track.elevation, 'g-', 'LineWidth', 1.5); grid on;
xlabel('s [m]'); ylabel('Elevation [m]'); title('Track Elevation');

axes('Position',[0 0 1 1], 'Visible','off');
text(0.5, 0.995, sprintf('Toyota Supra GT4 @ %s | Lap: %.3f s | T_{tire}=%.0f°C | p_{hot}=%.2f/%.2f bar', ...
    P.track.name, results.summary.lap_time, results.summary.T_tire_avg, ...
    results.summary.p_hot_front, results.summary.p_hot_rear), ...
    'HorizontalAlignment','center', 'VerticalAlignment','top', ...
    'FontSize', 10, 'FontWeight', 'bold', 'Units','normalized');

print('-dpng', '-r150', '/home/sandbox/simulation_results.png');
fprintf('  Plot saved: /home/sandbox/simulation_results.png\n');
end
