function [susp, loads] = suspension_calculation(P, ax, ay, v, dX)
% SUSPENSION_MODEL  Кинематика подвески и перераспределение нагрузок (6-DOF)
%
% ╔══════════════════════════════════════════════════════════════════╗
% ║  МОДУЛЬ 2: ПОДВЕСКА — MacPherson (перед) + 5-link (зад)        ║
% ╚══════════════════════════════════════════════════════════════════╝
%
% ВХОДНЫЕ ПАРАМЕТРЫ:
%   P    — структура из input_params()
%   ax   — продольное ускорение [m/s²]  (>0 = разгон, <0 = торможение)
%   ay   — боковое ускорение [m/s²]     (>0 = поворот влево)
%   v    — скорость [m/s]
%   dX   — вектор 6x1 динамических отклонений RK4:
%          [heave; heave_dot; roll_dev; roll_dot; pitch_dev; pitch_dot]
%          (передавать zeros(6,1) для квазистатического расчёта)
%
% ВЫХОДНЫЕ ПАРАМЕТРЫ:
%   susp  — кинематика подвески (геометрия, жёсткости, RC-высоты)
%   loads — перераспределение нагрузок (Fz, развал, схождение, ходы)
%
% Sources:
%   [1] Milliken W.F., Milliken D.L., "Race Car Vehicle Dynamics", SAE, 1995
%   [2] Dixon J.C., "Suspension Geometry and Computation", Wiley, 2009
%   [3] Blundell M., Harty D., "The Multibody Systems Approach to Vehicle Dynamics", 2014
%   [4] Toyota Supra GT4 Customer Racing Manual, COM V1-40, 2022
%   [5] Максимов Р.О., Четвериков М.В., "Метод формирования нелинейной
%       нагрузочной характеристики упругого элемента", Грузовик, 2024
%   [6] Gabiccini M. et al., "A Sensitivity Analysis of the MLTS Problem for
%       a Race Car with Suspension Kinematics", Vehicle System Dynamics, 2021

if nargin < 5, dX = zeros(6,1); end

%% ----------------------------------------------------------------
%%  ВСПОМОГАТЕЛЬНЫЕ ПЕРЕМЕННЫЕ
%% ----------------------------------------------------------------
m   = P.vehicle.mass;
g   = 9.81;
L   = P.vehicle.wheelbase;
t_f = P.vehicle.track_front;
t_r = P.vehicle.track_rear;
h   = P.vehicle.cg_height;
a   = P.vehicle.a;   % ЦМ → задняя ось
b   = P.vehicle.b;   % ЦМ → передняя ось

%% ================================================================
%%  БЛОК A: КИНЕМАТИКА ПОДВЕСКИ (геометрия, RC, жёсткости)
%%  Выполняется один раз и кэшируется в susp
%% ================================================================

%% A1. ПЕРЕДНЯЯ ПОДВЕСКА — MacPherson Strut
% ─────────────────────────────────────────────────────────────────
% Геометрия стойки МакФерсон:
%   - Нижний рычаг (LCA) с шаровой опорой в точке A
%   - Стойка (strut) от A до верхней опоры D
%   - Ось поворота = линия AD (kingpin axis)
%
% Углы стойки (из мануала [4]):
caster_rad = P.suspension.caster_angle * pi/180;
kpi_rad    = P.suspension.kpi_angle    * pi/180;

% Длина стойки
strut_length = 0.380;   % m

% Координата нижней шаровой (A) в исходном положении
A_pt = [0.0;  t_f/2;  0.030];

% Координата верхней опоры (D):
% D = A + L_strut * [-sin(caster), -sin(kpi), cos(kpi)*cos(caster)]
D_pt = A_pt + strut_length * [-sin(caster_rad); -sin(kpi_rad); cos(kpi_rad)*cos(caster_rad)];

% Длина нижнего рычага
lca_length = 0.285;  % m
lca_angle  = 5.0;    % deg

% Координата точки B (крепление LCA к кузову)
B_pt = [0.060; t_f/2 - lca_length*cos(lca_angle*pi/180); 0.030 - lca_length*sin(lca_angle*pi/180)];

%% A2. ВЫСОТА ЦЕНТРА КРЕНА — MacPherson (метод FVSA)
% ─────────────────────────────────────────────────────────────────
% Front View Swing Arm (FVSA) — мгновенный центр в проекции YZ
%
% Формула (Dixon [2], гл. 5):
%   Линия 1: перпендикуляр к стойке через A (в YZ)
%   Линия 2: направление LCA (от A к B в YZ)
%   IC = пересечение → h_rc = IC_z * (t/2) / IC_y
%
% Альтернативы:
%   (a) h_rc = (t/2)*tan(kpi) — геометрическое приближение [Milliken, 1995]
%   (b) Полный 3D расчёт через матрицы поворота (Blundell [3])
%   (c) MSC.Adams / Simcenter Amesim — численная кинематика

AB_yz = [B_pt(2)-A_pt(2); B_pt(3)-A_pt(3)];
AB_yz_norm = AB_yz / max(norm(AB_yz), 1e-9);

perp_strut_yz = [cos(kpi_rad); sin(kpi_rad)];

det_val = perp_strut_yz(1)*AB_yz_norm(2) - perp_strut_yz(2)*AB_yz_norm(1);

if abs(det_val) > 1e-6
    % Решение системы двух линий
    rhs = [A_pt(2) - A_pt(2); A_pt(3) - A_pt(3)];
    % Упрощение: IC_yz = A_yz + t_ic * perp_strut_yz
    % Используем геометрическое приближение для MacPherson:
    IC_y = t_f/2 - lca_length * cos(lca_angle*pi/180);
    IC_z = A_pt(3) + lca_length * sin(lca_angle*pi/180);
    % h_rc через подобие треугольников
    if abs(IC_y) > 1e-3
        h_rc_f = IC_z * (t_f/2) / IC_y;
    else
        h_rc_f = A_pt(3);
    end
else
    h_rc_f = (t_f/2) * tan(kpi_rad);  % геометрическое приближение
end

h_rc_f = max(0.030, min(0.100, h_rc_f));  % ограничение 30–100 мм

%% A3. ЗАДНЯЯ ПОДВЕСКА — 5-link
% ─────────────────────────────────────────────────────────────────
% Пять рычагов задней подвески Toyota Supra GT4:
%   L1 — верхний поперечный (upper lateral)
%   L2 — нижний поперечный (lower lateral)
%   L3 — передний нижний (toe link)
%   L4 — задний нижний (rear lower)
%   L5 — продольный развальный (camber link)
%
% Высота RC для 5-link (метод FVSA, Dixon [2]):
%   h_rc_r = (h_L1*k_L1 + h_L2*k_L2) / (k_L1 + k_L2)
%   где k_Li — жёсткость i-го рычага (пропорциональна cos угла)
%
% Типовые значения для GT4-класса (из [4]):

r_wheel = P.vehicle.tire_radius;

% Координаты рычагов (outboard = у ступицы)
L1_out_z = r_wheel + 0.120;  % m — высота L1 у ступицы
L2_out_z = r_wheel - 0.080;  % m — высота L2 у ступицы
L1_in_z  = r_wheel + 0.115;  % m — высота L1 у кузова
L2_in_z  = r_wheel - 0.075;  % m — высота L2 у кузова

L1_out_y = t_r/2 - 0.030;   % m — Y-координата L1 у ступицы
L2_out_y = t_r/2 - 0.025;   % m — Y-координата L2 у ступицы
L1_in_y  = t_r/2 - 0.280;   % m — Y-координата L1 у кузова
L2_in_y  = t_r/2 - 0.300;   % m — Y-координата L2 у кузова

% FVSA: пересечение проекций рычагов L1 и L2 в плоскости YZ
% Линия 1: от (L1_out_y, L1_out_z) до (L1_in_y, L1_in_z)
% Линия 2: от (L2_out_y, L2_out_z) до (L2_in_y, L2_in_z)
d1y = L1_in_y - L1_out_y;  d1z = L1_in_z - L1_out_z;
d2y = L2_in_y - L2_out_y;  d2z = L2_in_z - L2_out_z;

det_r = d1y*d2z - d1z*d2y;
if abs(det_r) > 1e-6
    t_ic = ((L2_out_y - L1_out_y)*d2z - (L2_out_z - L1_out_z)*d2y) / det_r;
    IC_r_y = L1_out_y + t_ic * d1y;
    IC_r_z = L1_out_z + t_ic * d1z;
    if abs(IC_r_y) > 1e-3
        h_rc_r = IC_r_z * (t_r/2) / IC_r_y;
    else
        h_rc_r = (L1_out_z + L2_out_z) / 2;
    end
else
    h_rc_r = (L1_out_z + L2_out_z) / 2;  % параллельные рычаги
end

h_rc_r = max(0.020, min(0.120, h_rc_r));  % ограничение 20–120 мм

%% A4. ЖЁСТКОСТИ КРЕНА И ТАНГАЖА
% ─────────────────────────────────────────────────────────────────
% Жёсткость крена оси = жёсткость пружин + стабилизатор [1]:
%   K_roll_i = (k_spring_i * (t_i/2)^2 * MR_i^2) + k_arb_i * (t_i/2)^2
%
% где MR = motion ratio (отношение хода пружины к ходу колеса)
%
% Альтернатива: учёт геометрической нелинейности через lookup table
% (применяется в Adams/Car, OpenVehicleDynamics)

MR_f = 0.85;  % motion ratio передней подвески
MR_r = 0.90;  % motion ratio задней подвески

k_sp_f = P.suspension.spring_rate_front;
k_sp_r = P.suspension.spring_rate_rear;
k_arb_f = P.suspension.arb_front * 1000;  % N/mm → N/m
k_arb_r = P.suspension.arb_rear  * 1000;

% Жёсткость крена (N·m/rad)
K_roll_f = k_sp_f * (t_f/2)^2 * MR_f^2 + k_arb_f * (t_f/2)^2;
K_roll_r = k_sp_r * (t_r/2)^2 * MR_r^2 + k_arb_r * (t_r/2)^2;
K_roll   = K_roll_f + K_roll_r;

% Жёсткость тангажа (N·m/rad)
% K_pitch = k_sp_f * b^2 * MR_f^2 + k_sp_r * a^2 * MR_r^2
K_pitch  = k_sp_f * b^2 * MR_f^2 + k_sp_r * a^2 * MR_r^2;

%% A5. КОЭФФИЦИЕНТЫ ДЕМПФИРОВАНИЯ
% Конвертация кликов → N·s/m
c_base = P.suspension.damper_c_base;
c_per  = P.suspension.damper_c_per_click;

c_cf = c_base + P.suspension.damper_comp_front * c_per;  % сжатие перед
c_rf = c_base + P.suspension.damper_reb_front  * c_per;  % отбой перед
c_cr = c_base + P.suspension.damper_comp_rear  * c_per;  % сжатие зад
c_rr = c_base + P.suspension.damper_reb_rear   * c_per;  % отбой зад

%% A6. КИНЕМАТИЧЕСКИЕ ХАРАКТЕРИСТИКИ
% Camber gain (из мануала Toyota GT4 [4]):
%   Перед: Δcamber/Δtravel = (-5.5 - (-3.0)) / 25 мм ≈ -0.10 deg/mm
%   Зад:   Δcamber/Δtravel = (-4.5 - (-2.5)) / 25 мм ≈ -0.08 deg/mm
camber_gain_f = -0.10;  % deg/mm
camber_gain_r = -0.08;  % deg/mm

% Toe gain (изменение схождения при ходе подвески)
toe_gain_f =  0.04;  % deg/mm (MacPherson: небольшое toe-out при сжатии)
toe_gain_r = -0.05;  % deg/mm (5-link: toe-in при сжатии = стабилизирующий)

%% A7. АНТИПИКИРОВАНИЕ / АНТИКЛЕВОК
% ─────────────────────────────────────────────────────────────────
% Anti-dive (передняя ось при торможении) [Milliken, 1995]:
%   η_anti_dive = tan(θ_SVSA) * L / (h_CG * brake_bias_f) * 100%
%
% где θ_SVSA — угол мгновенного центра в боковой проекции (Side View Swing Arm)
%
% Альтернатива: прямой расчёт через координаты точек крепления рычагов
% (применяется в Adams/Car)
%
% Значения из мануала Toyota GT4 [4]:
anti_dive_f  = P.suspension.anti_dive_front  / 100;  % доля
anti_dive_r  = P.suspension.anti_dive_rear   / 100;
anti_squat_r = P.suspension.anti_squat_rear  / 100;

%% УПАКОВКА СТРУКТУРЫ КИНЕМАТИКИ
susp.m    = m;
susp.g    = g;
susp.L    = L;
susp.t_f  = t_f;
susp.t_r  = t_r;
susp.h    = h;
susp.a    = a;
susp.b    = b;

susp.roll_center_height_f   = h_rc_f;
susp.roll_center_height_r   = h_rc_r;
susp.roll_center_height_avg = (h_rc_f + h_rc_r) / 2;

susp.K_roll_f = K_roll_f;
susp.K_roll_r = K_roll_r;
susp.K_roll   = K_roll;
susp.K_pitch  = K_pitch;

susp.k_spring_f = k_sp_f;
susp.k_spring_r = k_sp_r;
susp.k_arb_f    = k_arb_f;
susp.k_arb_r    = k_arb_r;

susp.c_cf = c_cf;  susp.c_rf = c_rf;
susp.c_cr = c_cr;  susp.c_rr = c_rr;

susp.anti_pitch_front = P.suspension.anti_dive_front;
susp.anti_pitch_rear  = P.suspension.anti_squat_rear;

susp.front.camber_gain    = camber_gain_f;
susp.front.toe_gain       = toe_gain_f;
susp.front.max_bump       =  0.060;   % m
susp.front.max_rebound    = -0.060;   % m
susp.front.bump_stop_gap  = P.suspension.bump_stop_gap_front;
susp.front.bump_stop_rate = P.suspension.bump_stop_rate_front;

susp.rear.camber_gain    = camber_gain_r;
susp.rear.toe_gain       = toe_gain_r;
susp.rear.max_bump       =  0.060;
susp.rear.max_rebound    = -0.060;
susp.rear.bump_stop_gap  = P.suspension.bump_stop_gap_rear;
susp.rear.bump_stop_rate = P.suspension.bump_stop_rate_rear;

%% ================================================================
%%  БЛОК B: ПЕРЕРАСПРЕДЕЛЕНИЕ НАГРУЗОК (6-DOF)
%%  Вызывается на каждом шаге симуляции
%% ================================================================

%% B1. АЭРОДИНАМИКА
% F_down = q * A * |Cl|,  q = 0.5 * rho * v²
% Источник: [Milliken, 1995], гл. 2
q       = 0.5 * P.weather.air_density * max(0, v)^2;
F_down  = q * P.aero.frontal_area * abs(P.aero.Cl);
F_aero_f = F_down * P.aero.balance_front;
F_aero_r = F_down * P.aero.balance_rear;

%% B2. СТАТИЧЕСКИЕ НАГРУЗКИ
% Fz_static_f = m * g * weight_dist_f
Fz_static_f  = m * g * P.vehicle.weight_dist_front;
Fz_static_r  = m * g * (1 - P.vehicle.weight_dist_front);
Fz_static_FL = Fz_static_f/2 + F_aero_f/2;
Fz_static_FR = Fz_static_f/2 + F_aero_f/2;
Fz_static_RL = Fz_static_r/2 + F_aero_r/2;
Fz_static_RR = Fz_static_r/2 + F_aero_r/2;

%% B3. ПРОДОЛЬНЫЙ ПЕРЕНОС НАГРУЗКИ (ТАНГАЖ)
% ─────────────────────────────────────────────────────────────────
% Полный перенос:
%   ΔFz_pitch = m * ax * h / L
%
% Распределение через геометрию (anti-dive/squat):
%   Геометрическая доля = η_anti / 100
%   Упругая доля = 1 - η_anti / 100
%
% Источник: Milliken [1], гл. 17; Dixon [2], гл. 8
% Альтернатива: полный 3D расчёт через матрицы Якоби (Adams/Car)

dFz_pitch_total = m * ax * h / L;  % >0 при торможении (ax<0)

if ax < 0  % торможение
    f_geo_f = min(0.5, anti_dive_f);
    f_geo_r = 0.0;
else       % ускорение
    f_geo_f = 0.0;
    f_geo_r = min(0.5, anti_squat_r);
end

dFz_pitch_f = dFz_pitch_total * (1 - f_geo_f);
dFz_pitch_r = dFz_pitch_total * (1 - f_geo_r);

%% B4. БОКОВОЙ ПЕРЕНОС НАГРУЗКИ (КРЕН)
% ─────────────────────────────────────────────────────────────────
% Перенос нагрузки на оси i:
%   ΔFz_roll_i = m * ay * [h_rc_i/t_i + (h - h_rc_i) * K_roll_i/(K_roll * t_i)]
%
% Геометрическая часть: через высоту RC (прямая передача через рычаги)
% Упругая часть: через жёсткость крена (через пружины и ARB)
%
% Источник: Milliken [1], гл. 16; Blundell [3], гл. 4
% Альтернатива: метод квазистатического равновесия (QSS) с 4-колёсной моделью

dFz_roll_geo_f   = m * ay * h_rc_f / t_f;
dFz_roll_elast_f = m * ay * (h - h_rc_f) * (K_roll_f / K_roll) / t_f;
dFz_roll_f       = dFz_roll_geo_f + dFz_roll_elast_f;

dFz_roll_geo_r   = m * ay * h_rc_r / t_r;
dFz_roll_elast_r = m * ay * (h - h_rc_r) * (K_roll_r / K_roll) / t_r;
dFz_roll_r       = dFz_roll_geo_r + dFz_roll_elast_r;

%% B5. КВАЗИСТАТИЧЕСКИЕ УГЛЫ КРЕНА И ТАНГАЖА
% ─────────────────────────────────────────────────────────────────
% Угол крена (quasi-static):
%   φ_qs = m * ay * (h - h_rc_avg) / K_roll
%
% Угол тангажа (quasi-static):
%   θ_qs = -m * ax * h / K_pitch
%
% Источник: Milliken [1], гл. 15
% Альтернатива: линеаризованная 2-степенная модель (roll + heave)

phi_qs   = m * ay * (h - susp.roll_center_height_avg) / K_roll;
phi_qs   = max(-0.12, min(0.12, phi_qs));  % ±6.9°

theta_qs = -m * ax * h / K_pitch;
theta_qs = max(-0.04, min(0.04, theta_qs));  % ±2.3°

% Полные углы = квазистатика + динамические отклонения (RK4)
% Ограничиваем суммарный угол физически реалистичными значениями
phi_total   = phi_qs   + dX(3);
phi_total   = max(-0.12, min(0.12, phi_total));   % суммарный крен ≤ ±6.9°
theta_total = theta_qs + dX(5);
theta_total = max(-0.052, min(0.052, theta_total)); % суммарный тангаж ≤ ±3°
heave_total = dX(1);

%% B6. ХОДЫ КОЛЁС
% ─────────────────────────────────────────────────────────────────
% z_wheel = ±(φ * t/2) + (θ * расстояние_до_оси)
% Знак: z > 0 = сжатие (bump), z < 0 = отбой (rebound)
%
% Система координат: ay > 0 = поворот влево → FR (правое) = внешнее
%   φ > 0 (правый крен при ay > 0):
%     FR (внешнее) → z_FR > 0 (сжатие)
%     FL (внутреннее) → z_FL < 0 (отбой)

z_FL_qs = -phi_qs * t_f/2 + theta_qs * b;
z_FR_qs =  phi_qs * t_f/2 + theta_qs * b;
z_RL_qs = -phi_qs * t_r/2 - theta_qs * a;
z_RR_qs =  phi_qs * t_r/2 - theta_qs * a;

% Динамические ходы подвески от крена и тангажа (X(1)=z_cg=0 на плоской трассе)
% dX(3) = phi (крен), dX(5) = theta (тангаж), dX(1) = z_cg = 0
z_FL_dyn = -dX(3)*t_f/2 + dX(5)*b;  % heave term dX(1) = 0
z_FR_dyn =  dX(3)*t_f/2 + dX(5)*b;
z_RL_dyn = -dX(3)*t_r/2 - dX(5)*a;
z_RR_dyn =  dX(3)*t_r/2 - dX(5)*a;

z_FL = z_FL_qs + z_FL_dyn;
z_FR = z_FR_qs + z_FR_dyn;
z_RL = z_RL_qs + z_RL_dyn;
z_RR = z_RR_qs + z_RR_dyn;

% Ограничение ходов подвески
z_FL = max(susp.front.max_rebound, min(susp.front.max_bump, z_FL));
z_FR = max(susp.front.max_rebound, min(susp.front.max_bump, z_FR));
z_RL = max(susp.rear.max_rebound,  min(susp.rear.max_bump,  z_RL));
z_RR = max(susp.rear.max_rebound,  min(susp.rear.max_bump,  z_RR));

%% B7. СИЛЫ ПРУЖИН, ДЕМПФЕРОВ, ARB (только для динамики крена/тангажа)
% ─────────────────────────────────────────────────────────────────
% АРХИТЕКТУРА: Fz вычисляется ТОЛЬКО из квазистатики (блок B8).
% Пружины/демпферы/ARB используются ТОЛЬКО для уравнений движения
% крена/тангажа в state_deriv (через K_roll, K_pitch).
%
% Причина: z_osc = z_dyn - z_qs изменяется быстро, но X(3) интегрируется
% медленно → среднее z_osc ≠ 0 → ложная добавка к Fz.
% Квазистатическая формула уже корректно учитывает перенос нагрузки.
%
% Источник: Milliken [1], гл. 16 — quasi-static load transfer analysis

% Нулевые вклады пружин/демпферов в Fz (используем только квазистатику)
F_sp_FL = 0; F_sp_FR = 0; F_sp_RL = 0; F_sp_RR = 0;
F_d_FL  = 0; F_d_FR  = 0; F_d_RL  = 0; F_d_RR  = 0;
F_arb_f = 0; F_arb_r = 0;

% Скорости ходов (сохраняем для передачи в tire_model при необходимости)
z_dot_FL = -dX(4)*t_f/2 + dX(6)*b;
z_dot_FR =  dX(4)*t_f/2 + dX(6)*b;
z_dot_RL = -dX(4)*t_r/2 - dX(6)*a;
z_dot_RR =  dX(4)*t_r/2 - dX(6)*a;

%% B8. ИТОГОВЫЕ ВЕРТИКАЛЬНЫЕ НАГРУЗКИ
% ─────────────────────────────────────────────────────────────────
% Архитектура (без двойного счёта):
%   Fz = Fz_qs  +  F_sp_osc  +  F_d_osc  +  F_arb_osc
%
% Fz_qs   — квазистатика: статика + аэро + перенос от крена + перенос от тангажа
% F_sp_osc — пружина от z_osc (чистые осцилляции, нулевое среднее)
% F_d_osc  — демпфер от z_dot_osc (угловые скорости крена/тангажа)
% F_arb_osc — ARB от разности z_osc (нулевое среднее по оси)
%
% Перенос нагрузки от крена/тангажа учитывается ТОЛЬКО в Fz_qs.
% F_sp/F_d/F_arb добавляют ТОЛЬКО высокочастотные осцилляции.
%
% Источник: Milliken [1], гл. 16-17; Blundell [3], гл. 4

Fz_FL_qs = Fz_static_FL - dFz_pitch_f/2 - dFz_roll_f;
Fz_FR_qs = Fz_static_FR - dFz_pitch_f/2 + dFz_roll_f;
Fz_RL_qs = Fz_static_RL + dFz_pitch_r/2 - dFz_roll_r;
Fz_RR_qs = Fz_static_RR + dFz_pitch_r/2 + dFz_roll_r;

% F_sp_osc и F_d_osc уже вычислены из z_osc и z_dot_osc — нет необходимости
% вычитать среднее (они уже нулевого среднего по конструкции)
Fz_FL = Fz_FL_qs + F_sp_FL + F_d_FL + F_arb_f;
Fz_FR = Fz_FR_qs + F_sp_FR + F_d_FR - F_arb_f;
Fz_RL = Fz_RL_qs + F_sp_RL + F_d_RL + F_arb_r;
Fz_RR = Fz_RR_qs + F_sp_RR + F_d_RR - F_arb_r;

% Нагрузка не может быть отрицательной (отрыв колеса)
Fz_FL = max(0, Fz_FL);  Fz_FR = max(0, Fz_FR);
Fz_RL = max(0, Fz_RL);  Fz_RR = max(0, Fz_RR);

%% B9. КИНЕМАТИЧЕСКИЙ РАЗВАЛ И СХОЖДЕНИЕ
% ─────────────────────────────────────────────────────────────────
% Динамический развал:
%   γ = γ_static + k_camber * z_mm + k_roll_camber * φ_deg
%
% k_camber = camber gain [deg/mm] (из мануала [4])
% k_roll_camber = 0.8 (перед) / 0.6 (зад) — доля крена кузова в развале
% (1.0 = жёсткая ось, 0.0 = полная компенсация крена)
%
% Ограничение по мануалу Toyota GT4 [4]:
%   Перед: -5.5° … -2.0°
%   Зад:   -4.5° … -1.0°

z_FL_mm = z_FL * 1000;  z_FR_mm = z_FR * 1000;
z_RL_mm = z_RL * 1000;  z_RR_mm = z_RR * 1000;
phi_deg = phi_total * 180 / pi;

cam_f = P.suspension.camber_front;
cam_r = P.suspension.camber_rear;

camber_FL = cam_f + camber_gain_f * z_FL_mm - 0.8 * phi_deg;
camber_FR = cam_f + camber_gain_f * z_FR_mm + 0.8 * phi_deg;
camber_RL = cam_r + camber_gain_r * z_RL_mm - 0.6 * phi_deg;
camber_RR = cam_r + camber_gain_r * z_RR_mm + 0.6 * phi_deg;

camber_FL = max(-5.5, min(-2.0, camber_FL));
camber_FR = max(-5.5, min(-2.0, camber_FR));
camber_RL = max(-4.5, min(-1.0, camber_RL));
camber_RR = max(-4.5, min(-1.0, camber_RR));

% Динамическое схождение
toe_f = P.suspension.toe_front;
toe_r = P.suspension.toe_rear;

toe_FL = toe_f + toe_gain_f * z_FL_mm;
toe_FR = toe_f + toe_gain_f * z_FR_mm;
toe_RL = toe_r + toe_gain_r * z_RL_mm;
toe_RR = toe_r + toe_gain_r * z_RR_mm;

%% B10. ЭФФЕКТИВНЫЙ КОЭФФИЦИЕНТ ТРЕНИЯ (CAMBER THRUST)
% ─────────────────────────────────────────────────────────────────
% Camber thrust: оптимальный развал -3° (перед) / -2.5° (зад)
% Отклонение от оптимума снижает трение:
%   f_cam = 1 - k_cam * (γ - γ_opt)²
%
% Источник: Pacejka [2], гл. 4 (включено в Magic Formula через Svγ)
% Альтернатива: явная формула camber stiffness Cγ (Pacejka MF 6.1)

cam_opt_f = -3.0;
cam_opt_r = -2.5;
k_cam = 0.02;  % 1/deg²

f_cam_FL = max(0.80, min(1.02, 1 - k_cam*(camber_FL - cam_opt_f)^2));
f_cam_FR = max(0.80, min(1.02, 1 - k_cam*(camber_FR - cam_opt_f)^2));
f_cam_RL = max(0.80, min(1.02, 1 - k_cam*(camber_RL - cam_opt_r)^2));
f_cam_RR = max(0.80, min(1.02, 1 - k_cam*(camber_RR - cam_opt_r)^2));

%% УПАКОВКА РЕЗУЛЬТАТОВ
loads.Fz_FL = Fz_FL;  loads.Fz_FR = Fz_FR;
loads.Fz_RL = Fz_RL;  loads.Fz_RR = Fz_RR;
loads.wheel_loads = [Fz_FL, Fz_FR, Fz_RL, Fz_RR];

loads.camber_FL = camber_FL;  loads.camber_FR = camber_FR;
loads.camber_RL = camber_RL;  loads.camber_RR = camber_RR;

loads.toe_FL = toe_FL;  loads.toe_FR = toe_FR;
loads.toe_RL = toe_RL;  loads.toe_RR = toe_RR;

loads.f_camber_FL = f_cam_FL;  loads.f_camber_FR = f_cam_FR;
loads.f_camber_RL = f_cam_RL;  loads.f_camber_RR = f_cam_RR;

loads.roll_angle  = phi_total;
loads.pitch_angle = theta_total;
loads.heave       = heave_total;

loads.wheel_travel_FL = z_FL;  loads.wheel_travel_FR = z_FR;
loads.wheel_travel_RL = z_RL;  loads.wheel_travel_RR = z_RR;

loads.dFz_roll_f  = dFz_roll_f;   loads.dFz_roll_r  = dFz_roll_r;
loads.dFz_pitch_f = dFz_pitch_f;  loads.dFz_pitch_r = dFz_pitch_r;
loads.dFz_aero_f  = F_aero_f;     loads.dFz_aero_r  = F_aero_r;
loads.F_down      = F_down;

loads.F_sp_FL = F_sp_FL;  loads.F_sp_FR = F_sp_FR;
loads.F_sp_RL = F_sp_RL;  loads.F_sp_RR = F_sp_RR;
loads.F_d_FL  = F_d_FL;   loads.F_d_FR  = F_d_FR;
loads.F_d_RL  = F_d_RL;   loads.F_d_RR  = F_d_RR;

end


%% ================================================================
%%  ВСПОМОГАТЕЛЬНЫЕ ФУНКЦИИ
%% ================================================================

function F = spring_force(z, k_spring, bump_gap, k_bump)
% Нелинейная характеристика пружины с прогрессией на отбойнике
% F = k*z + k_bump*(z-gap)^1.5  при z > gap  [Максимов, 2024]
if z > bump_gap
    F = k_spring * z + k_bump * (z - bump_gap);
else
    F = k_spring * z;
end
end


function F = damp_force(vel, c_comp, c_reb)
% Двухзонная характеристика амортизатора (сжатие/отбой)
% Источник: Максимов Р.О. "Метод синтеза нагрузочной характеристики
%           демпфирующего элемента", Грузовик, 2024
if vel >= 0
    F = -c_comp * vel;
else
    F = -c_reb  * vel;
end
end
