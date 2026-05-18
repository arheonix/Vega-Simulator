function P = supra_gt4_params(P)
%% ================================================================
%%  3. НАСТРОЙКИ ПОДВЕСКИ
%% ================================================================
% Источник: Toyota Supra GT4 Customer Racing Manual [1]

%% 3.1 Развал (Camber)
% Диапазон мануала: перед -2.0° … -5.5°, зад -1.0° … -4.5° [1]
P.suspension.camber_front = -3.0;  % ° (отрицательный = наклон колеса внутрь)
P.suspension.camber_rear  = -2.5;  % °

%% 3.2 Схождение (Toe)
% Toe-in (+) = колёса смотрят внутрь; Toe-out (-) = наружу
P.suspension.toe_front = 0.00;   % ° (нейтральное)
P.suspension.toe_rear  = 0.10;   % ° (небольшое toe-in для стабильности)

%% 3.3 Дорожный просвет (Ride Height)
% Влияет на: высоту ЦМ, аэродинамический диффузор, ходы подвески
P.suspension.ride_height_front = 70;   % мм — от земли до нижней части кузова
P.suspension.ride_height_rear  = 75;   % мм

%% 3.4 Жёсткость пружин (Spring Rate)
% Влияет на: крен, тангаж, ходы колёс, распределение нагрузок
P.suspension.spring_rate_front = 80000;  % N/m — жёсткость пружины (на колесо)
P.suspension.spring_rate_rear  = 75000;  % N/m

%% 3.5 Амортизаторы (Dampers)
% Настройка в кликах (0–30), конвертируется в N·s/m в suspension_model.m
% Диапазон: 0 clicks = мягко, 30 clicks = жёстко
P.suspension.damper_comp_front = 15;   % clicks — сжатие перед
P.suspension.damper_reb_front  = 15;   % clicks — отбой перед
P.suspension.damper_comp_rear  = 15;   % clicks — сжатие зад
P.suspension.damper_reb_rear   = 15;   % clicks — отбой зад

% Коэффициент конвертации: c [N·s/m] = c_base + clicks * c_per_click
P.suspension.damper_c_base      = 1500;  % N·s/m — минимальное демпфирование
P.suspension.damper_c_per_click = 150;   % N·s/m на клик

%% 3.6 Стабилизаторы поперечной устойчивости (ARB)
% Влияют на: распределение крена между осями, баланс поворачиваемости
P.suspension.arb_front = 50;   % N/mm — жёсткость переднего стабилизатора
P.suspension.arb_rear  = 50;   % N/mm — жёсткость заднего стабилизатора

%% 3.7 Антипикирование / Антиклевок (Anti-dive / Anti-squat)
% Геометрия рычагов определяет долю тормозных/тяговых сил,
% передаваемых через геометрию (а не через пружины)
% Значение 100% = полное антипикирование (нет тангажа при торможении)
P.suspension.anti_dive_front  = 25;   % % — антипикирование перед (при торможении)
P.suspension.anti_dive_rear   = 15;   % % — антипикирование зад
P.suspension.anti_squat_rear  = 35;   % % — антиклевок зад (при ускорении)

%% 3.8 Кастер и KPI (Caster & Kingpin Inclination)
% Фиксированная геометрия MacPherson (не регулируется)
P.suspension.caster_angle  = 6.5;    % ° — продольный наклон оси поворота
P.suspension.kpi_angle     = 12.5;   % ° — поперечный наклон оси поворота
P.suspension.caster_trail  = 25.0;   % мм — плечо обкатки
P.suspension.scrub_radius  = 18.0;   % мм — плечо скрёба

%% 3.9 Bump Stop (ограничитель хода)
P.suspension.bump_stop_gap_front  = 0.020;   % m — зазор до отбойника
P.suspension.bump_stop_gap_rear   = 0.020;   % m
P.suspension.bump_stop_rate_front = 300000;  % N/m — жёсткость отбойника
P.suspension.bump_stop_rate_rear  = 280000;  % N/m

fprintf('  Suspension: camber F/R=%.1f°/%.1f°  toe F/R=%.2f°/%.2f°\n', ...
    P.suspension.camber_front, P.suspension.camber_rear, ...
    P.suspension.toe_front, P.suspension.toe_rear);
fprintf('             springs F/R=%.0f/%.0f N/m  ARB F/R=%.0f/%.0f N/mm\n', ...
    P.suspension.spring_rate_front, P.suspension.spring_rate_rear, ...
    P.suspension.arb_front, P.suspension.arb_rear);

%% ================================================================
%%  4. АЭРОДИНАМИКА
%% ================================================================
% Источник: Toyota Supra GT4 Manual [1], CFD-данные производителя

%% 4.1 Угол заднего антикрыла (Rear Wing Angle)
% Влияет на: прижимную силу (Cl), аэродинамическое сопротивление (Cd)
% Диапазон: 0° (минимальное сопротивление) … 15° (максимальная прижимная сила)
P.aero.rear_wing_angle = 8.0;   % ° — угол атаки заднего крыла

%% 4.2 Базовые аэродинамические коэффициенты (при wing=0°)
P.aero.Cd_base    = 0.35;   % [-] — коэффициент лобового сопротивления
P.aero.Cl_base    = -1.80;  % [-] — коэффициент прижимной силы (отрицательный = вниз)
P.aero.frontal_area = 2.50; % m² — площадь лобового сечения

% Чувствительность к углу крыла:
%   Cd(alpha) = Cd_base + k_Cd * alpha
%   Cl(alpha) = Cl_base - k_Cl * alpha  (более отрицательный = больше прижимная сила)
P.aero.k_Cd_wing  = 0.012;  % 1/° — прирост Cd на градус угла крыла
P.aero.k_Cl_wing  = 0.065;  % 1/° — прирост |Cl| на градус угла крыла

% Итоговые коэффициенты (с учётом угла крыла)
P.aero.Cd = P.aero.Cd_base + P.aero.k_Cd_wing * P.aero.rear_wing_angle;
P.aero.Cl = P.aero.Cl_base - P.aero.k_Cl_wing * P.aero.rear_wing_angle;

%% 4.3 Распределение прижимной силы перед/зад
% Supra GT4: диффузор + заднее крыло → ~45% перед, ~55% зад
P.aero.balance_front = 0.45;  % [-] — доля прижимной силы на переднюю ось
P.aero.balance_rear  = 0.55;  % [-] — доля прижимной силы на заднюю ось

fprintf('  Aero:     wing=%.0f°  Cd=%.3f  Cl=%.3f\n', ...
    P.aero.rear_wing_angle, P.aero.Cd, P.aero.Cl);

%% ================================================================
%%  5. ФИКСИРОВАННЫЕ ПАРАМЕТРЫ АВТОМОБИЛЯ
%% ================================================================
% Источник: Toyota Supra GT4 Customer Racing Manual [1]

P.vehicle.name              = 'Toyota Supra GT4';
P.vehicle.mass              = 1425;   % kg — полная масса с пилотом
P.vehicle.wheelbase         = 2.470;  % m  — колёсная база
P.vehicle.wheelbase_actual  = 2.470;  % m  (псевдоним для совместимости)
P.vehicle.track_front       = 1.625;  % m  — колея передняя
P.vehicle.track_rear        = 1.630;  % m  — колея задняя
P.vehicle.cg_height         = 0.420;  % m  — высота центра масс
P.vehicle.weight_dist_front = 0.52;   % [-] — 52% массы на передней оси

% Моменты инерции (оценочные для GT4-класса)
P.vehicle.Ixx = 450;   % kg·m² — момент инерции крена (roll)
P.vehicle.Iyy = 1800;  % kg·m² — момент инерции тангажа (pitch)
P.vehicle.Izz = 1600;  % kg·m² — момент инерции рыскания (yaw)

% Расстояния ЦМ до осей
P.vehicle.a = P.vehicle.wheelbase * (1 - P.vehicle.weight_dist_front); % ЦМ → задняя ось
P.vehicle.b = P.vehicle.wheelbase * P.vehicle.weight_dist_front;        % ЦМ → передняя ось

% Силовая установка
P.vehicle.power_max              = 320000;  % W   — максимальная мощность (320 кВт)
P.vehicle.torque_max             = 650;     % N·m — максимальный крутящий момент
P.vehicle.engine_speed_max       = 7200;    % rpm — максимальные обороты
P.vehicle.gear_ratios            = [3.18, 2.20, 1.66, 1.29, 1.00, 0.85, 0.69, 0.63];
P.vehicle.final_drive            = 3.46;
P.vehicle.transmission_efficiency = 0.95;  % [-] — КПД трансмиссии

% Тормоза
P.vehicle.brake_bias             = 0.60;   % [-] — доля тормозного усилия спереди

% Тип привода
P.vehicle.drive_type             = 'RWD';  % Задний привод

% Дополнительные параметры для совместимости с suspension_model.m
P.vehicle.tire_radius            = P.tires.radius;
P.vehicle.air_density            = P.weather.air_density;
P.vehicle.frontal_area           = P.aero.frontal_area;
P.vehicle.downforce_coef         = P.aero.Cl;
P.vehicle.drag_coef              = P.aero.Cd;
P.vehicle.tire_friction_base     = P.tires.mu_base * P.weather.grip_factor;
P.vehicle.tire_friction          = P.vehicle.tire_friction_base;
P.vehicle.weight_dist_front_val  = P.vehicle.weight_dist_front;

% Параметры подвески для совместимости
P.vehicle.brake_bias_val         = P.vehicle.brake_bias;

fprintf('  Vehicle:  m=%.0f kg  WB=%.3f m  CG=%.0f mm  P=%.0f kW\n', ...
    P.vehicle.mass, P.vehicle.wheelbase, P.vehicle.cg_height*1000, ...
    P.vehicle.power_max/1000);