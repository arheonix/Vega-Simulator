function P = yokohama_advan(P)
%% ================================================================
%%  2. TIRE PRESSURE
%% ================================================================
% Yokohama ADVAN A005  280/680R18  (GT4)
%
% Pressure influences (tire_model.m):
%   (a) Contact area:            A_contact = Fz / (p * k_defl)
%   (b) Tire stiffness:          C_alpha = C_alpha0 * (p/p_ref)^n_p
%   (c) Coefficient Pacejka B:   B = B0 * (p/p_ref)^k_B
%   (d) Thermodynamics:          less area → less heat transfer
%   (e) Rolling resistance:      Crr ~ 1/sqrt(p)
%
% Range: 1.8 – 1.59 bar (hot)
% Recommended: 1.4 – 1.5 bar (cold), ~1.8–1.9 bar (hot)

P.tires.pressure_front_cold = 1.50;  % bar — холодное давление перед
P.tires.pressure_rear_cold  = 1.45;  % bar — холодное давление зад

% Эталонное давление для нормировки Pacejka-коэффициентов [2]
P.tires.pressure_ref        = 1.80;  % bar — эталонное (при котором калиброван Pacejka)

% Тепловое расширение: p_hot = p_cold * (T_hot + 273) / (T_cold + 273)
% При прогреве от 25°C до 90°C: p_hot ≈ p_cold * 1.22
P.tires.delta_p_per_degC    = 0.007; % bar/°C — прирост давления при нагреве

% Геометрия шины (Yokohama ADVAN A005 280/680R18)
P.tires.width_mm            = 280;   % мм — ширина профиля
P.tires.aspect_ratio        = 680;   % мм — высота профиля (для R18 = наружный диаметр)
P.tires.rim_diameter_inch   = 18;    % дюймов — диаметр обода
P.tires.radius              = 0.330; % m  — динамический радиус качения
P.tires.mass_per_wheel      = 12.5;  % kg — масса колеса в сборе (шина + диск)

% Коэффициент деформации шины (contact patch model)
% A_contact = Fz / (p_bar * 1e5 * k_defl)
P.tires.k_deflection        = 0.012; % [-] — коэффициент деформации профиля

% Pacejka базовые коэффициенты (при p_ref) — Yokohama ADVAN A005 [2,3]
P.tires.pacejka.B_lat       = 10.5;  % [-] — stiffness factor (боковая)
P.tires.pacejka.C_lat       = 1.30;  % [-] — shape factor
P.tires.pacejka.E_lat       = -0.50; % [-] — curvature factor
P.tires.pacejka.B_long      = 11.0;  % [-] — stiffness factor (продольная)
P.tires.pacejka.C_long      = 1.65;  % [-] — shape factor
P.tires.pacejka.E_long      = -0.30; % [-] — curvature factor
P.tires.pacejka.D_lat       = 1.65;  % [-] — peak factor (боковая, * Fz)
P.tires.pacejka.D_long      = 1.55;  % [-] — peak factor (продольная, * Fz)

% Чувствительность Pacejka к давлению (показатели степени)
% B(p) = B0 * (p/p_ref)^k_B — из [Fevrier & Fandard, 2006]
P.tires.pacejka.k_B_pressure = 0.30; % [-] — степень влияния p на B
P.tires.pacejka.k_D_pressure = 0.08; % [-] — степень влияния p на D (пик силы)

% Базовый коэффициент трения (при T_opt, p_ref, новый протектор)
P.tires.mu_base             = 1.65;  % [-] — для Yokohama ADVAN A005 на сухом

% Термодинамика шины
P.tires.thermal.T_ambient    = P.weather.air_temperature;  % °C
P.tires.thermal.T_initial    = P.weather.track_temperature + 5; % °C — начальная
P.tires.thermal.T_optimal    = 85.0;  % °C — оптимальная рабочая температура
P.tires.thermal.T_critical   = 130.0; % °C — критическая (деградация резины)
P.tires.thermal.mass         = 8.5;   % kg — тепловая масса протектора
P.tires.thermal.heat_capacity = 1800; % J/(kg·K) — теплоёмкость резины
P.tires.thermal.k_heat_long  = 0.40;  % [-] — доля продольной мощности скольжения → тепло (откалибровано: T_eq≈85°C)
P.tires.thermal.k_heat_lat   = 0.15;  % [-] — доля боковой мощности скольжения → тепло (увеличено для T_avg≥82°C)
P.tires.thermal.Crr_heat     = 0.0036;% [-] — доля сопротивления качению → тепло (Crr≈0.014, heat≈26%)
P.tires.thermal.k_cool_base  = 30.0;  % W/(m²·K) — базовый коэффициент охлаждения
P.tires.thermal.k_cool_vel   = 1.0;   % W/(m²·K)/(m/s) — скоростное охлаждение
P.tires.thermal.surface_area = 0.45;  % m² — площадь поверхности шины (протектор+боковина)

% Влияние давления на теплоотдачу:
% k_cool_eff = k_cool * (p/p_ref)^k_cool_p
% Меньше давление → больше пятно контакта → лучше теплоотдача в асфальт
P.tires.thermal.k_cool_pressure = -0.25; % [-] — степень влияния p на охлаждение

% Износ шины
P.tires.wear.initial_tread   = 7.0;   % мм — начальная глубина протектора
P.tires.wear.critical_tread  = 1.5;   % мм — критический износ
P.tires.wear.k_wear_base     = 3e-9;  % мм/(N·s) — базовая скорость износа
P.tires.wear.k_wear_temp     = 0.015; % 1/°C — усиление износа от температуры
P.tires.wear.k_wear_slip     = 0.8;   % [-] — усиление износа от скольжения

fprintf('  Tires:    p_front=%.2f bar  p_rear=%.2f bar  mu_base=%.2f\n', ...
    P.tires.pressure_front_cold, P.tires.pressure_rear_cold, P.tires.mu_base);