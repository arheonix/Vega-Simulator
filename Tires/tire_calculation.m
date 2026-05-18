function tire_state = tire_calculation(P, tire_state_prev, wheel_loads, ...
                                  slip_angles, slip_ratios, v, dt, car_type)
% TIRE_MODEL  Модель шин: Pacejka Combined Slip + термодинамика + давление
%
% ╔══════════════════════════════════════════════════════════════════╗
% ║  МОДУЛЬ 3: ШИНЫ — Yokohama ADVAN A005 280/680R18               ║
% ╚══════════════════════════════════════════════════════════════════╝
%
% КЛЮЧЕВОЕ НОВОВВЕДЕНИЕ: Влияние давления в шинах на:
%   (1) Площадь пятна контакта → коэффициент трения
%   (2) Жёсткость Pacejka (B-коэффициент)
%   (3) Тепловой баланс (меньше давление → лучше теплоотдача)
%   (4) Сопротивление качению
%   (5) Горячее давление (через закон идеального газа)
%
% ВХОДНЫЕ ПАРАМЕТРЫ:
%   P               — структура из input_params()
%   tire_state_prev — предыдущее состояние (или [] для инициализации)
%   wheel_loads     — [FL, FR, RL, RR] вертикальные нагрузки [N]
%   slip_angles     — [FL, FR, RL, RR] углы увода [рад]
%   slip_ratios     — [FL, FR, RL, RR] продольное проскальзывание [-]
%   v               — скорость автомобиля [m/s]
%   dt              — шаг времени [s]
%
% ВЫХОДНЫЕ ПАРАМЕТРЫ:
%   tire_state.temperature(4)        — температура протектора [°C]
%   tire_state.pressure_hot(4)       — горячее давление [bar]
%   tire_state.contact_area(4)       — площадь пятна контакта [м²]
%   tire_state.friction_coef(4)      — эффективный коэффициент трения
%   tire_state.lateral_force(4)      — боковая сила Fy [N]
%   tire_state.longitudinal_force(4) — продольная сила Fx [N]
%   tire_state.tread_depth(4)        — глубина протектора [мм]
%   tire_state.combined_slip(4)      — суммарное скольжение [-]
%
% Sources:
%   [1] Pacejka H.B., "Tyre and Vehicle Dynamics", 3rd ed., Butterworth, 2012
%   [2] Farroni F. et al., "T.R.I.C.K. — Tire/Road Interaction Characterization
%       and Knowledge", Mechanical Systems and Signal Processing, 2019
%   [3] Calabrese F. et al., "Tyre thermal model for racing applications",
%       Vehicle System Dynamics, 2022
%   [4] Fevrier P., Fandard G., "Thermal and Mechanical Tyre Modelling for
%       Handling Simulation", ATZ Worldwide, 2006
%   [5] Allouis C. et al., "Measurement of thermal diffusivity of a racing
%       tyre compound", Measurement, 2006
%   [6] Гуськов В.В., Скойбеда А.Т., "Тракторы и автомобили", 2003
%   [7] Toyota Supra GT4 Manual, COM V1-40, 2022

v_vehicle = max(1.0, v);

%% ----------------------------------------------------------------
%%  ИНИЦИАЛИЗАЦИЯ
%% ----------------------------------------------------------------
if isempty(tire_state_prev)
    tire_state_prev = init_tire_state(P);
end
tire_state = tire_state_prev;

%% Распределение давления по осям: [FL, FR, RL, RR]
p_cold = [P.tires.pressure_front_cold, P.tires.pressure_front_cold, ...
          P.tires.pressure_rear_cold,  P.tires.pressure_rear_cold];
p_ref  = P.tires.pressure_ref;

%% ================================================================
%%  ОСНОВНОЙ ЦИКЛ: 4 КОЛЕСА
%% ================================================================
for i = 1:4

    T_prev  = tire_state_prev.temperature(i);
    tread   = tire_state_prev.tread_depth(i);
    Fz      = max(0, wheel_loads(i));
    alpha   = slip_angles(i);
    kappa   = slip_ratios(i);

    %% ----------------------------------------------------------
    %%  БЛОК 1: ГОРЯЧЕЕ ДАВЛЕНИЕ
    %% ----------------------------------------------------------
    % Закон идеального газа (изохорный процесс):
    %   p_hot / p_cold = T_hot / T_cold  (T в Кельвинах)
    %
    % Источник: [Гуськов, 2003]; [Fevrier, 2006]
    % Альтернатива: модель с учётом деформации оболочки (Farroni [2])
    %
    T_cold_K = (P.weather.air_temperature + 20) + 273.15; % холодное ≈ T_amb + 20°C
    T_hot_K  = T_prev + 273.15;
    p_hot_i  = p_cold(i) * (T_hot_K / T_cold_K);

    tire_state.pressure_hot(i) = p_hot_i;

    %% ----------------------------------------------------------
    %%  БЛОК 2: ПЛОЩАДЬ ПЯТНА КОНТАКТА
    %% ----------------------------------------------------------
    % Модель эллиптического пятна контакта:
    %   A_contact = Fz / (p_hot * 1e5 * k_defl)
    %
    % Физика: шина деформируется под нагрузкой Fz,
    %         площадь пятна обратно пропорциональна давлению
    %
    % Источник: Pacejka [1], гл. 1; Farroni [2]
    % Альтернатива: FEA-модель оболочки шины (Abaqus, Ansys)
    %
    p_Pa = max(1.5, p_hot_i) * 1e5;  % бар → Па
    A_contact = Fz / (p_Pa * P.tires.k_deflection);
    A_contact = max(0.005, min(0.035, A_contact));  % ограничение 50–350 см²

    tire_state.contact_area(i) = A_contact;

    %% ----------------------------------------------------------
    %%  БЛОК 3: КОЭФФИЦИЕНТ ТРЕНИЯ (температура + давление + износ + нагрузка)
    %% ----------------------------------------------------------
    mu_eff = compute_mu(P, T_prev, tread, Fz, p_hot_i, p_ref);

    tire_state.friction_coef(i) = mu_eff;

    %% ----------------------------------------------------------
    %%  БЛОК 4: PACEJKA MAGIC FORMULA (Combined Slip)
    %% ----------------------------------------------------------
    % Коэффициенты Pacejka с поправкой на давление:
    %   B(p) = B0 * (p/p_ref)^k_B
    %
    % Физика: при большем давлении шина жёстче → угол увода меньше
    %         при котором достигается пик боковой силы
    %
    % Источник: Pacejka [1], гл. 4; Fevrier & Fandard [4]
    % Альтернатива: MF-Tyre 6.1 с явной зависимостью от давления (TNO)
    %
    k_B = P.tires.pacejka.k_B_pressure;
    k_D = P.tires.pacejka.k_D_pressure;
    p_ratio = p_hot_i / p_ref;

    pac = P.tires.pacejka;
    pac.B_lat  = pac.B_lat  * p_ratio^k_B;
    pac.B_long = pac.B_long * p_ratio^k_B;
    pac.D_lat  = pac.D_lat  * p_ratio^k_D;   % пик слегка меняется с давлением
    pac.D_long = pac.D_long * p_ratio^k_D;

    % Чистые силы (pure slip)
    Fy0 = pacejka_lateral(pac, Fz, alpha, mu_eff);
    Fx0 = pacejka_longitudinal(pac, Fz, kappa, mu_eff);

    % Combined Slip (эллипс трения):
    %   sqrt((Fx/Fx_peak)² + (Fy/Fy_peak)²) ≤ 1
    %
    % Метод весовых коэффициентов (Pacejka [1], гл. 4.3.2):
    %   sx = kappa,  sy = tan(alpha)
    %   s_total = sqrt(sx² + sy²)
    %   wx = |sx|/s_total,  wy = |sy|/s_total
    %   Fx_comb = Fx0 * (1 - wy * λ)
    %   Fy_comb = Fy0 * (1 - wx * λ)   λ = 0.6 (эмпирически)
    %
    % Альтернатива: полная MF-Combined Slip с Gxa, Gyk (Pacejka [1], гл. 4.3)
    %
    Fz_safe = max(Fz, 1.0);
    sx = kappa;
    sy = tan(alpha);
    s_total = sqrt(sx^2 + sy^2 + 1e-12);
    wx = abs(sx) / s_total;
    wy = abs(sy) / s_total;

    Fx_peak = pac.D_long * Fz_safe;
    Fy_peak = pac.D_lat  * Fz_safe;

    lambda = 0.6;
    Fx_comb = Fx0 * (1 - wy * lambda);
    Fy_comb = Fy0 * (1 - wx * lambda);

    % Ограничение эллипсом трения
    F_norm = sqrt((Fx_comb/max(Fx_peak,1))^2 + (Fy_comb/max(Fy_peak,1))^2);
    if F_norm > 1.0
        Fx_comb = Fx_comb / F_norm;
        Fy_comb = Fy_comb / F_norm;
    end

    tire_state.lateral_force(i)      = Fy_comb;
    tire_state.longitudinal_force(i) = Fx_comb;
    tire_state.combined_slip(i)      = s_total;
    tire_state.load(i)               = Fz;
    tire_state.slip_angle(i)         = alpha;
    tire_state.slip_ratio(i)         = kappa;

    %% ----------------------------------------------------------
    %%  БЛОК 5: ТЕРМОДИНАМИКА ШИНЫ
    %% ----------------------------------------------------------
    % Уравнение теплового баланса (1-узловая модель):
    %   m_t * c_t * dT/dt = P_gen - P_cool
    %
    % ГЕНЕРАЦИЯ ТЕПЛА:
    %   P_slip_long = k_hx * |Fx| * |κ| * v     (продольное скольжение)
    %   P_slip_lat  = k_hl * |Fy| * |tan(α)| * v (боковое скольжение)
    %   P_roll      = Crr_heat * Fz * v           (сопротивление качению)
    %
    % Источник: Farroni [2]; Calabrese [3]; Allouis [5]
    % Альтернатива: 3-узловая модель (belt + carcass + rim) [Farroni, 2019]
    %
    thermal = P.tires.thermal;

    v_slip_long = abs(kappa) * v_vehicle;
    v_slip_lat  = abs(tan(alpha)) * v_vehicle;

    P_long    = thermal.k_heat_long * abs(Fx_comb) * v_slip_long;
    P_lat     = thermal.k_heat_lat  * abs(Fy_comb) * v_slip_lat;
    P_rolling = thermal.Crr_heat * Fz * v_vehicle;
    P_gen     = P_long + P_lat + P_rolling;

    % ОХЛАЖДЕНИЕ:
    %   P_cool = (k_base + k_vel * v) * A_eff * (T - T_amb)
    %
    % Влияние давления на охлаждение:
    %   При меньшем давлении → больше пятно контакта → лучше теплоотдача в асфальт
    %   k_cool_eff = k_cool * (p/p_ref)^k_cool_p
    %   k_cool_p < 0 → меньше давление = лучше охлаждение
    %
    % Источник: Calabrese [3]; Farroni [2]
    %
    k_cool_p   = thermal.k_cool_pressure;  % <0
    k_cool_eff = (thermal.k_cool_base + thermal.k_cool_vel * v_vehicle) ...
                 * thermal.surface_area ...
                 * (p_hot_i / p_ref)^k_cool_p;

    P_cool = k_cool_eff * max(0, T_prev - thermal.T_ambient);

    % dT/dt
    heat_cap = thermal.mass * thermal.heat_capacity;
    dT_dt    = (P_gen - P_cool) / heat_cap;

    T_new = T_prev + dT_dt * dt;
    T_new = max(thermal.T_ambient, min(thermal.T_critical + 10, T_new));

    tire_state.temperature(i) = T_new;

    %% ----------------------------------------------------------
    %%  БЛОК 6: ИЗНОС ШИНЫ
    %% ----------------------------------------------------------
    % Скорость износа (Archard's law адаптация):
    %   d(tread)/dt = k_base * Fz * f_temp * f_slip * f_pressure
    %
    % Влияние давления на износ:
    %   Меньше давление → больше пятно → меньше удельное давление → меньше износ
    %   (но больше деформация → больше гистерезис)
    %   f_pressure = (p/p_ref)^0.3
    %
    % Источник: Farroni [2]; Calabrese [3]
    %
    wear_p = P.tires.wear;

    f_temp_wear = 1 + wear_p.k_wear_temp * max(0, T_new - thermal.T_optimal);
    f_slip_wear = 1 + wear_p.k_wear_slip * s_total;
    f_pres_wear = (p_hot_i / p_ref)^0.30;

    wear_rate = wear_p.k_wear_base * Fz * f_temp_wear * f_slip_wear * f_pres_wear;
    tread_new = tread - wear_rate * dt * 1000;  % мм
    tread_new = max(0, tread_new);

    tire_state.tread_depth(i) = tread_new;

end % for i = 1:4

end % main function


%% ================================================================
%%  ВСПОМОГАТЕЛЬНЫЕ ФУНКЦИИ
%% ================================================================

function ts = init_tire_state(P)
% Инициализация состояния шин
T_init = P.tires.thermal.T_initial;
ts.temperature        = ones(1,4) * T_init;
ts.pressure_hot       = [P.tires.pressure_front_cold, P.tires.pressure_front_cold, ...
                          P.tires.pressure_rear_cold,  P.tires.pressure_rear_cold];
ts.contact_area       = ones(1,4) * 0.020;  % м² начальное
ts.tread_depth        = ones(1,4) * P.tires.wear.initial_tread;
ts.friction_coef      = ones(1,4) * P.tires.mu_base;
ts.lateral_force      = zeros(1,4);
ts.longitudinal_force = zeros(1,4);
ts.load               = zeros(1,4);
ts.slip_angle         = zeros(1,4);
ts.slip_ratio         = zeros(1,4);
ts.combined_slip      = zeros(1,4);
end


function mu = compute_mu(P, T, tread, Fz, p_hot, p_ref)
% COMPUTE_MU  Эффективный коэффициент трения
%
% mu = mu_base * f_temp * f_wear * f_load * f_pressure
%
% f_temp:     Гауссова кривая с пиком при T_opt
%             При T < T_opt: линейный рост от 0.65 до 1.0
%             При T > T_opt: Гауссово убывание
%
% f_wear:     Линейное снижение при износе ниже критического
%
% f_load:     Нелинейность Фикенчера (Pacejka [1], гл. 4):
%             f_load = 1 - k_load * (Fz/Fz_nom - 1)
%             Физика: при перегрузке шина "расплющивается",
%             удельное сцепление снижается
%
% f_pressure: Влияние давления на пиковое сцепление:
%             f_p = 1 - k_p * (p/p_ref - 1)^2
%             Оптимальное давление = p_ref (при котором калиброван Pacejka)
%             Отклонение в любую сторону снижает сцепление
%
% Источник: Pacejka [1]; Farroni [2]; Fevrier & Fandard [4]
% Альтернатива: таблица mu(T, p, Fz) из измерений на плоском стенде

mu_base = P.tires.mu_base;
thermal = P.tires.thermal;

% --- Температурный фактор ---
T_amb  = thermal.T_ambient;
T_opt  = thermal.T_optimal;
T_crit = thermal.T_critical;

if T <= T_opt
    f_temp = 0.65 + 0.35 * max(0, (T - T_amb)) / max(1, (T_opt - T_amb));
    f_temp = max(0.65, min(1.0, f_temp));
else
    sigma  = (T_crit - T_opt) / 2.0;
    f_temp = exp(-0.5 * ((T - T_opt) / sigma)^2);
    f_temp = max(0.50, f_temp);
end

% --- Фактор износа ---
t_init = P.tires.wear.initial_tread;
t_crit = P.tires.wear.critical_tread;

if tread >= t_crit
    f_wear = 0.95 + 0.05 * (tread - t_crit) / max(1e-3, t_init - t_crit);
    f_wear = min(1.0, f_wear);
else
    f_wear = 0.6 * tread / max(1e-3, t_crit);
    f_wear = max(0.40, f_wear);
end

% --- Нагрузочная нелинейность (Фикенчер) ---
Fz_nom  = P.vehicle.mass * 9.81 / 4;
lr      = Fz / max(Fz_nom, 1.0);
f_load  = 1.0 - 0.12 * (lr - 1.0);
f_load  = max(0.72, min(1.10, f_load));

% --- Фактор давления ---
% f_p = 1 - k_p * (p/p_ref - 1)^2
% k_p = 0.15: при отклонении ±0.3 bar (14%) → снижение mu на ~0.6%
% Источник: Fevrier & Fandard [4]; Farroni [2]
k_p   = 0.15;
f_pres = 1.0 - k_p * (p_hot / p_ref - 1.0)^2;
f_pres = max(0.85, min(1.05, f_pres));

mu = mu_base * f_temp * f_wear * f_load * f_pres;
end


function Fy = pacejka_lateral(pac, Fz, alpha, mu)
% PACEJKA MAGIC FORMULA — Боковая сила (Pure Lateral)
%
% Fy = D * sin(C * atan(B*α - E*(B*α - atan(B*α))))
%
% Параметры:
%   B — stiffness factor (наклон в нуле)
%   C — shape factor (форма кривой)
%   D = mu * Fz — peak factor (максимальная сила)
%   E — curvature factor (форма у пика)
%
% Источник: Pacejka [1], уравнение 4.E1
% Альтернатива: линеаризованная модель Fy = Cα * α (только малые углы)
%               Dugoff-модель (менее точная, аналитическая)
%               Fiala-модель (физическая, но менее точная при больших скольжениях)

B = pac.B_lat;
C = pac.C_lat;
D = mu * max(Fz, 1.0);
E = pac.E_lat;
alpha_deg = alpha * 180 / pi;

Fy = D * sin(C * atan(B*alpha_deg - E*(B*alpha_deg - atan(B*alpha_deg))));
end


function Fx = pacejka_longitudinal(pac, Fz, kappa, mu)
% PACEJKA MAGIC FORMULA — Продольная сила (Pure Longitudinal)
%
% Fx = D * sin(C * atan(B*κ - E*(B*κ - atan(B*κ))))
%
% κ — slip ratio = (V_wheel - V_vehicle) / V_vehicle
%     κ > 0: тяга (V_wheel > V_vehicle)
%     κ < 0: торможение (V_wheel < V_vehicle)
%
% Источник: Pacejka [1], уравнение 4.E2
% Альтернатива: модель Бургера (Burgers) — физическая модель резины
%               модель Дальберга — для торможения

B = pac.B_long;
C = pac.C_long;
D = mu * max(Fz, 1.0);
E = pac.E_long;
kappa_pct = kappa * 100;  % в процентах (как в оригинале Pacejka)

Fx = D * sin(C * atan(B*kappa_pct - E*(B*kappa_pct - atan(B*kappa_pct))));
end
