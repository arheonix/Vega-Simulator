function P = input_params()
% INPUT_PARAMS 
%
% ╔══════════════════════════════════════════════════════════╗
% ║  SINGLE POINT OF CONFIGURATION — edit only this file     ║
% ╚══════════════════════════════════════════════════════════╝
%
% Ouput is structure P with the following fields:
%   P.weather     — weather conditions
%   P.tires       — tire parametres
%   P.suspension  — suspension adjustment
%   P.aero        — aerodynamics
%   P.vehicle     — vehicle parametres
%   P.track       — track parametres
%   P.simulation  — numerical integration parameters

fprintf('\n╔════════════════════════════════╗\n');
fprintf('║           INPUT PARAMETERS       ║\n');
fprintf('╚══════════════════════════════════╝\n\n');

%% ================================================================
%%  1. WEATHER CONDITIONS
%% ================================================================
% Have influence on:
%   - air density → aerodynamic forces
%   - asphalt temperature → initial tire temperature
%   - friction coefficient (wet/dry track)
%   - tire pressure (ideal gas)

P.weather.air_temperature   = 25.0;   % °C 
P.weather.track_temperature = 35.0;   % °C 
P.weather.humidity          = 0.50;   % [-] — relative humidity (0..1)
P.weather.altitude          = 160.0;  % m 
P.weather.wind_speed        = 0.0;    % m/s
P.weather.track_condition   = 'dry';  % 'dry' | 'damp' | 'wet'

% Calculation of air density using Teten's formula 
% rho = p_dry / (R_dry * T) + p_vapor / (R_vapor * T)
% Simplified: rho = rho_SL * (1 - 2.2557e-5 * h)^5.2559 * (288.15 / (T+273.15))
T_K   = P.weather.air_temperature + 273.15;
h_alt = P.weather.altitude;
rho_SL = 1.225;  % kg/m³ — standard density at sea level
P.weather.air_density = rho_SL * (1 - 2.2557e-5 * h_alt)^5.2559 * (288.15 / T_K);

% grip multiplier
switch P.weather.track_condition
    case 'dry',  P.weather.grip_factor = 1.00;
    case 'damp', P.weather.grip_factor = 0.75;
    case 'wet',  P.weather.grip_factor = 0.55;
    otherwise,   P.weather.grip_factor = 1.00;
end

fprintf('  Weather:  T_air=%.0f°C  T_track=%.0f°C  rho=%.4f kg/m³  grip=%.2f\n', ...
    P.weather.air_temperature, P.weather.track_temperature, ...
    P.weather.air_density, P.weather.grip_factor);

%% ================================================================
%%  2. TRACK PARAMETERS
%% ================================================================
P.track.name              = 'Moscow Raceway';
P.track.file              = 'MoscowRaceway.csv';  % CSV с данными трассы
P.track.length_nominal    = 4070;  % m — номинальная длина круга

fprintf('  Track:    %s  (%.0f m)\n', P.track.name, P.track.length_nominal);

%% ================================================================
%%  3. SIMULATION PARAMETERS
%% ================================================================
P.simulation.dt              = 0.01;   % s  — шаг времени RK4
P.simulation.warmup_laps     = 1;      % [-] — количество прогревочных кругов
P.simulation.warmup_grip     = 0.70;   % [-] — коэффициент сцепления на прогреве
P.simulation.verbose         = true;   % [-] — подробный вывод
P.simulation.plot            = true;   % [-] — строить графики
P.simulation.save_results    = true;   % [-] — сохранять результаты

fprintf('\n  [OK] Input parameters loaded successfully.\n\n');

end
