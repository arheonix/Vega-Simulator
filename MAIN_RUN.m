%% MAIN_RUN.m — main script for time simulation
%
% ╔══════════════════════════════════════════════════════════════════╗
% ║  Project structure:                                             ║
% ║   input_params.m   → all input parameters                     ║
% ║   suspension_model.m → suspension  + 6-DOF нагрузки   ║
% ║   tire_model.m     → Pacejka + термодинамика + давление        ║
% ║   track_builder.m  → построение трассы                         ║
% ║   simulator.m      → MLTS + RK4 интеграция                     ║
% ╚══════════════════════════════════════════════════════════════════╝
%
% ИСПОЛЬЗОВАНИЕ:
%   1. Откройте input_params.m и настройте параметры
%   2. Запустите этот скрипт: >> MAIN_RUN
%
% ПРИМЕР ПАРАМЕТРИЧЕСКОГО ИССЛЕДОВАНИЯ:
%   >> results = run_pressure_sweep(1.8, 2.4, 5);  % давление от 1.8 до 2.4 бар

clear; clc;
fprintf('╔══════════════════════════════════════════════╗\n');
fprintf('║          Prolaps — Lap Time Simulator        ║\n');
fprintf('╚══════════════════════════════════════════════╝\n\n');

addpath('C:\Users\vasil\Desktop\Scoof\Casadi')
import casadi.*
%% ── ШАГ 1: ЗАГРУЗКА ПАРАМЕТРОВ ──────────────────────────────────
P = input_params();
P = yokohama_advan(P);
P = supra_gt4_params(P);

%% ── ШАГ 2: ПОСТРОЕНИЕ ТРАССЫ ─────────────────────────────────────
track = track_builder(P);

%% ── ШАГ 2: ПОСТРОЕНИЕ ТРАССЫ ─────────────────────────────────────
%traj = trajectory_optimizer(track, P);

%% ── ШАГ 3: ЗАПУСК СИМУЛЯЦИИ ──────────────────────────────────────
results = simulator(P, track);

%% ── ШАГ 4: СОХРАНЕНИЕ РЕЗУЛЬТАТОВ ───────────────────────────────
if P.simulation.save_results
    save('/home/sandbox/simulation_results.mat', 'results', 'P', 'track');
    fprintf('Results saved to simulation_results.mat\n');
end

fprintf('\n[DONE] Simulation complete.\n');

%% ════════════════════════════════════════════════════════════════
%%  ПАРАМЕТРИЧЕСКОЕ ИССЛЕДОВАНИЕ: ВЛИЯНИЕ ДАВЛЕНИЯ В ШИНАХ
%% ════════════════════════════════════════════════════════════════

pressures = 1.8 : 0.1 : 2.4;  % бар
lap_times = zeros(size(pressures));
T_tire    = zeros(size(pressures));
for k = 1:length(pressures)
    P_k = input_params();
    P_k.tires.pressure_front_cold = pressures(k);
    P_k.tires.pressure_rear_cold  = pressures(k) - 0.05;
    P_k.simulation.plot = false;
    P_k.simulation.verbose = false;
    track_k = track_builder(P_k);
    res_k = simulator(P_k, track_k);
    lap_times(k) = res_k.lap_time;
    T_tire(k) = res_k.summary.T_tire_avg;
    fprintf('p=%.2f bar  ->  lap=%.3f s  T=%.1f°C\n', ...
       pressures(k), lap_times(k), T_tire(k));
end

figure;
yyaxis left;  plot(pressures, lap_times, 'b-o', 'LineWidth', 2);
ylabel('Lap Time [s]');
yyaxis right; plot(pressures, T_tire, 'r-s', 'LineWidth', 2);
ylabel('Avg Tire Temp [°C]');
xlabel('Tire Pressure [bar]');
title('Tire Pressure Sweep — Toyota Supra GT4 @ Moscow Raceway');
grid on; legend('Lap Time', 'Tire Temp');
