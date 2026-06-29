%% MAIN_RUN_TRANSIENT  Entry point for fully transient Minimum Lap Time Simulator
%
% ╔══════════════════════════════════════════════════════════════════════════╗
% ║  VEGA SIMULATOR — FULLY TRANSIENT MLTS                                  ║
% ║  18-DOF Vehicle + First-Order Tire Relaxation + Time-Domain OCP         ║
% ║  Solver: CasADi + IPOPT (Radau IIA Direct Collocation)                 ║
% ╠══════════════════════════════════════════════════════════════════════════╣
% ║  Vehicle: Toyota Supra GT4                                              ║
% ║  Tires:   Yokohama ADVAN A005 280/680R18                               ║
% ║  Track:   Moscow Raceway (4070 m)                                       ║
% ╚══════════════════════════════════════════════════════════════════════════╝
%
% ARCHITECTURE COMPARISON:
%   ┌─────────────────────────────────────────────────────────────────────┐
%   │  PREVIOUS (QSS Hybrid):                                            │
%   │    Forward-backward sweep (spatial domain) → RK4 6-DOF validation  │
%   │    Tire forces: INSTANTANEOUS (no lag)                             │
%   │    Chassis: 6-DOF (heave, roll, pitch)                            │
%   │    No unsprung mass dynamics                                       │
%   │    No wheel spin dynamics                                          │
%   ├─────────────────────────────────────────────────────────────────────┤
%   │  CURRENT (Fully Transient):                                        │
%   │    OCP in TIME domain (min T_final, direct collocation)            │
%   │    Tire forces: DYNAMIC (first-order relaxation length ODE)        │
%   │    Chassis: 6-DOF (u, v, r + heave, roll, pitch)                  │
%   │    Unsprung mass: 4 DOF (wheel vertical hop, 10-15 Hz)            │
%   │    Wheel spin: 4 DOF (omega_i with torque balance)                │
%   │    Total: 14 mechanical DOF + 8 tire relaxation states            │
%   │    Track: curvilinear coordinates (s, n, xi) in time domain       │
%   └─────────────────────────────────────────────────────────────────────┘
%
% USAGE:
%   >> MAIN_RUN_TRANSIENT
%
% PREREQUISITES:
%   - CasADi for MATLAB (https://web.casadi.org/)
%   - IPOPT solver (bundled with CasADi)
%   - Track data file (CSV with s, x, y, curvature, grade, width)
%
% OUTPUT:
%   - Optimal lap time [s]
%   - Speed profile v(s)
%   - Optimal trajectory n(s)
%   - Tire force transients Fx(t), Fy(t)
%   - Wheel dynamics omega(t), kappa(t), alpha(t)
%   - Chassis motion: roll(t), pitch(t), heave(t)
%   - g-g diagram with transient effects
%
% References:
%   [1] Lot R., Dal Bianco N., "The significance of high-order dynamics
%       in lap time simulations", Vehicle System Dynamics, 2015
%   [2] Veneri M., "Minimum-lap-time of race vehicles", PhD Thesis, 2023
%   [3] Bartali L. et al., "Consensus-based ADMM for MLTP",
%       Multibody System Dynamics, 2023
%   [4] Massaro M., Limebeer D.J.N., "Minimum-lap-time optimisation
%       and simulation", Vehicle System Dynamics, 2021
%   [5] Pacejka H.B., "Tyre and Vehicle Dynamics", 3rd ed., 2012
%   [6] Yu H., Cheli F., "Optimal Design and Control of 4-IWD EVs
%       based on a 14-DOF Model", 2022

clear; clc; close all;

fprintf('╔══════════════════════════════════════════════════════════════╗\n');
fprintf('║     VEGA SIMULATOR — FULLY TRANSIENT MLTS (18-DOF + RL)     ║\n');
fprintf('╚══════════════════════════════════════════════════════════════╝\n');
fprintf('  Date: %s\n\n', datestr(now));

%% ================================================================
%%  STEP 1: LOAD PARAMETERS
%% ================================================================
fprintf('Step 1/4: Loading transient parameters...\n');
P = transient_params();

%% ================================================================
%%  STEP 2: BUILD TRACK
%% ================================================================
fprintf('\nStep 2/4: Building track data...\n');

% Load track from the existing track_builder or CSV file
% For compatibility with the existing Vega-Simulator pipeline:
addpath('../');         % add root for track_builder access
addpath('../Tracks');   % track data files

% If track_builder is available, use it:
if exist('track_builder', 'file')
    P_input = input_params();
    track = track_builder(P_input);
else
    % Fallback: generate a simple oval/circuit for testing
    fprintf('  [WARNING] track_builder not found. Using synthetic track.\n');
    track = generate_test_track(P);
end

% Normalize the track struct: track_builder returns the lap length as
% track.length, but the transient solver expects track.s_total.
if ~isfield(track, 's_total')
    if isfield(track, 'length')
        track.s_total = track.length;
    else
        track.s_total = track.s(end);
    end
end

fprintf('  Track: %s (%.0f m)\n', 'Moscow Raceway', track.s_total);
fprintf('  Max curvature: %.4f 1/m (R_min = %.0f m)\n', ...
    max(abs(track.curvature)), 1/max(abs(track.curvature)+1e-9));

%% ================================================================
%%  STEP 3: SOLVE OPTIMAL CONTROL PROBLEM
%% ================================================================
fprintf('\nStep 3/4: Solving transient OCP (this may take 2-5 minutes)...\n');
fprintf('  Solver: CasADi + IPOPT (Radau IIA, d=%d)\n', P.ocp.d);
fprintf('  States: %d | Controls: %d | Intervals: %d\n', 32, 5, P.ocp.N);

tic;
[sol, info] = transient_ocp_solver(P, track);
total_time = toc;

fprintf('\n  ╔═══════════════════════════════════════╗\n');
fprintf('  ║  RESULT: Lap Time = %.3f s           ║\n', sol.lap_time);
fprintf('  ║  Solver: %s                ║\n', info.status);
fprintf('  ║  Wall time: %.1f s                   ║\n', total_time);
fprintf('  ╚═══════════════════════════════════════╝\n');

%% ================================================================
%%  STEP 4: POST-PROCESSING AND VISUALIZATION
%% ================================================================
fprintf('\nStep 4/4: Post-processing results...\n');

if info.converged
    plot_transient_results(sol, P, track);
    save_results(sol, info, P);
else
    fprintf('  [WARNING] Solver did not converge. Check constraints.\n');
    fprintf('  Try: reduce N, relax bounds, or improve initial guess.\n');
end

fprintf('\n═══════════════════════════════════════════════════════════\n');
fprintf('  TRANSIENT MLTS COMPLETE\n');
fprintf('═══════════════════════════════════════════════════════════\n\n');


%% ================================================================
%%  LOCAL FUNCTIONS
%% ================================================================

function track = generate_test_track(P)
% Generate a synthetic test track for development/testing
% Simple circuit with straights and corners

s_total = 4070;  % Moscow Raceway length
n_pts = 500;
track.s = linspace(0, s_total, n_pts)';
track.s_total = s_total;

% Synthetic curvature profile (approximate Moscow Raceway features)
track.curvature = zeros(n_pts, 1);

% Turn 1 (tight right): s = 200-400 m
idx = track.s >= 200 & track.s <= 400;
track.curvature(idx) = 0.008 * sin(pi*(track.s(idx)-200)/200);

% Turn 2-3 (chicane): s = 600-900 m
idx = track.s >= 600 & track.s <= 900;
track.curvature(idx) = 0.012 * sin(2*pi*(track.s(idx)-600)/300);

% Turn 4 (fast left): s = 1200-1500 m
idx = track.s >= 1200 & track.s <= 1500;
track.curvature(idx) = -0.005 * sin(pi*(track.s(idx)-1200)/300);

% Turn 5-6 (technical): s = 2000-2500 m
idx = track.s >= 2000 & track.s <= 2500;
track.curvature(idx) = 0.010 * sin(3*pi*(track.s(idx)-2000)/500);

% Turn 7 (hairpin): s = 3000-3300 m
idx = track.s >= 3000 & track.s <= 3300;
track.curvature(idx) = 0.015 * sin(pi*(track.s(idx)-3000)/300);

% Turn 8 (fast right): s = 3600-3900 m
idx = track.s >= 3600 & track.s <= 3900;
track.curvature(idx) = 0.006 * sin(pi*(track.s(idx)-3600)/300);

% Grade (mostly flat with minor elevation)
track.grade = 0.005 * sin(2*pi*track.s/s_total);

% Width
track.width = 12 * ones(n_pts, 1);

fprintf('  Synthetic track generated: %d points, %.0f m\n', n_pts, s_total);
end


function plot_transient_results(sol, P, track)
% Comprehensive visualization of transient MLTS results

figure('Position', [50, 50, 1600, 1000], 'Name', 'Transient MLTS Results');

t = sol.t;
s = sol.X(1,:);
N_plot = length(t);

%% Speed profile
subplot(4,3,1);
plot(s, sol.X(4,:)*3.6, 'b-', 'LineWidth', 1.5);
xlabel('s [m]'); ylabel('v [km/h]');
title('Speed Profile (Transient OCP)'); grid on;

%% Optimal trajectory (lateral offset)
subplot(4,3,2);
plot(s, sol.X(2,:), 'r-', 'LineWidth', 1.5); hold on;
plot([s(1) s(end)], [P.track.n_max P.track.n_max], 'k--');
plot([s(1) s(end)], [-P.track.n_max -P.track.n_max], 'k--');
xlabel('s [m]'); ylabel('n [m]');
title('Lateral Offset (Racing Line)'); grid on;
legend('n(s)', 'Track edge');

%% g-g Diagram
subplot(4,3,3);
% Body-frame longitudinal accel from tyre forces is du/dt - r*v (the r*v
% term is the centripetal coupling, not real acceleration along x).
du_dt = diff(sol.X(4,:)) ./ diff(t);
ax_g = (du_dt - sol.X(6,1:end-1) .* sol.X(5,1:end-1)) / 9.81;
ay_g = sol.X(4,1:end-1) .* sol.X(6,1:end-1) / 9.81;
plot(ay_g, ax_g, 'b.', 'MarkerSize', 2);
xlabel('a_y [g]'); ylabel('a_x [g]');
title('g-g Diagram (Transient)'); grid on; axis equal;

%% Steering angle
subplot(4,3,4);
plot(t(1:end-1), sol.U(1,:)*180/pi, 'g-', 'LineWidth', 1.2);
xlabel('t [s]'); ylabel('\delta [deg]');
title('Steering Angle'); grid on;

%% Wheel torques
subplot(4,3,5);
plot(t(1:end-1), sol.U(4,:), 'r-', t(1:end-1), sol.U(5,:), 'b-', 'LineWidth', 1.2);
hold on;
plot(t(1:end-1), sol.U(2,:), 'r--', t(1:end-1), sol.U(3,:), 'b--', 'LineWidth', 0.8);
xlabel('t [s]'); ylabel('Torque [N\cdotm]');
title('Wheel Torques'); grid on;
legend('RL','RR','FL','FR');

%% Roll and Pitch
subplot(4,3,6);
plot(t, sol.X(9,:)*180/pi, 'b-', t, sol.X(11,:)*180/pi, 'r-', 'LineWidth', 1.5);
xlabel('t [s]'); ylabel('Angle [deg]');
title('Roll & Pitch (Chassis)'); grid on;
legend('\phi (roll)', '\theta (pitch)');

%% Wheel spin rates
subplot(4,3,7);
plot(t, sol.X(21,:), 'b-', t, sol.X(22,:), 'r-', ...
     t, sol.X(23,:), 'b--', t, sol.X(24,:), 'r--', 'LineWidth', 1.2);
xlabel('t [s]'); ylabel('\omega [rad/s]');
title('Wheel Angular Velocities'); grid on;
legend('FL','FR','RL','RR');

%% Transient vs steady-state slip angle (front left example)
subplot(4,3,8);
plot(t, sol.X(29,:)*180/pi, 'b-', 'LineWidth', 1.5);
xlabel('t [s]'); ylabel('\alpha_t [deg]');
title('Transient Slip Angle (FL) — Relaxation Effect'); grid on;

%% Transient slip ratio (rear wheels)
subplot(4,3,9);
plot(t, sol.X(27,:), 'b-', t, sol.X(28,:), 'r-', 'LineWidth', 1.5);
xlabel('t [s]'); ylabel('\kappa_t [-]');
title('Transient Slip Ratio (RL, RR)'); grid on;
legend('RL','RR');

%% Wheel vertical motion (wheel hop)
subplot(4,3,10);
plot(t, sol.X(13,:)*1000, 'b-', t, sol.X(14,:)*1000, 'r-', ...
     t, sol.X(15,:)*1000, 'b--', t, sol.X(16,:)*1000, 'r--', 'LineWidth', 1.2);
xlabel('t [s]'); ylabel('z_w [mm]');
title('Wheel Vertical Motion (Hop)'); grid on;
legend('FL','FR','RL','RR');

%% Yaw rate
subplot(4,3,11);
plot(t, sol.X(6,:)*180/pi, 'm-', 'LineWidth', 1.5);
xlabel('t [s]'); ylabel('r [deg/s]');
title('Yaw Rate'); grid on;

%% Heading deviation
subplot(4,3,12);
plot(t, sol.X(3,:)*180/pi, 'k-', 'LineWidth', 1.5);
xlabel('t [s]'); ylabel('\xi [deg]');
title('Heading Deviation from Track'); grid on;

% Super title
sgtitle(sprintf('Toyota Supra GT4 — Transient MLTS | Lap: %.3f s | 18-DOF + Relaxation', ...
    sol.lap_time), 'FontSize', 12, 'FontWeight', 'bold');

% Save figure into a local results folder (created if missing)
out_dir = fullfile(pwd, 'results');
if ~exist(out_dir, 'dir'); mkdir(out_dir); end
print('-dpng', '-r150', fullfile(out_dir, 'transient_mlts_results.png'));
fprintf('  Plot saved: %s\n', fullfile(out_dir, 'transient_mlts_results.png'));
end


function save_results(sol, info, P)
% Save results to .mat file for later analysis
results.sol  = sol;
results.info = info;
results.params = P;
results.timestamp = datestr(now);
results.description = '18-DOF Transient MLTS with first-order tire relaxation';

out_dir = fullfile(pwd, 'results');
if ~exist(out_dir, 'dir'); mkdir(out_dir); end
save(fullfile(out_dir, 'transient_results.mat'), 'results');
fprintf('  Results saved: %s\n', fullfile(out_dir, 'transient_results.mat'));
end
