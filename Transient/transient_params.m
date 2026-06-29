function P = transient_params()
% TRANSIENT_PARAMS  Complete parameter set for transient 18-DOF MLTS
%
% ╔══════════════════════════════════════════════════════════════════════╗
% ║  FULLY TRANSIENT MLTS — Parameter Definition                        ║
% ║  Vehicle: Toyota GR Supra GT4 | Tyres: Pirelli 305/660-18          ║
% ╚══════════════════════════════════════════════════════════════════════╝
%
% STATE VECTOR (nx = 32):
%   x = [s, n, xi, u, v, r, z_s, dz_s, phi, dphi, theta, dtheta,
%        z_w1, z_w2, z_w3, z_w4, dz_w1, dz_w2, dz_w3, dz_w4,
%        omega1, omega2, omega3, omega4,
%        kappa_t1, kappa_t2, kappa_t3, kappa_t4,
%        alpha_t1, alpha_t2, alpha_t3, alpha_t4]
%
% CONTROL VECTOR (nu = 5):
%   u_ctrl = [delta, T_1, T_2, T_3, T_4]
%
% References:
%   [1] Pacejka H.B., "Tyre and Vehicle Dynamics", 3rd ed., 2012
%   [2] Veneri M., "Minimum-lap-time of race vehicles", PhD Thesis, 2023
%   [3] Lot R., Dal Bianco N., "The significance of high-order dynamics
%       in lap time simulations", Vehicle System Dynamics, 2015
%   [4] Bartali L. et al., "Consensus-based ADMM for MLTP",
%       Multibody System Dynamics, 2023
%   [5] Massaro M., Limebeer D.J.N., "Minimum-lap-time optimisation
%       and simulation", Vehicle System Dynamics, 2021
%   [6] Toyota Supra GT4 Customer Racing Manual, COM V1-40, 2022

fprintf('\n╔══════════════════════════════════════════════╗\n');
fprintf('║  TRANSIENT PARAMS: 18-DOF + Tire Relaxation  ║\n');
fprintf('╚══════════════════════════════════════════════╝\n\n');

%% ================================================================
%%  1. CHASSIS (SPRUNG MASS) PARAMETERS
%% ================================================================
% Source: GR Supra GT4 Customer Operation Manual V1.40 [6], sec. 1.1 / 1.3
% Manual "Nominal car dimensions" table:
%   wheel base 2460 mm | track 1575 (F) / 1595 (R) mm | CG height 415 mm
%   min weight (SRO) 1360 kg | axle weight 708.5 (F) / 651.5 (R) kg
%   unsprung weight 52.7 (F) / 53.6 (R) kg PER AXLE
% Sprung mass = total - unsprung = 1360 - (52.7+53.6) = 1253.7 kg

P.chassis.mass         = 1253.7;   % [kg] sprung mass = 1360 total - 106.3 unsprung
P.chassis.wheelbase    = 2.460;    % [m] manual: wheel base 2460 mm
P.chassis.track_front  = 1.575;    % [m] manual: front track 1575 mm
P.chassis.track_rear   = 1.595;    % [m] manual: rear track 1595 mm
P.chassis.cg_height    = 0.415;    % [m] manual: CG height to ground 415 mm

% Longitudinal weight distribution from manual axle weights:
%   front fraction = 708.5 / 1360 = 0.521  (the car is FRONT-heavy)
% Front axle vertical load fraction = a/L with a = CG-to-REAR distance,
% so a = L*wdf (the larger lever) and b = L*(1-wdf) = CG-to-FRONT.
% NOTE: the previous code had a = L*(1-0.52), b = L*0.52, which encodes
% 48% front (rear-heavy) and contradicted both the manual and its own
% Fz_static term (which used 0.52 front) — this is now corrected.
P.chassis.weight_dist_front = 708.5 / 1360;          % [-] 0.521 front
P.chassis.a            = 2.460 * P.chassis.weight_dist_front;       % [m] CG to rear axle
P.chassis.b            = 2.460 * (1 - P.chassis.weight_dist_front); % [m] CG to front axle

% Moments of inertia (sprung mass only)
% NOTE: the manual does NOT specify the inertia tensor; these remain
% engineering estimates and were not changed during the manual cross-check.
P.chassis.Ixx          = 420;      % [kg*m^2] roll
P.chassis.Iyy          = 1750;     % [kg*m^2] pitch
P.chassis.Izz          = 1550;     % [kg*m^2] yaw
P.chassis.Ixz          = 80;       % [kg*m^2] product of inertia (roll-yaw coupling)

%% ================================================================
%%  2. UNSPRUNG MASS PARAMETERS (per wheel)
%% ================================================================
% Source: GR Supra GT4 Manual [6], sec. 1.1 — "unsprung weight" 52.7 kg (F)
% and 53.6 kg (R), given PER AXLE (same column format as axle weight, which
% sums to the 1360 kg total). Per-wheel value = half the axle figure.
%
% Unsprung mass includes: wheel + tire + hub + brake rotor + upright +
%                         lower portion of damper + half of driveshaft
%
% Physics: separate unsprung mass DOF captures wheel hop resonance
%          (10-15 Hz), which is critical for curb riding and sharp braking
%
% NOTE: the previous values (11.0 / 12.5 kg) were less than half the manual
% figures and badly under-represented the unsprung inertia.

P.unsprung.mass_front  = 52.7 / 2;   % [kg] per wheel = 26.35 (manual: 52.7 kg/axle)
P.unsprung.mass_rear   = 53.6 / 2;   % [kg] per wheel = 26.80 (manual: 53.6 kg/axle)

%% ================================================================
%%  3. WHEEL ROTATIONAL INERTIA
%% ================================================================
% Source: GR Supra GT4 Manual [6], sec. 1.3 — rim 11x18 (OZ),
% tyre PIRELLI 305/660-18 (front & rear, customer handover).
% (Inertia values are NOT in the manual — engineering estimates retained.)
%
% I_omega = I_wheel + I_tire
% I_wheel (18" forged alloy): ~1.2 kg*m^2
% I_tire (305/660-18 slick):  ~0.6 kg*m^2
%
% Physics: wheel spin dynamics I_w * domega/dt = T_drive - T_brake - Fx*R
%          captures slip ratio transient during braking

P.wheel.inertia_front  = 1.70;     % [kg*m^2] wheel + tire
P.wheel.inertia_rear   = 1.85;     % [kg*m^2] (rear slightly heavier due to diff)
P.wheel.radius         = 0.330;    % [m] rolling radius (Pirelli 305/660-18: 660 mm OD)

%% ================================================================
%%  4. TIRE RELAXATION LENGTH
%% ================================================================
% Source: Pacejka [1], Chapter 7; Veneri [2]; Massaro & Limebeer [5]
%
% First-order relaxation length model:
%   d(alpha_t)/dt = (V_x / sigma_lat) * (alpha_ss - alpha_t)
%   d(kappa_t)/dt = (V_x / sigma_long) * (kappa_ss - kappa_t)
%
% Where:
%   alpha_t  = transient slip angle (state)
%   alpha_ss = geometric (instantaneous) slip angle
%   kappa_t  = transient slip ratio (state)
%   kappa_ss = kinematic (instantaneous) slip ratio
%   sigma    = relaxation length [m]
%   V_x      = longitudinal wheel speed [m/s]
%
% Time constant: tau = sigma / V_x
% At V_x = 30 m/s: tau_lat  = 0.20/30 = 6.7 ms
%                   tau_long = 0.08/30 = 2.7 ms
%
% Typical values for racing slicks (280 section):
%   sigma_lat:  0.15 - 0.30 m  (lateral relaxation is larger)
%   sigma_long: 0.05 - 0.12 m  (longitudinal relaxation is shorter)
%
% Load dependency (Pacejka [1], eq. 7.27):
%   sigma_lat(Fz) = sigma_lat_0 + sigma_lat_1 * (Fz / Fz_nom)
%
% Note: at very low speed (V_x < V_min), clamp time constant to avoid
%       singularity: tau = max(sigma/V_x, sigma/V_min)

P.tire_relax.sigma_lat_front   = 0.20;   % [m] lateral relaxation length (front)
P.tire_relax.sigma_lat_rear    = 0.22;   % [m] (rear slightly larger: more compliance)
P.tire_relax.sigma_long_front  = 0.08;   % [m] longitudinal relaxation length (front)
P.tire_relax.sigma_long_rear   = 0.09;   % [m]

% Load-dependent correction (sigma = sigma_0 * (Fz/Fz_nom)^k_sigma)
P.tire_relax.k_sigma_load      = 0.30;   % [-] exponent for load sensitivity
P.tire_relax.Fz_nom            = 1360*9.81/4;  % [N] nominal wheel load (manual total 1360 kg)

% Minimum speed for relaxation (avoids division by zero)
P.tire_relax.V_min             = 3.0;    % [m/s]

%% ================================================================
%%  5. SUSPENSION STIFFNESS AND DAMPING
%% ================================================================
% Source: supra_gt4_params.m; Toyota Manual [6]
%
% Spring-damper force at each corner:
%   F_susp_i = K_s * (z_s_i - z_w_i - l_0) + C_s * (dz_s_i - dz_w_i)
%
% where z_s_i is sprung mass displacement at corner i (from heave/roll/pitch)

P.susp.K_spring_front  = 80000;    % [N/m] spring rate per wheel
P.susp.K_spring_rear   = 75000;    % [N/m]
P.susp.C_damp_front    = 3750;     % [N*s/m] damping coefficient (15 clicks)
P.susp.C_damp_rear     = 3750;     % [N*s/m]

% Anti-roll bar (torsional stiffness)
P.susp.K_arb_front     = 50000;    % [N/m] effective ARB rate at wheel
P.susp.K_arb_rear      = 50000;    % [N/m]

% Bump stop
P.susp.bump_stop_gap   = 0.020;    % [m] gap before contact
P.susp.bump_stop_rate  = 300000;   % [N/m] bump stop stiffness

% Tire vertical stiffness (acts as spring between unsprung mass and road)
P.susp.K_tire_front    = 220000;   % [N/m] radial stiffness (racing slick)
P.susp.K_tire_rear     = 220000;   % [N/m]
P.susp.C_tire          = 200;      % [N*s/m] tire vertical damping (small)

% Static ride height (free length - static deflection)
P.susp.ride_height_front = 0.070;  % [m]
P.susp.ride_height_rear  = 0.075;  % [m]

%% ================================================================
%%  6. PACEJKA TIRE MODEL COEFFICIENTS
%% ================================================================
% Tyre: Pirelli 305/660-18 (GR Supra GT4 control tyre, manual sec. 1.3).
% NOTE: the manual does not publish Magic Formula coefficients; the values
% below are an engineering characterization, not from the manual.
% Pacejka Magic Formula: F = D*sin(C*atan(B*x - E*(B*x - atan(B*x))))
%
% Note: in transient model, slip inputs are the FILTERED (transient) values
%       alpha_t and kappa_t from the relaxation length ODE, NOT the
%       instantaneous geometric values.

% Lateral (pure slip)
P.pacejka.B_lat   = 0.12;    % [-] stiffness factor
P.pacejka.C_lat   = 1.40;    % [-] shape factor
P.pacejka.D_lat   = 1.55;    % [-] peak factor (mu_peak)
P.pacejka.E_lat   = -0.58;   % [-] curvature factor

% Longitudinal (pure slip)
P.pacejka.B_long  = 0.18;    % [-] stiffness factor
P.pacejka.C_long  = 1.65;    % [-] shape factor
P.pacejka.D_long  = 1.58;    % [-] peak factor
P.pacejka.E_long  = -0.65;   % [-] curvature factor

% Combined slip weighting
P.pacejka.lambda_combined = 0.60;  % [-] interaction weight

% Pressure sensitivity
P.pacejka.k_B_pressure = 0.30;    % [-] B scaling with pressure
P.pacejka.k_D_pressure = -0.10;   % [-] D scaling with pressure
P.pacejka.p_ref        = 2.10;    % [bar] reference pressure

%% ================================================================
%%  7. AERODYNAMICS
%% ================================================================
% Reference (frontal) area from manual sec. 1.1: "car frontal area 1.625 m^2".
% Cd / Cl are NOT given by the manual (front splitter + adjustable rear wing)
% and remain engineering estimates. IMPORTANT: Cd and Cl must be referenced
% to this same 1.625 m^2 area; the previous 2.50 m^2 inflated drag/downforce
% by ~54% relative to the manual reference area.
P.aero.Cd           = 0.446;    % [-] drag coefficient (NOT from manual; ref A below)
P.aero.Cl           = -2.32;    % [-] lift coefficient (negative = downforce; NOT from manual)
P.aero.frontal_area = 1.625;    % [m^2] manual: car frontal area 1.625 m^2
P.aero.balance_front = 0.45;    % [-] fraction of downforce on front axle (setup-dependent)
P.aero.cg_height_aero = 0.300;  % [m] height of aerodynamic center

%% ================================================================
%%  8. POWERTRAIN
%% ================================================================
% Manual sec. 1.3: 3.0 L inline-6 turbo (2998.5 cc), "min. 380 HP" depending
% on the BoP power stick; ZF 8HP76 auto (7 usable gears), Drexler rear LSD,
% RWD. The manual gives no engine torque curve or gear ratios, so torque_max
% and gear_ratio remain simplified engineering estimates.
P.powertrain.power_max    = 283000;  % [W] ~380 HP (manual minimum; BoP-dependent)
P.powertrain.torque_max   = 650;     % [N*m] peak engine torque (estimate, not in manual)
P.powertrain.drive_type   = 'RWD';   % rear-wheel drive (rear Drexler LSD)
P.powertrain.eta_trans    = 0.95;    % [-] transmission efficiency
P.powertrain.gear_ratio   = 3.46;   % [-] effective final drive (simplified, not in manual)

% Torque limits at wheel (after final drive and efficiency)
% T_wheel_max = torque_max * gear * eta / R_wheel
P.powertrain.T_drive_max  = P.powertrain.torque_max * ...
                            P.powertrain.gear_ratio * ...
                            P.powertrain.eta_trans;    % [N*m] at wheel

% Braking — manual sec. 1.3: Brembo 6-pot/390 mm front, 4-pot/355 mm rear
% (front-biased hardware), Alcon adjustable balance bar, Bosch MOTORSPORT
% ABS fitted. (The model does not simulate ABS; brake torque is bounded and
% grip-limited by the tyre. T_brake_max is an estimate — not in the manual.)
P.powertrain.T_brake_max  = 4500;    % [N*m] maximum brake torque per axle (estimate)
P.powertrain.brake_bias   = 0.60;    % [-] front fraction (consistent with F-biased calipers/discs)

%% ================================================================
%%  9. TRACK CONSTRAINTS
%% ================================================================
P.track.width        = 12.0;    % [m] nominal track width
P.track.n_max        = 5.5;     % [m] max lateral deviation (with margin)
P.track.v_min        = 5.0;     % [m/s] minimum speed
P.track.v_max        = 60.0;    % [m/s] ~216 km/h

%% ================================================================
%%  10. OCP SOLVER PARAMETERS
%% ================================================================
P.ocp.N              = 200;     % [-] number of collocation intervals
P.ocp.d              = 3;       % [-] Radau collocation degree (3 = 5th order)
P.ocp.max_iter       = 3000;    % [-] IPOPT max iterations
P.ocp.tol            = 1e-5;    % [-] convergence tolerance
P.ocp.constr_viol    = 1e-5;    % [-] constraint violation tolerance
P.ocp.linear_solver  = 'mumps'; % IPOPT linear solver

% Variable scaling (normalize to O(1) for IPOPT convergence)
% Source: Bartali et al. [4]; Veneri [2]
P.ocp.scale.s        = 4070;    % [m] track length
P.ocp.scale.n        = 5.0;     % [m]
P.ocp.scale.xi       = 0.5;     % [rad]
P.ocp.scale.u        = 40.0;    % [m/s]
P.ocp.scale.v        = 5.0;     % [m/s]
P.ocp.scale.r        = 1.0;     % [rad/s]
P.ocp.scale.z        = 0.03;    % [m] vertical displacement
P.ocp.scale.dz       = 0.5;     % [m/s]
P.ocp.scale.phi      = 0.05;    % [rad]
P.ocp.scale.dphi     = 1.0;     % [rad/s]
P.ocp.scale.theta    = 0.03;    % [rad]
P.ocp.scale.dtheta   = 0.5;     % [rad/s]
P.ocp.scale.z_w      = 0.02;    % [m]
P.ocp.scale.dz_w     = 0.3;     % [m/s]
P.ocp.scale.omega    = 120.0;   % [rad/s]
P.ocp.scale.kappa    = 0.15;    % [-]
P.ocp.scale.alpha    = 0.15;    % [rad]
P.ocp.scale.delta    = 0.12;    % [rad]
P.ocp.scale.T        = 2000;    % [N*m]
P.ocp.scale.tf       = 100;     % [s] final time

%% ================================================================
%%  11. CONSTANTS
%% ================================================================
P.const.g            = 9.81;    % [m/s^2]
P.const.rho_air      = 1.184;   % [kg/m^3] at 25C, 160m alt

fprintf('  Parameters loaded: 18-DOF + first-order relaxation\n');
fprintf('  Unsprung mass: F=%.1f kg  R=%.1f kg (per wheel)\n', ...
    P.unsprung.mass_front, P.unsprung.mass_rear);
fprintf('  Relaxation: sigma_lat=%.2f/%.2f m  sigma_long=%.2f/%.2f m\n', ...
    P.tire_relax.sigma_lat_front, P.tire_relax.sigma_lat_rear, ...
    P.tire_relax.sigma_long_front, P.tire_relax.sigma_long_rear);
fprintf('  OCP: N=%d intervals, d=%d Radau points\n', P.ocp.N, P.ocp.d);

end
