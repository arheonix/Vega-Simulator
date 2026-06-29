function [Fx, Fy, dx_relax] = transient_tire_model(P, Fz, ...
    alpha_ss, kappa_ss, alpha_t, kappa_t, Vx, wheel_idx)
% TRANSIENT_TIRE_MODEL  Pacejka Magic Formula with first-order relaxation
%
% ╔══════════════════════════════════════════════════════════════════════╗
% ║  TIRE MODEL: Pacejka Combined Slip + First-Order Relaxation ODE     ║
% ╚══════════════════════════════════════════════════════════════════════╝
%
% KEY DIFFERENCE FROM QSS MODEL:
%   In QSS: Fy = f(alpha_geometric),  Fx = f(kappa_kinematic)
%   In TRANSIENT: Fy = f(alpha_transient), Fx = f(kappa_transient)
%     where alpha_t and kappa_t are states governed by relaxation ODEs.
%
% RELAXATION LENGTH MODEL (first-order, Pacejka [1] Ch. 7):
%
%   d(kappa_t)/dt = (V_x / sigma_long) * (kappa_ss - kappa_t)
%   d(alpha_t)/dt = (V_x / sigma_lat)  * (alpha_ss - alpha_t)
%
% Physical interpretation:
%   - The tire contact patch deforms like a spring with finite stiffness
%   - Force does NOT reach steady-state instantaneously
%   - Time constant tau = sigma / V_x governs the lag
%   - At high speed: fast response (small tau)
%   - At low speed: slow response (large tau, clamped for stability)
%
% INPUTS:
%   P          - parameter structure from transient_params()
%   Fz         - vertical load [N] (scalar, CasADi symbolic allowed)
%   alpha_ss   - instantaneous (geometric) slip angle [rad]
%   kappa_ss   - instantaneous (kinematic) slip ratio [-]
%   alpha_t    - current transient slip angle state [rad]
%   kappa_t    - current transient slip ratio state [-]
%   Vx         - longitudinal velocity at wheel center [m/s]
%   wheel_idx  - wheel index: 1=FL, 2=FR, 3=RL, 4=RR
%
% OUTPUTS:
%   Fx         - longitudinal tire force [N]
%   Fy         - lateral tire force [N]
%   dx_relax   - [d(kappa_t)/dt; d(alpha_t)/dt] relaxation state derivatives
%
% References:
%   [1] Pacejka H.B., "Tyre and Vehicle Dynamics", 3rd ed., Ch. 4 & 7, 2012
%   [2] Veneri M., "Minimum-lap-time of race vehicles", PhD Thesis, 2023
%   [3] Massaro M., Limebeer D.J.N., "Minimum-lap-time optimisation and
%       simulation", Vehicle System Dynamics, 2021
%   [4] Lot R., Dal Bianco N., "The significance of high-order dynamics
%       in lap time simulations", 2015

%% ================================================================
%%  BLOCK 1: RELAXATION LENGTH ODE (state derivatives)
%% ================================================================
% Select front/rear parameters based on wheel index
if wheel_idx <= 2
    sigma_lat  = P.tire_relax.sigma_lat_front;
    sigma_long = P.tire_relax.sigma_long_front;
else
    sigma_lat  = P.tire_relax.sigma_lat_rear;
    sigma_long = P.tire_relax.sigma_long_rear;
end

% Load-dependent relaxation length (Pacejka [1], eq. 7.27):
%   sigma(Fz) = sigma_0 * (Fz / Fz_nom)^k_sigma
% At higher loads, contact patch is longer -> larger sigma
Fz_nom    = P.tire_relax.Fz_nom;
k_sigma   = P.tire_relax.k_sigma_load;
Fz_ratio  = Fz / Fz_nom;

% CasADi-compatible power function (avoid negative base issues)
% Clamp Fz_ratio to positive range
Fz_ratio_safe = max(Fz_ratio, 0.1);
sigma_lat     = sigma_lat  * Fz_ratio_safe^k_sigma;
sigma_long    = sigma_long * Fz_ratio_safe^k_sigma;

% Clamp speed to avoid singularity at Vx -> 0
V_min = P.tire_relax.V_min;
Vx_safe = max(Vx, V_min);

% First-order relaxation ODEs:
%   d(kappa_t)/dt = (Vx / sigma_long) * (kappa_ss - kappa_t)
%   d(alpha_t)/dt = (Vx / sigma_lat)  * (alpha_ss - alpha_t)
d_kappa_t = (Vx_safe / sigma_long) * (kappa_ss - kappa_t);
d_alpha_t = (Vx_safe / sigma_lat)  * (alpha_ss - alpha_t);

dx_relax = [d_kappa_t; d_alpha_t];

%% ================================================================
%%  BLOCK 2: PACEJKA MAGIC FORMULA (using TRANSIENT slip values)
%% ================================================================
% Critical: tire forces are computed from the FILTERED (transient) slip,
% not from the instantaneous geometric values. This is what makes the
% model truly transient — forces lag behind the kinematic inputs.

pac = P.pacejka;

% Pure lateral force: Fy0 = D*Fz * sin(C * atan(B*alpha - E*(B*alpha - atan(B*alpha))))
B_lat = pac.B_lat;
C_lat = pac.C_lat;
D_lat = pac.D_lat;
E_lat = pac.E_lat;

% Convert transient slip angle to degrees for Pacejka formula
alpha_deg = alpha_t * (180 / pi);

% Fy0 (pure lateral, transient slip)
x_lat = B_lat * alpha_deg;
Fy0   = D_lat * Fz * sin(C_lat * atan(x_lat - E_lat * (x_lat - atan(x_lat))));

% Pure longitudinal force: Fx0 = D*Fz * sin(C * atan(B*kappa - E*(B*kappa - atan(B*kappa))))
B_long = pac.B_long;
C_long = pac.C_long;
D_long = pac.D_long;
E_long = pac.E_long;

% Convert transient slip ratio to percent for Pacejka formula
kappa_pct = kappa_t * 100;

% Fx0 (pure longitudinal, transient slip)
x_long = B_long * kappa_pct;
Fx0    = D_long * Fz * sin(C_long * atan(x_long - E_long * (x_long - atan(x_long))));

%% ================================================================
%%  BLOCK 3: COMBINED SLIP (Friction Ellipse)
%% ================================================================
% Combined slip interaction (Pacejka [1], Ch. 4.3.2):
%   sx = kappa_t,   sy = tan(alpha_t)
%   s_total = sqrt(sx^2 + sy^2)
%   Weight factors: wx = |sx|/s_total, wy = |sy|/s_total
%   Fx_comb = Fx0 * (1 - wy*lambda)
%   Fy_comb = Fy0 * (1 - wx*lambda)
%
% Then clamp to friction ellipse: (Fx/Fx_peak)^2 + (Fy/Fy_peak)^2 <= 1

sx = kappa_t;
sy = tan(alpha_t);

% CasADi-safe norm (add small epsilon to avoid sqrt(0) gradient issues)
s_total = sqrt(sx^2 + sy^2 + 1e-10);

wx = abs(sx) / s_total;
wy = abs(sy) / s_total;

lambda = pac.lambda_combined;
Fx_comb = Fx0 * (1 - wy * lambda);
Fy_comb = Fy0 * (1 - wx * lambda);

% Friction ellipse enforcement
Fx_peak = D_long * max(Fz, 1.0);
Fy_peak = D_lat  * max(Fz, 1.0);

F_norm = sqrt((Fx_comb / max(Fx_peak, 1))^2 + (Fy_comb / max(Fy_peak, 1))^2 + 1e-10);

% Smooth clamping (CasADi-compatible, no if/else)
% If F_norm > 1, scale both forces by 1/F_norm
scale_factor = min(1.0, 1.0 / F_norm);
Fx = Fx_comb * scale_factor;
Fy = Fy_comb * scale_factor;

end
