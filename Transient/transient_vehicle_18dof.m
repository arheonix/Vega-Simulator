function dx = transient_vehicle_18dof(x, u_ctrl, P, track_data)
% TRANSIENT_VEHICLE_18DOF  Full 18-DOF equations of motion for transient MLTS
%
% ╔══════════════════════════════════════════════════════════════════════╗
% ║  18-DOF VEHICLE MODEL: Sprung + Unsprung + Wheel Spin + Relaxation  ║
% ╚══════════════════════════════════════════════════════════════════════╝
%
% DOF BREAKDOWN:
%   6 DOF chassis:  u, v, r (planar velocities) + z_s, phi, theta (vertical)
%   4 DOF wheel vertical: z_w1..z_w4 (unsprung mass bounce)
%   4 DOF wheel spin: omega_1..omega_4
%   --- Total mechanical: 14 DOF ---
%   +8 tire relaxation states (kappa_t, alpha_t for each wheel)
%   +3 curvilinear track states (s, n, xi)
%   === Total states: 32 ===
%
% STATE VECTOR (32 states):
%   x(1)  = s         - track progress along centerline [m]
%   x(2)  = n         - lateral offset from centerline [m]
%   x(3)  = xi        - heading deviation: psi - psi_track(s) [rad]
%   x(4)  = u         - longitudinal velocity (body frame) [m/s]
%   x(5)  = v         - lateral velocity (body frame) [m/s]
%   x(6)  = r         - yaw rate [rad/s]
%   x(7)  = z_s       - sprung mass heave [m]
%   x(8)  = dz_s      - sprung mass heave rate [m/s]
%   x(9)  = phi       - roll angle [rad]
%   x(10) = dphi      - roll rate [rad/s]
%   x(11) = theta     - pitch angle [rad]
%   x(12) = dtheta    - pitch rate [rad/s]
%   x(13) = z_w1      - FL wheel vertical displacement [m]
%   x(14) = z_w2      - FR wheel vertical displacement [m]
%   x(15) = z_w3      - RL wheel vertical displacement [m]
%   x(16) = z_w4      - RR wheel vertical displacement [m]
%   x(17) = dz_w1     - FL wheel vertical velocity [m/s]
%   x(18) = dz_w2     - FR wheel vertical velocity [m/s]
%   x(19) = dz_w3     - RL wheel vertical velocity [m/s]
%   x(20) = dz_w4     - RR wheel vertical velocity [m/s]
%   x(21) = omega_1   - FL wheel angular velocity [rad/s]
%   x(22) = omega_2   - FR wheel angular velocity [rad/s]
%   x(23) = omega_3   - RL wheel angular velocity [rad/s]
%   x(24) = omega_4   - RR wheel angular velocity [rad/s]
%   x(25) = kappa_t1  - FL transient slip ratio [-]
%   x(26) = kappa_t2  - FR transient slip ratio [-]
%   x(27) = kappa_t3  - RL transient slip ratio [-]
%   x(28) = kappa_t4  - RR transient slip ratio [-]
%   x(29) = alpha_t1  - FL transient slip angle [rad]
%   x(30) = alpha_t2  - FR transient slip angle [rad]
%   x(31) = alpha_t3  - RL transient slip angle [rad]
%   x(32) = alpha_t4  - RR transient slip angle [rad]
%
% CONTROL VECTOR (5 controls):
%   u_ctrl(1) = delta   - steering angle [rad]
%   u_ctrl(2) = T_1     - FL wheel torque [N*m] (only braking for RWD)
%   u_ctrl(3) = T_2     - FR wheel torque [N*m] (only braking for RWD)
%   u_ctrl(4) = T_3     - RL wheel torque [N*m] (drive + brake)
%   u_ctrl(5) = T_4     - RR wheel torque [N*m] (drive + brake)
%
% INPUTS:
%   x          - state vector (32x1)
%   u_ctrl     - control vector (5x1)
%   P          - parameters from transient_params()
%   track_data - struct with curvature(s), grade(s) interpolation functions
%
% OUTPUT:
%   dx         - state derivatives (32x1)
%
% References:
%   [1] Lot R., Dal Bianco N., "The significance of high-order dynamics
%       in lap time simulations", Vehicle System Dynamics, 2015
%   [2] Yu H., Cheli F., "Optimal Design and Control of 4-IWD EVs based
%       on a 14-DOF Model", 2022
%   [3] Milliken W.F., Milliken D.L., "Race Car Vehicle Dynamics", 1995
%   [4] Veneri M., "Minimum-lap-time of race vehicles", PhD Thesis, 2023
%   [5] Massaro M., Limebeer D.J.N., "Minimum-lap-time optimisation
%       and simulation", Vehicle System Dynamics, 2021

%% ================================================================
%%  EXTRACT STATES AND CONTROLS
%% ================================================================
s      = x(1);
n      = x(2);
xi     = x(3);
u_vel  = x(4);    % longitudinal velocity (body frame)
v_vel  = x(5);    % lateral velocity (body frame)
r      = x(6);    % yaw rate

z_s    = x(7);    % sprung mass heave
dz_s   = x(8);
phi    = x(9);    % roll
dphi   = x(10);
theta  = x(11);   % pitch
dtheta = x(12);

z_w    = x(13:16);   % wheel vertical displacements [FL, FR, RL, RR]
dz_w   = x(17:20);   % wheel vertical velocities

omega  = x(21:24);   % wheel angular velocities

kappa_t = x(25:28);  % transient slip ratios
alpha_t = x(29:32);  % transient slip angles

% Controls
delta  = u_ctrl(1);  % steering angle
T_w    = u_ctrl(2:5); % wheel torques [FL, FR, RL, RR]

% Type-agnostic zero: evaluates to a double 0 for numeric inputs and to a
% CasADi MX/SX zero for symbolic inputs. Preallocating vectors with
% repmat(Z,...) lets them accept CasADi expressions in index-assignments
% (plain zeros(...) would throw "Conversion to double from casadi.MX").
Z = 0 * x(1);

%% ================================================================
%%  PARAMETERS (shorthand)
%% ================================================================
g_acc  = P.const.g;
m_s    = P.chassis.mass;
L      = P.chassis.wheelbase;
tf     = P.chassis.track_front;
tr     = P.chassis.track_rear;
h_cg   = P.chassis.cg_height;
a      = P.chassis.a;     % CG to rear axle
b      = P.chassis.b;     % CG to front axle
Ixx    = P.chassis.Ixx;
Iyy    = P.chassis.Iyy;
Izz    = P.chassis.Izz;
Ixz    = P.chassis.Ixz;
R_w    = P.wheel.radius;

m_uf   = P.unsprung.mass_front;
m_ur   = P.unsprung.mass_rear;
m_u    = [m_uf, m_uf, m_ur, m_ur];  % per wheel

I_wf   = P.wheel.inertia_front;
I_wr   = P.wheel.inertia_rear;
I_w    = [I_wf, I_wf, I_wr, I_wr];  % per wheel

%% ================================================================
%%  TRACK GEOMETRY (curvature at current position s)
%% ================================================================
% Interpolate curvature and grade from track data
% For CasADi: these are passed as parameters or interpolated externally
kappa_track = track_data.curvature;  % curvature at current s
grade       = track_data.grade;      % road grade at current s

%% ================================================================
%%  BLOCK 1: CURVILINEAR KINEMATICS (Frenet-Serret)
%% ================================================================
% Time-domain formulation: s, n, xi are states evolving in time
%
% ds/dt = (u*cos(xi) - v*sin(xi)) / (1 - n*kappa)
% dn/dt = u*sin(xi) + v*cos(xi)
% dxi/dt = r - kappa * ds/dt
%
% Source: Massaro & Limebeer [5], eq. (2)-(4)

denom_track = 1 - n * kappa_track;
ds_dt = (u_vel * cos(xi) - v_vel * sin(xi)) / (denom_track + 1e-9);
dn_dt = u_vel * sin(xi) + v_vel * cos(xi);
dxi_dt = r - kappa_track * ds_dt;

%% ================================================================
%%  BLOCK 2: SPRUNG MASS DISPLACEMENT AT EACH CORNER
%% ================================================================
% Vertical displacement of sprung mass at each wheel corner due to
% heave (z_s), roll (phi), and pitch (theta):
%
%   z_s_FL = z_s + (tf/2)*phi - b*theta
%   z_s_FR = z_s - (tf/2)*phi - b*theta
%   z_s_RL = z_s + (tr/2)*phi + a*theta
%   z_s_RR = z_s - (tr/2)*phi + a*theta
%
% And their rates:
%   dz_s_i = dz_s + arm_roll_i*dphi + arm_pitch_i*dtheta

z_s_corner = repmat(Z,4,1);
dz_s_corner = repmat(Z,4,1);

z_s_corner(1) = z_s + (tf/2)*phi - b*theta;   % FL
z_s_corner(2) = z_s - (tf/2)*phi - b*theta;   % FR
z_s_corner(3) = z_s + (tr/2)*phi + a*theta;   % RL
z_s_corner(4) = z_s - (tr/2)*phi + a*theta;   % RR

dz_s_corner(1) = dz_s + (tf/2)*dphi - b*dtheta;
dz_s_corner(2) = dz_s - (tf/2)*dphi - b*dtheta;
dz_s_corner(3) = dz_s + (tr/2)*dphi + a*dtheta;
dz_s_corner(4) = dz_s - (tr/2)*dphi + a*dtheta;

%% ================================================================
%%  BLOCK 3: SUSPENSION FORCES (spring + damper + ARB)
%% ================================================================
% Force from suspension spring-damper at each corner:
%   F_susp_i = K_s*(z_s_i - z_w_i) + C_s*(dz_s_i - dz_w_i) + F_arb_i
%
% Force acts: UP on unsprung mass, DOWN on sprung mass
% Sign convention: positive F_susp = compression (pushes bodies apart)
%
% Source: Lot & Dal Bianco [1]; Yu & Cheli [2]

K_s = [P.susp.K_spring_front, P.susp.K_spring_front, ...
       P.susp.K_spring_rear,  P.susp.K_spring_rear];
C_s = [P.susp.C_damp_front, P.susp.C_damp_front, ...
       P.susp.C_damp_rear,  P.susp.C_damp_rear];

F_susp = repmat(Z,4,1);
for i = 1:4
    % Spring + damper
    defl    = z_s_corner(i) - z_w(i);    % suspension deflection (compression > 0)
    defl_v  = dz_s_corner(i) - dz_w(i);  % deflection rate
    F_susp(i) = K_s(i) * defl + C_s(i) * defl_v;
end

% Anti-roll bar: resists differential roll between left/right wheels
% F_arb_FL = +K_arb * (defl_FL - defl_FR)
% F_arb_FR = -K_arb * (defl_FL - defl_FR)
K_arb_f = P.susp.K_arb_front;
K_arb_r = P.susp.K_arb_rear;

defl_diff_f = (z_s_corner(1) - z_w(1)) - (z_s_corner(2) - z_w(2));
defl_diff_r = (z_s_corner(3) - z_w(3)) - (z_s_corner(4) - z_w(4));

F_susp(1) = F_susp(1) + K_arb_f * defl_diff_f;
F_susp(2) = F_susp(2) - K_arb_f * defl_diff_f;
F_susp(3) = F_susp(3) + K_arb_r * defl_diff_r;
F_susp(4) = F_susp(4) - K_arb_r * defl_diff_r;

%% ================================================================
%%  BLOCK 4: TIRE VERTICAL FORCES (tire as radial spring)
%% ================================================================
% Tire vertical force: F_z_tire = K_tire * (z_road - z_w) + C_tire*(dz_road - dz_w)
% Assuming flat road: z_road = 0
% F_z_tire acts upward on unsprung mass, downward on road
%
% IMPORTANT: F_z >= 0 (tire cannot pull the road)
%   If z_w < 0 (wheel below road), F_z > 0 (spring pushes back)
%   If z_w > gap (wheel lifts off), F_z = 0

K_tire = [P.susp.K_tire_front, P.susp.K_tire_front, ...
          P.susp.K_tire_rear,  P.susp.K_tire_rear];
C_tire = P.susp.C_tire;

% Dynamic tire-spring force increment about static equilibrium (linear
% radial spring). Used as the road reaction in the wheel-hop dynamics
% (Block 10). NOT clamped here, so load transfer can both load AND unload
% a corner; the ">=0 (tire cannot pull the road)" limit is applied to the
% TOTAL grip load below.
Fz_dyn = repmat(Z,4,1);
for i = 1:4
    Fz_dyn(i) = K_tire(i) * (-z_w(i)) + C_tire * (-dz_w(i));
end

% Add static weight distribution and aerodynamic downforce
q_dyn = 0.5 * P.const.rho_air * u_vel^2;
F_down_total = q_dyn * abs(P.aero.Cl) * P.aero.frontal_area;
F_down_f = F_down_total * P.aero.balance_front / 2;  % per front wheel
F_down_r = F_down_total * (1 - P.aero.balance_front) / 2;  % per rear wheel

% Static load per wheel
W_f = m_s * g_acc * (a / L) / 2;  % static front per wheel
W_r = m_s * g_acc * (b / L) / 2;  % static rear per wheel (NOTE: a is CG-to-rear)

% Actually for weight distribution:
% front axle load fraction = b/L, rear = a/L (where b = CG to front)
% Wait - in user's code: a = wheelbase*(1-0.52) = distance CG->rear
%                         b = wheelbase*0.52 = distance CG->front
% So front load fraction = a/L (rear lever arm / wheelbase)
W_f = m_s * g_acc * (a / L) / 2;  % front: use rear arm 'a'
W_r = m_s * g_acc * (b / L) / 2;  % rear: use front arm 'b'
% Actually no: static front load = m*g*a/L if a=dist to rear. Let me be careful.
% Standard formula: Fz_front_axle = m*g*(dist_CG_to_rear)/wheelbase
% In user's notation: a = CG to rear, b = CG to front
% So: Fz_front_total = m*g*a/L,  Fz_rear_total = m*g*b/L
% This seems backward... Let me check: weight_dist_front = 0.52, b = L*0.52
% Usually: Fz_front/mg = l_r/L where l_r = dist CG to rear axle = a
% So Fz_front = m*g*a/L. Since a = L*(1-0.52) = 0.48*L:
% Fz_front = m*g*0.48 → 48% front. But user says 52% front.
% Resolution: user defines a = L*(1-wdf) and b = L*wdf
%   where wdf = weight_dist_front = 0.52
% Then Fz_front_total = m*g*b/L? No...
% Standard: Fz_front = m*g*l_r/L with l_r = CG-to-rear.
%   user's 'a' = L*(1-0.52) = 1.1856 m = CG to rear
% So Fz_front = m*g*a/L = m*g*(1-0.52) = 0.48*m*g. That's 48%.
% But user says weight_dist_front = 0.52. Contradiction!
% Actually reading the code: P.vehicle.a = L*(1-wdf) → "CG to rear axle"
%   This gives a = 2.47*0.48 = 1.1856. And wdf=0.52 means 52% on front.
%   Standard formula: Fz_front = m*g*l_rear/L = m*g*a/L = 0.48*m*g ≠ 52%.
%   
% The user has it reversed in naming! Let me just use weight_dist_front directly:
wdf = P.chassis.weight_dist_front;  % front weight fraction (from manual axle weights)
% Static tyre load = sprung-mass share + unsprung weight carried by that
% corner. Gravity is intentionally absent from the vertical DOFs (Blocks 9
% and 10), which model deviations from this static equilibrium, so the full
% static weight must enter here.
Fz_static = [wdf/2*m_s + m_uf, wdf/2*m_s + m_uf, ...
             (1-wdf)/2*m_s + m_ur, (1-wdf)/2*m_s + m_ur] * g_acc;

Fz_aero = [F_down_f, F_down_f, F_down_r, F_down_r];

% Total normal load on each tyre (for the Pacejka model):
%   Fz = static + aero + dynamic transfer, clamped >= 0 (no tension).
% The clamp is on the TOTAL load, not on the dynamic increment, so a corner
% can genuinely unload (e.g. inside wheel in a corner, rear under braking).
Fz = repmat(Z,4,1);
for i = 1:4
    Fz(i) = max(Fz_dyn(i) + Fz_static(i) + Fz_aero(i), 0);
end

%% ================================================================
%%  BLOCK 5: SLIP ANGLES AND SLIP RATIOS (instantaneous/geometric)
%% ================================================================
% These are the STEADY-STATE (geometric) slip values.
% They serve as INPUTS to the relaxation length ODE.
% The TRANSIENT values (alpha_t, kappa_t) are the ODE states.
%
% Slip angle definition (SAE convention):
%   alpha_i = delta_i - atan2(v_y_wheel_i, v_x_wheel_i)
%
% Slip ratio definition:
%   kappa_i = (omega_i * R - v_x_wheel_i) / max(|v_x_wheel_i|, v_min)
%   kappa > 0: driving (wheel spins faster than ground speed)
%   kappa < 0: braking (wheel spins slower)
%
% Source: Pacejka [1], Ch. 2; Milliken [3], Ch. 2

% Wheel center velocities in body frame (accounting for yaw rate):
%   v_x_FL = u - r*(tf/2),   v_y_FL = v + r*b     (front left)
%   v_x_FR = u + r*(tf/2),   v_y_FR = v + r*b     (front right)
%   v_x_RL = u - r*(tr/2),   v_y_RL = v - r*a     (rear left)
%   v_x_RR = u + r*(tr/2),   v_y_RR = v - r*a     (rear right)
%
% Note: 'b' = CG to front axle, 'a' = CG to rear axle

vx_w = repmat(Z,4,1);
vy_w = repmat(Z,4,1);

vx_w(1) = u_vel - r * (tf/2);  % FL
vx_w(2) = u_vel + r * (tf/2);  % FR
vx_w(3) = u_vel - r * (tr/2);  % RL
vx_w(4) = u_vel + r * (tr/2);  % RR

vy_w(1) = v_vel + r * b;       % FL
vy_w(2) = v_vel + r * b;       % FR
vy_w(3) = v_vel - r * a;       % RL
vy_w(4) = v_vel - r * a;       % RR

% Apply steering to front wheels (Ackermann approximation: both = delta)
% Rotate front wheel velocities into wheel frame:
%   vx_tire = vx_w*cos(delta) + vy_w*sin(delta)
%   vy_tire = -vx_w*sin(delta) + vy_w*cos(delta)
vx_tire = repmat(Z,4,1);
vy_tire = repmat(Z,4,1);

vx_tire(1) =  vx_w(1)*cos(delta) + vy_w(1)*sin(delta);
vy_tire(1) = -vx_w(1)*sin(delta) + vy_w(1)*cos(delta);
vx_tire(2) =  vx_w(2)*cos(delta) + vy_w(2)*sin(delta);
vy_tire(2) = -vx_w(2)*sin(delta) + vy_w(2)*cos(delta);
vx_tire(3) = vx_w(3);   % rear: no steering
vy_tire(3) = vy_w(3);
vx_tire(4) = vx_w(4);
vy_tire(4) = vy_w(4);

% Geometric (instantaneous) slip angle
alpha_ss = repmat(Z,4,1);
for i = 1:4
    alpha_ss(i) = -atan2(vy_tire(i), max(abs(vx_tire(i)), P.tire_relax.V_min));
end

% Kinematic (instantaneous) slip ratio
kappa_ss = repmat(Z,4,1);
for i = 1:4
    v_ground = max(abs(vx_tire(i)), P.tire_relax.V_min);
    kappa_ss(i) = (omega(i) * R_w - vx_tire(i)) / v_ground;
end

%% ================================================================
%%  BLOCK 6: TIRE FORCES (Pacejka + Relaxation)
%% ================================================================
% Call transient tire model for each wheel
Fx_tire = repmat(Z,4,1);
Fy_tire = repmat(Z,4,1);
dx_relax_all = repmat(Z,8,1);  % [dkappa_t1..4, dalpha_t1..4]

for i = 1:4
    [Fx_tire(i), Fy_tire(i), dx_relax_i] = transient_tire_model(P, ...
        Fz(i), alpha_ss(i), kappa_ss(i), alpha_t(i), kappa_t(i), ...
        max(abs(vx_tire(i)), P.tire_relax.V_min), i);
    dx_relax_all(i)   = dx_relax_i(1);  % d(kappa_t_i)/dt
    dx_relax_all(4+i) = dx_relax_i(2);  % d(alpha_t_i)/dt
end

%% ================================================================
%%  BLOCK 7: FORCE/MOMENT SUMMATION ON SPRUNG MASS (planar)
%% ================================================================
% Transform tire forces from wheel frame back to body frame
% Front wheels: rotate by -delta
Fx_body = repmat(Z,4,1);
Fy_body = repmat(Z,4,1);

Fx_body(1) = Fx_tire(1)*cos(delta) - Fy_tire(1)*sin(delta);
Fy_body(1) = Fx_tire(1)*sin(delta) + Fy_tire(1)*cos(delta);
Fx_body(2) = Fx_tire(2)*cos(delta) - Fy_tire(2)*sin(delta);
Fy_body(2) = Fx_tire(2)*sin(delta) + Fy_tire(2)*cos(delta);
Fx_body(3) = Fx_tire(3);
Fy_body(3) = Fy_tire(3);
Fx_body(4) = Fx_tire(4);
Fy_body(4) = Fy_tire(4);

% Aerodynamic forces (body frame)
F_drag = 0.5 * P.const.rho_air * u_vel^2 * P.aero.Cd * P.aero.frontal_area;

% Total forces on sprung mass (planar equations)
Fx_total = sum(Fx_body) - F_drag;
Fy_total = sum(Fy_body);

% Yaw moment about CG:
%   Mz = Fy_FL*b + Fy_FR*b - Fy_RL*a - Fy_RR*a
%      + Fx_FL*(-tf/2) + Fx_FR*(tf/2) + Fx_RL*(-tr/2) + Fx_RR*(tr/2)
Mz = Fy_body(1)*b + Fy_body(2)*b - Fy_body(3)*a - Fy_body(4)*a ...
   + Fx_body(1)*(-tf/2) + Fx_body(2)*(tf/2) ...
   + Fx_body(3)*(-tr/2) + Fx_body(4)*(tr/2);

%% ================================================================
%%  BLOCK 8: PLANAR DYNAMICS (Newton-Euler, body frame)
%% ================================================================
% du/dt = (Fx_total)/m_total + r*v
% dv/dt = (Fy_total)/m_total - r*u
% dr/dt = Mz / Izz
%
% Note: m_total includes sprung + unsprung (all contribute to inertia in planar)
% Source: Milliken [3], Ch. 5; Lot & Dal Bianco [1]

m_total = m_s + 2*(m_uf + m_ur);  % total vehicle mass

du_dt = Fx_total / m_total + r * v_vel;
dv_dt = Fy_total / m_total - r * u_vel;
dr_dt = Mz / Izz;

%% ================================================================
%%  BLOCK 9: SPRUNG MASS VERTICAL DYNAMICS (heave, roll, pitch)
%% ================================================================
% Heave: m_s * ddz_s = -sum(F_susp) + m_s*g - F_down_total
% Roll:  Ixx * ddphi = -sum(moment_arms_roll * F_susp) + m_s*g*h_cg*phi + Fy*h_cg
% Pitch: Iyy * ddtheta = -sum(moment_arms_pitch * F_susp) + m_s*g*h_cg*theta - Fx*h_cg
%
% The suspension forces act to resist the motion.
% Source: Lot & Dal Bianco [1]; Yu & Cheli [2]

% Heave: sum of suspension forces (pushes sprung mass up from unsprung)
% From sprung mass perspective: F_susp pushes sprung mass DOWN (reaction to compression)
Fz_susp_total = -(F_susp(1) + F_susp(2) + F_susp(3) + F_susp(4));
ddz_s = (Fz_susp_total) / m_s;

% Roll moment: 
%   M_roll = -F_susp_FL*(tf/2) + F_susp_FR*(tf/2) - F_susp_RL*(tr/2) + F_susp_RR*(tr/2)
%          + Fy_total * h_cg  (lateral force couple about roll axis)
M_roll = -F_susp(1)*(tf/2) + F_susp(2)*(tf/2) ...
         -F_susp(3)*(tr/2) + F_susp(4)*(tr/2) ...
         + Fy_total * h_cg;
ddphi = M_roll / Ixx;

% Pitch moment:
%   M_pitch = F_susp_FL*b + F_susp_FR*b - F_susp_RL*a - F_susp_RR*a
%           - Fx_total * h_cg  (longitudinal force couple about pitch axis)
M_pitch = F_susp(1)*b + F_susp(2)*b - F_susp(3)*a - F_susp(4)*a ...
          - Fx_total * h_cg;
ddtheta = M_pitch / Iyy;

%% ================================================================
%%  BLOCK 10: UNSPRUNG MASS VERTICAL DYNAMICS (wheel hop)
%% ================================================================
% z_s and z_w are measured from the STATIC equilibrium, where the spring
% preload already balances gravity. Working in deviations, gravity drops
% out (consistent with the heave equation in Block 9, which also omits
% m_s*g). Including -m_u*g here while Block 9 omits m_s*g would make x = 0
% NOT an equilibrium (the wheels would accelerate down at -g at t = 0).
%
% Net vertical force on the unsprung mass (deviation from equilibrium):
%   m_u_i * ddz_w_i = F_susp_i + Fz_dyn_i
% where
%   F_susp_i = K_s*(z_s_corner - z_w) + C_s*(dz_s_corner - dz_w)  [suspension]
%   Fz_dyn_i = K_tire*(-z_w) + C_tire*(-dz_w)                     [tyre spring]
%
% Source: Lot & Dal Bianco [1], eq. (12); Yu & Cheli [2]

ddz_w = repmat(Z,4,1);
for i = 1:4
    ddz_w(i) = (F_susp(i) + Fz_dyn(i)) / m_u(i);
end

%% ================================================================
%%  BLOCK 11: WHEEL SPIN DYNAMICS
%% ================================================================
% I_w * domega/dt = T_applied - Fx_tire * R_w
%
% T_applied = T_drive - T_brake (combined in control input T_w)
% For RWD: T_1, T_2 (front) can only be negative (braking)
%           T_3, T_4 (rear) can be positive (drive) or negative (brake)
%
% Source: Lot & Dal Bianco [1]; Veneri [4]

domega = repmat(Z,4,1);
for i = 1:4
    domega(i) = (T_w(i) - Fx_tire(i) * R_w) / I_w(i);
end

%% ================================================================
%%  ASSEMBLE STATE DERIVATIVES (dx/dt)
%% ================================================================
dx = repmat(Z, 32, 1);

% Curvilinear kinematics
dx(1) = ds_dt;      % s
dx(2) = dn_dt;      % n
dx(3) = dxi_dt;     % xi

% Planar dynamics (body frame)
dx(4) = du_dt;      % u
dx(5) = dv_dt;      % v
dx(6) = dr_dt;      % r

% Sprung mass vertical dynamics
dx(7)  = dz_s;      % z_s (heave position)
dx(8)  = ddz_s;     % dz_s (heave acceleration -> velocity derivative)
dx(9)  = dphi;      % phi (roll position)
dx(10) = ddphi;     % dphi (roll acceleration)
dx(11) = dtheta;    % theta (pitch position)
dx(12) = ddtheta;   % dtheta (pitch acceleration)

% Unsprung mass vertical dynamics
dx(13:16) = dz_w;       % z_w positions
dx(17:20) = ddz_w;      % dz_w velocities -> accelerations

% Wheel spin
dx(21:24) = domega;     % wheel angular velocities

% Tire relaxation states
dx(25:28) = dx_relax_all(1:4);   % d(kappa_t)/dt
dx(29:32) = dx_relax_all(5:8);   % d(alpha_t)/dt

end
