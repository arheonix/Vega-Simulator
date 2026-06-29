function [sol, info] = transient_ocp_solver(P, track)
% TRANSIENT_OCP_SOLVER  Time-domain Minimum Lap Time via CasADi/IPOPT
%
% ╔══════════════════════════════════════════════════════════════════════╗
% ║  OCP SOLVER: min T_final  s.t. 18-DOF dynamics + track constraints ║
% ║  Method: Direct Collocation (Radau IIA, degree 3)                   ║
% ║  NLP Solver: IPOPT with MUMPS linear solver                        ║
% ╚══════════════════════════════════════════════════════════════════════╝
%
% PROBLEM FORMULATION:
%   minimize   J = T_final
%   subject to:
%     dx/dt = f(x, u, p)              (18-DOF + relaxation dynamics)
%     x(0) = x_0                       (initial condition)
%     s(T_final) = s_total             (complete one full lap)
%     |n(t)| <= n_max                  (track boundary)
%     u_lb <= u <= u_ub                (control limits)
%     x_lb <= x <= x_ub                (state limits)
%     x(0) = x(T_final)               (periodicity for closed track)
%
% DISCRETIZATION:
%   Radau IIA collocation (degree d=3):
%     - 5th order accuracy per interval
%     - L-stable (handles stiff suspension/tire dynamics)
%     - N intervals, each with d collocation points
%     - Total NLP variables: N*(nx*(d+1) + nu) + nx + 1
%
% INPUTS:
%   P     - parameters from transient_params()
%   track - track data structure with fields:
%           .s (arc length), .curvature, .grade, .width, .s_total
%
% OUTPUTS:
%   sol   - solution structure with optimal states and controls
%   info  - solver statistics (iterations, time, convergence status)
%
% References:
%   [1] Biegler L.T., "Nonlinear Programming", SIAM, 2010
%   [2] Bartali L. et al., "Consensus-based ADMM for MLTP",
%       Multibody System Dynamics, 2023
%   [3] Veneri M., "Minimum-lap-time of race vehicles", PhD Thesis, 2023
%   [4] Massaro M., Limebeer D.J.N., "Minimum-lap-time optimisation
%       and simulation", Vehicle System Dynamics, 2021
%   [5] Andersson J.A.E. et al., "CasADi: a software framework for
%       nonlinear optimization", Mathematical Programming Computation, 2019

import casadi.*

fprintf('\n╔══════════════════════════════════════════════════════════╗\n');
fprintf('║  TRANSIENT OCP: min T  s.t. 18-DOF + Tire Relaxation    ║\n');
fprintf('╚══════════════════════════════════════════════════════════╝\n\n');

%% ================================================================
%%  1. PROBLEM DIMENSIONS
%% ================================================================
nx = 32;   % number of states
nu = 5;    % number of controls: [delta, T1, T2, T3, T4]
N  = P.ocp.N;    % number of collocation intervals
d  = P.ocp.d;    % Radau collocation degree

fprintf('  Problem: nx=%d states, nu=%d controls, N=%d intervals, d=%d\n', nx, nu, N, d);

%% ================================================================
%%  2. RADAU COLLOCATION POINTS AND MATRICES
%% ================================================================
% Radau IIA quadrature points on [0, 1]
% For d=3: tau = roots of P_3(2*tau-1) - P_2(2*tau-1)
% (shifted Radau points, right endpoint included)
%
% Properties:
%   - tau(d) = 1 (state continuity guaranteed at interval boundaries)
%   - L-stable (important for stiff suspension dynamics)
%   - Order of accuracy: 2*d - 1 = 5
%
% Source: Biegler [1], Ch. 10; CasADi documentation

tau = collocation_points(d, 'radau');

% Lagrange interpolation matrices
% C(i,j): derivative of j-th Lagrange basis at tau_i (for collocation eq.)
% D(j):   integral of j-th Lagrange basis over [0,1] (for quadrature)
% B(j):   value of j-th Lagrange basis at tau=1 (for continuity)

[C, D, B] = collocation_coeff(d, tau);

fprintf('  Radau points: tau = [%.4f, %.4f, %.4f]\n', tau(1), tau(2), tau(3));

%% ================================================================
%%  3. SYMBOLIC DYNAMICS FUNCTION (CasADi)
%% ================================================================
% Create CasADi symbolic variables for the vehicle dynamics
% This allows automatic differentiation for Jacobians and Hessians

x_sym  = MX.sym('x', nx, 1);
u_sym  = MX.sym('u', nu, 1);
kap_sym = MX.sym('kap');   % track curvature at current s (parameter)
grd_sym = MX.sym('grd');   % track grade at current s (parameter)

% Track data as a struct for the dynamics function
track_data_sym.curvature = kap_sym;
track_data_sym.grade     = grd_sym;

% Call the 18-DOF dynamics
dx_sym = transient_vehicle_18dof(x_sym, u_sym, P, track_data_sym);

% Create CasADi function for dynamics
f_dynamics = Function('f_dyn', {x_sym, u_sym, kap_sym, grd_sym}, {dx_sym}, ...
    {'x', 'u', 'kap', 'grd'}, {'dx'});

fprintf('  Dynamics function created (CasADi MX graph)\n');

%% ================================================================
%%  4. TRACK CURVATURE/GRADE INTERPOLATION
%% ================================================================
% Curvature and grade must be functions of the ACTUAL track position s
% (a state), NOT of the interval index. This is a TIME-domain OCP: the
% intervals are uniform in TIME, not in arc length, so the car covers a
% different amount of s in each interval (less in corners). Tying the
% curvature to k/N*s_total would decouple the geometry from the trajectory
% and make the optimum meaningless. We therefore build CasADi interpolants
% kappa(s), grade(s) and evaluate them at the s-state of each collocation
% point inside the dynamics loop.

s_total = track.s_total;

s_track   = track.s(:);            % must be strictly increasing
kap_track = track.curvature(:);
grd_track = track.grade(:);

kappa_interp = interpolant('kappa_of_s', 'linear', {s_track'}, kap_track');
grade_interp = interpolant('grade_of_s', 'linear', {s_track'}, grd_track');

%% ================================================================
%%  5. BUILD NLP (Direct Collocation)
%% ================================================================
% NLP structure:
%   Decision variables: [T_final, X_0, {X_k1..X_kd, U_k, h_k}_{k=0..N-1}]
%   
%   For each interval k:
%     - d collocation states: X_k,j (j=1..d)
%     - 1 control: U_k
%     - interval duration: h_k = T_final / N (uniform for now)
%   
%   Constraints:
%     - Collocation equations (d*nx per interval): 
%       sum_j C(i,j)*X_kj = h_k * f(X_ki, U_k)
%     - Continuity (nx per interval):
%       X_{k+1,0} = sum_j B(j)*X_kj
%     - Track boundary: |n| <= n_max at all nodes
%     - Periodicity: X_N = X_0 (closed track)
%     - Lap completion: s(T_f) - s(0) = s_total

fprintf('  Building NLP...\n');

% Final time as optimization variable
tf = MX.sym('tf');  % total lap time [s]
h  = tf / N;        % interval duration (uniform)

% Initialize NLP vectors
w   = {tf};                    % decision variables
w0  = [80];                    % initial guess (lap time ~80s)
lbw = [40];                    % min lap time
ubw = [200];                   % max lap time

g   = {};                      % constraints
lbg = [];
ubg = [];

% Initial state (start of lap)
Xk = MX.sym('X0', nx, 1);
w   = [w, {Xk}];

% Initial guess for X0
x0_guess = initial_state_guess(P, track);
w0  = [w0; x0_guess];
lbw = [lbw; state_lower_bounds(P)];
ubw = [ubw; state_upper_bounds(P)];

% Store for periodicity constraint
X_start = Xk;

% Main collocation loop
for k = 0:N-1
    % Control for this interval
    Uk = MX.sym(['U_' num2str(k)], nu, 1);
    w  = [w, {Uk}];
    w0  = [w0; control_initial_guess(P)];
    lbw = [lbw; control_lower_bounds(P)];
    ubw = [ubw; control_upper_bounds(P)];
    
    % Collocation states within interval
    Xc = {};
    for j = 1:d
        Xkj = MX.sym(['X_' num2str(k) '_' num2str(j)], nx, 1);
        Xc = [Xc, {Xkj}];
        w   = [w, {Xkj}];
        % Spread the s-guess along the lap so IPOPT starts near a feasible
        % progression instead of s=0 everywhere.
        xkj_guess = x0_guess;
        xkj_guess(1) = (k + tau(j)) / N * s_total;
        w0  = [w0; xkj_guess];
        lbw = [lbw; state_lower_bounds(P)];
        ubw = [ubw; state_upper_bounds(P)];
    end
    
    % Collocation equations: enforce dynamics at each collocation point
    % sum_{j=0}^{d} C(i+1, j+1) * X_j = h * f(X_i, U_k)
    % where X_0 = Xk (state at interval start)
    for j = 1:d
        % Derivative approximation at collocation point j
        xp = C(1, j+1) * Xk;  % contribution from interval start (index 0)
        for jj = 1:d
            xp = xp + C(jj+1, j+1) * Xc{jj};
        end
        
        % Curvature/grade at this collocation point's track position s.
        % Clamp s into [0, s_total] so intermediate IPOPT iterates cannot
        % extrapolate wildly outside the track data (smooth in between).
        s_cp   = min(max(Xc{j}(1), 0), s_total);
        kap_cp = kappa_interp(s_cp);
        grd_cp = grade_interp(s_cp);

        % Dynamics evaluation at collocation point j
        fj = f_dynamics(Xc{j}, Uk, kap_cp, grd_cp);

        % Collocation equation: xp/h = f(X_j, U_k)
        g = [g, {xp - h * fj}];
        lbg = [lbg; zeros(nx, 1)];
        ubg = [ubg; zeros(nx, 1)];
    end
    
    % State at end of interval (continuity):
    % X_{k+1} = sum_{j=0}^{d} D(j+1) * X_j
    Xk_end = D(1) * Xk;
    for j = 1:d
        Xk_end = Xk_end + D(j+1) * Xc{j};
    end
    
    % New interval state
    Xk = MX.sym(['X_' num2str(k+1)], nx, 1);
    w   = [w, {Xk}];
    xk_guess = x0_guess;
    xk_guess(1) = (k+1) / N * s_total;
    w0  = [w0; xk_guess];
    lbw = [lbw; state_lower_bounds(P)];
    ubw = [ubw; state_upper_bounds(P)];

    % Continuity constraint
    g = [g, {Xk - Xk_end}];
    lbg = [lbg; zeros(nx, 1)];
    ubg = [ubg; zeros(nx, 1)];

    % NOTE: the track-boundary limit |n| <= n_max is already enforced by the
    % box bounds on every state node (state_lower/upper_bounds), so no extra
    % inequality constraint is needed here.
end

% Terminal state = Xk (after N intervals)
X_end = Xk;

%% ================================================================
%%  6. BOUNDARY CONDITIONS (Periodicity + Lap Completion)
%% ================================================================
% For a closed track:
%   - Lateral offset: n(T) = n(0) = 0  (start/finish on centerline)
%   - Heading: xi(T) = xi(0)
%   - Velocities: u(T) = u(0), v(T) = v(0), r(T) = r(0)
%   - Vertical states: periodic
%   - Track progress: s(T) - s(0) = s_total (one full lap)

% Periodicity for all states except s (which advances by s_total)
% Match n, xi, u, v, r, vertical states, wheel states, relaxation states
periodic_idx = [2:32];  % all except s (index 1)
g = [g, {X_end(periodic_idx) - X_start(periodic_idx)}];
lbg = [lbg; zeros(length(periodic_idx), 1)];
ubg = [ubg; zeros(length(periodic_idx), 1)];

% Lap completion: s(T) - s(0) = s_total
g = [g, {X_end(1) - X_start(1) - s_total}];
lbg = [lbg; 0];
ubg = [ubg; 0];

% Start on centerline
g = [g, {X_start(2)}];   % n(0) = 0
lbg = [lbg; 0];
ubg = [ubg; 0];

g = [g, {X_start(3)}];   % xi(0) = 0
lbg = [lbg; 0];
ubg = [ubg; 0];

% Start the lap at s = 0. Together with the lap-completion constraint this
% pins s in [0, s_total], keeping the curvature/grade interpolant lookups
% inside the track data range.
g = [g, {X_start(1)}];   % s(0) = 0
lbg = [lbg; 0];
ubg = [ubg; 0];

%% ================================================================
%%  7. OBJECTIVE FUNCTION
%% ================================================================
% minimize J = T_final (total lap time)
J = tf;

%% ================================================================
%%  8. ASSEMBLE AND SOLVE NLP
%% ================================================================
% Concatenate all decision variables and constraints
w_nlp   = vertcat(w{:});
g_nlp   = vertcat(g{:});

n_vars  = length(w0);
n_constr = length(lbg);

fprintf('  NLP size: %d variables, %d constraints\n', n_vars, n_constr);
fprintf('  Expected memory: ~%.0f MB\n', n_vars * n_constr * 8 / 1e6 * 0.01);  % sparse

% NLP problem structure
nlp = struct('f', J, 'x', w_nlp, 'g', g_nlp);

% IPOPT options
opts = struct();
opts.ipopt.max_iter                = P.ocp.max_iter;
opts.ipopt.tol                     = P.ocp.tol;
opts.ipopt.constr_viol_tol         = P.ocp.constr_viol;
opts.ipopt.print_level             = 5;
opts.ipopt.linear_solver           = P.ocp.linear_solver;
opts.ipopt.warm_start_init_point   = 'yes';
opts.ipopt.mu_strategy             = 'adaptive';
opts.ipopt.nlp_scaling_method      = 'gradient-based';
opts.ipopt.honor_original_bounds   = 'yes';

% Additional CasADi options
opts.print_time = true;
opts.expand     = false;  % keep MX (faster for large problems)

% Create solver
fprintf('  Creating IPOPT solver...\n');
solver = nlpsol('mlts_transient', 'ipopt', nlp, opts);

% Solve
fprintf('  Solving NLP...\n');
tic;
solution = solver('x0', w0, 'lbx', lbw, 'ubx', ubw, 'lbg', lbg, 'ubg', ubg);
solve_time = toc;

% Extract solver statistics
stats = solver.stats();
fprintf('\n  ═══════════════════════════════════════\n');
fprintf('  IPOPT status: %s\n', stats.return_status);
fprintf('  Iterations:   %d\n', stats.iter_count);
fprintf('  Solve time:   %.1f s\n', solve_time);

%% ================================================================
%%  9. EXTRACT SOLUTION
%% ================================================================
w_opt = full(solution.x);

% Optimal lap time
sol.lap_time = w_opt(1);
fprintf('  LAP TIME:     %.3f s\n', sol.lap_time);
fprintf('  ═══════════════════════════════════════\n');

% Extract states and controls from the flat NLP vector
sol.tf = w_opt(1);
idx = 2;  % start after tf

% Initial state
sol.X0 = w_opt(idx:idx+nx-1);
idx = idx + nx;

sol.U = zeros(nu, N);
sol.X = zeros(nx, N+1);
sol.X(:,1) = sol.X0;

for k = 1:N
    % Control
    sol.U(:,k) = w_opt(idx:idx+nu-1);
    idx = idx + nu;
    
    % Collocation states (skip, only keep interval boundary states)
    idx = idx + d * nx;
    
    % State at next interval
    sol.X(:,k+1) = w_opt(idx:idx+nx-1);
    idx = idx + nx;
end

% Time grid
sol.t = linspace(0, sol.tf, N+1);
sol.dt = sol.tf / N;

% Derived quantities
sol.s = sol.X(1,:);
sol.n = sol.X(2,:);
sol.v_total = sqrt(sol.X(4,:).^2 + sol.X(5,:).^2);

% Solver info
info.status     = stats.return_status;
info.iterations = stats.iter_count;
info.solve_time = solve_time;
info.n_vars     = n_vars;
info.n_constr   = n_constr;
info.converged  = strcmp(stats.return_status, 'Solve_Succeeded') || ...
                  strcmp(stats.return_status, 'Solved_To_Acceptable_Level');

end


%% ================================================================
%%  HELPER FUNCTIONS
%% ================================================================

function [C, D, B] = collocation_coeff(d, tau)
% Compute collocation coefficient matrices for Radau IIA
%
% C(i,j): coefficient for derivative approximation
% D(j):   coefficient for continuity (endpoint evaluation)
% B(j):   quadrature weight
%
% tau: collocation points on (0, 1] (Radau: includes right endpoint)
%
% Source: Biegler [1], Ch. 10.3

% Augment with tau_0 = 0 (interval start)
tau_aug = [0, tau];
n = d + 1;

% Lagrange polynomial derivative matrix.
% Convention (matches the collocation loop above): C(basis, point), i.e.
%   C(j,i) = L_j'(tau_i)
% so that the loop's "sum_m C(m+1, j+1) * X_m" forms L_m'(tau_j)*X_m, the
% derivative of the interpolant at collocation point j. Building it as
% C(i,j) (point, basis) would transpose the matrix and enforce the WRONG
% collocation equations (C is not symmetric for Radau IIA).
C = zeros(n, n);
for j = 1:n
    % Construct Lagrange basis polynomial L_j
    poly_j = 1;
    for m = 1:n
        if m ~= j
            poly_j = conv(poly_j, [1, -tau_aug(m)]) / (tau_aug(j) - tau_aug(m));
        end
    end
    % Derivative of L_j
    dpoly_j = polyder(poly_j);

    % Evaluate at collocation points: row = basis j, col = point i
    for i = 1:n
        C(j,i) = polyval(dpoly_j, tau_aug(i));
    end
end

% Continuity coefficients (evaluate Lagrange basis at tau=1)
D = zeros(1, n);
for j = 1:n
    poly_j = 1;
    for m = 1:n
        if m ~= j
            poly_j = conv(poly_j, [1, -tau_aug(m)]) / (tau_aug(j) - tau_aug(m));
        end
    end
    D(j) = polyval(poly_j, 1.0);
end

% Quadrature weights (integral of Lagrange basis over [0,1])
B = zeros(1, n);
for j = 1:n
    poly_j = 1;
    for m = 1:n
        if m ~= j
            poly_j = conv(poly_j, [1, -tau_aug(m)]) / (tau_aug(j) - tau_aug(m));
        end
    end
    % Integrate polynomial from 0 to 1
    int_poly = polyint(poly_j);
    B(j) = polyval(int_poly, 1) - polyval(int_poly, 0);
end

end


function x0 = initial_state_guess(P, track)
% Generate initial state guess for warm-starting IPOPT
%
% Strategy: use quasi-steady-state values
%   - Start on centerline (n=0, xi=0)
%   - Moderate speed (~25 m/s average)
%   - Zero body motion
%   - Wheel spin consistent with speed
%   - Relaxation states at steady-state

v_guess = 25.0;  % m/s average speed estimate
omega_guess = v_guess / P.wheel.radius;

x0 = zeros(32, 1);
x0(1) = 0;             % s = 0 (start)
x0(2) = 0;             % n = 0 (centerline)
x0(3) = 0;             % xi = 0 (aligned)
x0(4) = v_guess;       % u = forward speed
x0(5) = 0;             % v = 0 (no lateral)
x0(6) = 0;             % r = 0 (no yaw)
x0(7) = 0;             % z_s = 0 (equilibrium)
x0(8) = 0;             % dz_s = 0
x0(9) = 0;             % phi = 0
x0(10) = 0;            % dphi = 0
x0(11) = 0;            % theta = 0
x0(12) = 0;            % dtheta = 0
x0(13:16) = 0;         % z_w = 0 (equilibrium)
x0(17:20) = 0;         % dz_w = 0
x0(21:24) = omega_guess;  % wheel spin
x0(25:28) = 0;         % kappa_t = 0 (no slip)
x0(29:32) = 0;         % alpha_t = 0 (no slip)

end


function lb = state_lower_bounds(P)
% Lower bounds for state vector
lb = zeros(32, 1);
lb(1) = 0;                   % s >= 0
lb(2) = -P.track.n_max;     % n bounded
lb(3) = -0.8;               % xi bounded
lb(4) = P.track.v_min;      % u > v_min (always moving forward)
lb(5) = -15;                % v (lateral)
lb(6) = -3;                 % r (yaw rate)
lb(7) = -0.05;              % z_s (heave)
lb(8) = -1.5;               % dz_s
lb(9) = -0.12;              % phi (roll ~7 deg max)
lb(10) = -3;                % dphi
lb(11) = -0.08;             % theta (pitch ~5 deg max)
lb(12) = -2;                % dtheta
lb(13:16) = -0.04;          % z_w
lb(17:20) = -2;             % dz_w
lb(21:24) = 5;              % omega (min wheel spin, avoid reverse)
lb(25:28) = -0.30;          % kappa_t (max braking slip)
lb(29:32) = -0.25;          % alpha_t (max slip angle ~14 deg)
end


function ub = state_upper_bounds(P)
% Upper bounds for state vector
ub = zeros(32, 1);
ub(1) = 2 * 4070;            % s (allow up to 2 laps for solver freedom)
ub(2) = P.track.n_max;
ub(3) = 0.8;
ub(4) = P.track.v_max;
ub(5) = 15;
ub(6) = 3;
ub(7) = 0.05;
ub(8) = 1.5;
ub(9) = 0.12;
ub(10) = 3;
ub(11) = 0.08;
ub(12) = 2;
ub(13:16) = 0.04;
ub(17:20) = 2;
ub(21:24) = 200;             % omega (max ~200 rad/s ≈ 237 km/h)
ub(25:28) = 0.30;
ub(29:32) = 0.25;
end


function u0 = control_initial_guess(P)
% Initial guess for controls
u0 = zeros(5, 1);
u0(1) = 0;       % delta = 0 (straight)
u0(2) = 0;       % T_FL = 0
u0(3) = 0;       % T_FR = 0
u0(4) = 200;     % T_RL = moderate drive torque
u0(5) = 200;     % T_RR = moderate drive torque
end


function lb = control_lower_bounds(P)
% Lower bounds for control vector
lb = zeros(5, 1);
lb(1) = -0.12;                       % delta (max steering ~7 deg)
lb(2) = -P.powertrain.T_brake_max * P.powertrain.brake_bias / 2;    % T_FL (brake only)
lb(3) = -P.powertrain.T_brake_max * P.powertrain.brake_bias / 2;    % T_FR (brake only)
lb(4) = -P.powertrain.T_brake_max * (1-P.powertrain.brake_bias) / 2; % T_RL (brake)
lb(5) = -P.powertrain.T_brake_max * (1-P.powertrain.brake_bias) / 2; % T_RR (brake)
end


function ub = control_upper_bounds(P)
% Upper bounds for control vector
ub = zeros(5, 1);
ub(1) = 0.12;   % delta
ub(2) = 0;      % T_FL = 0 (RWD: front wheels brake only)
ub(3) = 0;      % T_FR = 0 (RWD: front wheels brake only)
ub(4) = P.powertrain.T_drive_max / 2;  % T_RL (drive + brake)
ub(5) = P.powertrain.T_drive_max / 2;  % T_RR (drive + brake)
end
