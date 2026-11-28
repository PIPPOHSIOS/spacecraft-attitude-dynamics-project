clear;
clc;
close all;

% Check simulation runtime
simulation_time = tic;

%% Model parameters
% Simulation time step size
sim_step_size = 0.01;

% Earth mass
Mt = 5.972e24; % [kg]
% Gravitational constant
G = 6.67430e-11 / 1e9; % [km^3 / (kg s)]
% Gravitational parameter of the Earth
mu_E = G*Mt; % [km^3/s^2]
% Earth radius
R_E = astroConstants(23); % [km]
% Axial tilt of the Earth
epsilon = deg2rad(astroConstants(63));

% Date of the mission
epoch = datetime(2025, 9, 10, 0, 0, 0, 'TimeZone', 'UTC');

% Initial Greenwich meridian right ascension
alpha_G0 = greenwichSiderealTime(epoch);
% Earth rotation velocity about its axis
omega_E = 2*pi / (astroConstants(53)*3600); % [rad/s]

% Sun data
% 2025-Sep-10 00:00:00.0000, -1.469019512374413E+08,  3.062332268500203E+07,  1.327575127588435E+07
r_sun_N0 = [-1.469019512374413E+08,  3.062332268500203E+07,  1.327575127588435E+07]';
alpha_sun = atan2(r_sun_N0(2), r_sun_N0(1));
delta_sun = asin(r_sun_N0(3) / norm(r_sun_N0));
% Initial sun direction vector
S_N0 = r_sun_N0 / norm(r_sun_N0);
% Initial ecliptic latitude
beta_sun = asin(sin(delta_sun)*cos(epsilon) - cos(delta_sun)*sin(epsilon)*sin(alpha_sun));
% Initial ecliptic longitude
cos_lambda_sun = cos(delta_sun)*cos(alpha_sun)/cos(beta_sun);
sin_lambda_sun = (cos(delta_sun)*sin(alpha_sun)*cos(epsilon) + sin(delta_sun)*sin(epsilon))/cos(beta_sun);
lambda_sun = atan2(sin_lambda_sun, cos_lambda_sun);

% Semi-major axis
a = 7135;
% Constant altitude from semi-major axis (since the orbit is almost circular)
altitude = a - R_E; 
% Eccentricity
e = (0.00116 + 0.0025) / 2;
% Inclination
inc = deg2rad(98.445);
% RAAN
LTAN = 6; % 06:00 AM
Om = mod(alpha_sun + (LTAN - 12)*pi/12, 2*pi);
% Argument of pericenter
om = 0;
% Initial true anomaly
true_anomaly0 = 0;
% Period of the orbit
T = 2*pi * sqrt(a^3 / mu_E);
% Rotational rate of the orbit
mean_motion = 2*pi / T;
% Rotation matrix from perifocal frame to ECEI frame
R3_om = [cos(om), sin(om), 0;
    -sin(om), cos(om), 0;
    0, 0, 1];
R1_inc = [1, 0, 0;
    0, cos(inc), sin(inc);
    0, -sin(inc), cos(inc)];
R3_Om = [cos(Om), sin(Om), 0;
    -sin(Om), cos(Om), 0;
    0, 0, 1];
R_ECEI_PF = (R3_om * R1_inc * R3_Om)';

% Period of Earth's rotation around the Sun
T_S = 365*24*60*60; % [s] 1 year
mean_motion_S = 2*pi / T_S;
% Declination
epsilon = deg2rad(23.45);

% Box dimensions
BD_width = 0.8; % b [m]
BD_depth = 0.6; % a
BD_height = 0.6; % c
area_BD1 = BD_width*BD_height; % x normal
area_BD2 = BD_depth*BD_height; % y normal
area_BD3 = BD_width*BD_depth;  % z normal

% Mass of the spacecraft frame
m_BD = 120; % [kg]

% Solar panel dimensions
SP_width = 0.8; % b_p
SP_depth = 0.7; % c_p
area_SP = SP_width*SP_depth;
% Solar panel mass
m_SP = 5; % [kg]
% Compute center of mass position relative to the geometric center assuming
% the body is a homogeneous box, and the panels are flat planes
% Solar panels position from the geometric center
x_SP_GC = BD_depth/2 + SP_depth/2; % [m]
z_SP_GC = BD_height/2; % [m]
r_SP1_GC = [ x_SP_GC; 0; z_SP_GC];
r_SP2_GC = [-x_SP_GC; 0; z_SP_GC];

% Total mass
mass = m_BD + 2*m_SP; % [kg]

% Huygens-Steiner theorem to change the reference frame of an inertia
% matrix
inertia_shift = @(m, r) m * ((r.' * r) * eye(3) - (r * r.'));

% Center of mass position relative to the geometric center
r_com_GC = ((r_SP1_GC + r_SP2_GC)*m_SP) / mass;
r_GC_com = -r_com_GC; % Geometric center relative to center of mass

% Solar panels position wrt the center of mass
r_SP1 = r_GC_com + r_SP1_GC;
r_SP2 = r_GC_com + r_SP2_GC;

% Body position with respect to the center of mass
r_BD = r_GC_com;

% Body inertia matrix
Ix_BD = m_BD/12 * (BD_width^2 + BD_height^2);
Iy_BD = m_BD/12 * (BD_depth^2 + BD_height^2);
Iz_BD = m_BD/12 * (BD_width^2 + BD_depth^2);

% Inertia matrix of the body frame relative to the geometric center
I_BD_GC = diag([Ix_BD, Iy_BD, Iz_BD]);

% Solar panels inertia matrices
Ix_SP = m_SP/12 * (SP_width^2);
Iy_SP = m_SP/12 * (SP_depth^2);
Iz_SP = m_SP/12 * (SP_depth^2 + SP_width^2);
% Apply Huygens-Steiner theorem to compute the inertia matrix wrt to the
% geometric center of the body
% Panel 1 is in the y-positive axis and panel 2 is in the y-negative axis
I_SP1_GC = diag([Ix_SP, Iy_SP, Iz_SP]) + inertia_shift(m_SP, r_SP1_GC);
I_SP2_GC = diag([Ix_SP, Iy_SP, Iz_SP]) + inertia_shift(m_SP, r_SP2_GC);

% Compute total inertia matrix relative to the geometric center
I_GC = I_BD_GC + I_SP1_GC + I_SP2_GC;

% Apply Huygens-Steiner theorem to compute the total inertia matrix
% relative to center of mass
I = I_GC + inertia_shift(mass, r_GC_com);
Ix = I(1, 1);
Iy = I(2, 2);
Iz = I(3, 3);
I_inv = inv(I);

% Initial angular velocity [body frame]
wx0 = 1e-6; % [rad/s]
wy0 = 1e-6;
wz0 = mean_motion;
w0 = [wx0; wy0; wz0];

% Reaction wheel rotors initial velocity
wr_RW0 = [0; 0; 0; 0];

% Desired velocity
w_LN = [0; 0; mean_motion];

R3_theta0 = [cos(true_anomaly0), sin(true_anomaly0), 0;
    -sin(true_anomaly0), cos(true_anomaly0), 0;
    0, 0, 1];

% Initial reference attitude 
A_LN0 = R3_theta0 * R_ECEI_PF';
A_BN0 = A_LN0;
% A_BN0 = [cos(pi/3), sin(pi/3), 0;
%     -sin(pi/3), cos(pi/3), 0;
%     0, 0, 1];

% Get initial quaternion from initial DCM matrix
q_B40 = 0.5*sqrt(1 + A_BN0(1, 1) + A_BN0(2, 2) + A_BN0(3, 3));
q_B10 = 1/(4*q_B40) * (A_BN0(2, 3) - A_BN0(3, 2));
q_B20 = 1/(4*q_B40) * (A_BN0(3, 1) - A_BN0(1, 3));
q_B30 = 1/(4*q_B40) * (A_BN0(1, 2) - A_BN0(2, 1));
q_B0 = [q_B10; q_B20; q_B30; q_B40];

% Stability
Kroll = (Iz - Ix) / Iy; % Ky
Kyaw = (Iz - Iy) / Ix; % Kx
Kpitch = (Iy - Ix) / Iz; % Kz

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Solar radiation pressure perturbations %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Solar radiation intensity
F_S = 1358; % [W/m^2]
% Speed of light
c = 299792.458 * 1e3; % [km/s] --> [m/s]
% Solar radiation pressure at 1 AU
P_S = F_S / c; % [N/m^2]

% Radiation reflected by the Earth
% Computed using the geometric view-factor formula
earth_albedo = 0.3;
F_E_refl0 = earth_albedo*F_S;
F_E_refl = F_E_refl0 * (R_E / (R_E + altitude))^2;
P_E_refl = F_E_refl / c;

% Radiation emitted from the Earth at h = 0km
F_E_emit0 = 240;
% Use geometric view-factor formula to compute the radiation at mission 
% altitude
F_E_emit = F_E_emit0 * (R_E / (R_E + altitude))^2;
P_E_emit = F_E_emit / c;

% Earth radiation pressure
P_E = P_E_refl + P_E_emit;

% Faces normal matrix
N_B = [
    [+1,  0,  0]; % Body1
    [ 0, +1,  0]; % Body2
    [-1,  0,  0]; % Body3
    [ 0, -1,  0]; % Body4
    [ 0,  0, +1]; % Body5
    [ 0,  0, -1]; % Body6
    [ 0,  0, +1]; % Panel1
    [ 0,  0, -1]; % Panel2
    [ 0,  0, +1]; % Panel3
    [ 0,  0, -1]; % Panel4
]';

% Specular coefficient
rho_s = [
    0.5; % Body1
    0.5; % Body2
    0.5; % Body3
    0.5; % Body4
    0.5; % Body5
    0.5; % Body6
    0.1; % Panel1
    0.1; % Panel2
    0.1; % Panel3
    0.1; % Panel4
]';

% Diffuse coefficient
rho_d = [
    0.1; % Body1
    0.1; % Body2
    0.1; % Body3
    0.1; % Body4
    0.1; % Body5
    0.1; % Body6
    0.1; % Panel1
    0.1; % Panel2
    0.1; % Panel3
    0.1; % Panel4
]';

% Surface area
surf_area = [
    area_BD1; % Body1
    area_BD2; % Body2
    area_BD1; % Body3
    area_BD2; % Body4
    area_BD3; % Body5
    area_BD3; % Body6
    area_SP; % Panel1
    area_SP; % Panel2
    area_SP; % Panel3
    area_SP; % Panel4
]';

% Distance from the geometric center
r_F_GC = [
    [ BD_depth/2,     0,         0]; % Body1 [m]
    [    0,  BD_width/2,         0]; % Body2
    [-BD_depth/2,   0  ,         0]; % Body3
    [    0, -BD_width/2,         0]; % Body4
    [    0,     0,     BD_height/2]; % Body5
    [    0,     0,    -BD_height/2]; % Body6
    r_SP1_GC'; % Panel1
    r_SP1_GC'; % Panel2
    r_SP2_GC'; % Panel3
    r_SP2_GC'  % Panel4
]'; % [m]

% Distance from the center of mass
r_F = (r_GC_com + r_F_GC); % [m]

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Magnetic torque perturbations due to Earth's magnetic field %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Residual magnetic induction
j_B = [0.1; 0.1; 0.1];
magnetic_degree = 13; % 13 is the max

list_n = 0:1:magnetic_degree;
list_m = 0:1:magnetic_degree;

% IGRF 14th gen from:
% https://www.ncei.noaa.gov/products/international-geomagnetic-reference-field
gnm_raw = zeros(14, 14);
hnm_raw = zeros(14, 14);

% Read the input file
% Skip the first 4 lines (comments and headers)
opts = detectImportOptions('IGRF14coeffs.xlsx', 'NumHeaderLines', 4);
% opts.VariableNamingRule = 'preserve';  % Headers stay the same
data = readtable('IGRF14coeffs.xlsx', opts);

% Extract Degree (n), Order (m), Type (g/h), and 2025 values
coef_type = data{:, 1};  % 'g' or 'h'
n_vec = data{:, 2};      % Degree n
m_vec = data{:, 3};      % Order m
val_2025 = data{:, 29};  % Year 2025 column data (29)
val_SV = data{:, 30};    % Secular variation 2025-2020

% Convert mission epoch in decimal year for the magnetic model
start_of_year = dateshift(epoch, 'start', 'year');
% Compute the next year using calyears so that the denominator equals 366
% days for leap years
next_year = start_of_year + calyears(1);

decimal_year = year(epoch) + (epoch - start_of_year) / (next_year - start_of_year);

% Coefficients updated to mission epoch
val_epoch = val_2025 + (decimal_year - 2025) .* val_SV;

% Populate the matrices (Shift indices by +1 for 1-based MATLAB arrays)
for i = 1:length(val_epoch)
    row_idx = n_vec(i) + 1; % n=0 becomes row 1, n=13 becomes row 14
    col_idx = m_vec(i) + 1; % m=0 becomes col 1, m=13 becomes col 14

    if strcmp(coef_type{i}, 'g')
        gnm_raw(row_idx, col_idx) = val_epoch(i);
    elseif strcmp(coef_type{i}, 'h')
        hnm_raw(row_idx, col_idx) = val_epoch(i);
    end
end

% Get the coefficients based on the chosen order, and convert from nT to T
gnm = gnm_raw(1:magnetic_degree+1, 1:magnetic_degree+1) * 1e-9;
hnm = hnm_raw(1:magnetic_degree+1, 1:magnetic_degree+1) * 1e-9;

% Build the Legendre Polynomials recursively
Snm = zeros(magnetic_degree+1, magnetic_degree+1);
Knm = zeros(magnetic_degree+1, magnetic_degree+1);
Pnm = cell(magnetic_degree+1, magnetic_degree+1);
for n = 0:magnetic_degree
    if n == 0
        Snm(1, 1) = 1;
        Pnm{1, 1} = @(theta) ones(size(theta));
        continue;
    end

    for m = 0:n
        if m == 0
            Snm(n+1, m+1) = Snm(n-1+1, m+1) * (2*n - 1)/n;
        else % m >= 1
            delta_m = double(m == 1);
            Snm(n+1, m+1) = Snm(n+1, m-1+1) * sqrt((delta_m + 1)*(n - m + 1) / (n + m));
        end

        if n > 1
            Knm(n+1, m+1) = ((n - 1)^2 - m^2)/((2*n - 1)*(2*n - 3));
        end

        if n == m
            Pnm_prev = Pnm{n-1+1, m-1+1};
            Pnm{n+1, n+1} = @(theta) sin(theta).*Pnm_prev(theta);
        elseif n == 1 || n-1 == m
            Pnm_prev = Pnm{n-1+1, m+1};
            Pnm{n+1, m+1} = @(theta) (cos(theta).*Pnm_prev(theta));
        else % n >= 2 
            Pnm_prev1 = Pnm{n-1+1, m+1};
            Pnm_prev2 = Pnm{n-2+1, m+1};
            Knm_coeff = Knm(n+1, m+1);
            Pnm{n+1, m+1} = @(theta) (cos(theta).*Pnm_prev1(theta) ...
                - Knm_coeff.*Pnm_prev2(theta));
        end
    end
end

% Create a lookup table of the Schmidt quasi normalized associated Legendre
% Polynomials
Pnm_precision = 0.001; % [rad]
colatitude_lookup = linspace(0, pi, ceil(pi / Pnm_precision) + 1);
Pnm_lookup = zeros(magnetic_degree+1, magnetic_degree+1, length(colatitude_lookup));
dPnm_lookup = zeros(magnetic_degree+1, magnetic_degree+1, length(colatitude_lookup));

% Populate Pnm_lookup
for n = 0:magnetic_degree
    for m = 0:n
        Pnm_vals = Snm(n+1, m+1).*Pnm{n+1, m+1}(colatitude_lookup);
        Pnm_lookup(n+1, m+1, :) = Pnm_vals;
    end
end

% Populate dPnm_lookup analytically, the code is derived from 
% https://github.com/ancklo/ChaosMagPy/blob/master/chaosmagpy/model_utils.py#L900
for n = 1:magnetic_degree
    % m = 0 case
    dPnm_lookup(n+1, 1, :) = -sqrt(n * (n + 1) / 2) * Pnm_lookup(n+1, 2, :);

    % m = 1..n cases
    for m = 1:n
        c_minus = sqrt((n + m) * (n - m + 1));
        if m == 1
            c_minus = c_minus * sqrt(2); % Schmidt normalization factor for m = 0
        end
        term_minus = 0.5 * c_minus * Pnm_lookup(n+1, m, :);

        if m < n
            c_plus = sqrt((n - m) * (n + m + 1));
            term_plus = 0.5 * c_plus * Pnm_lookup(n+1, m+2, :);
        else
            term_plus = 0;
        end

        dPnm_lookup(n+1, m+1, :) = term_minus - term_plus;
    end
end

%%%%%%%%%%%%%%%%%%%
%%%   Sensors   %%%
%%%%%%%%%%%%%%%%%%%

% Randomize the RNG seed for non-reproducible sampling
rng('shuffle');

% 
% CubeSpace compact IR Earth Horizon Sensor (HS)

% Angles between the Earth's horizon and the LVLH frame
alpha_LE = pi - asin(R_E / (R_E + altitude));
beta_LE = alpha_LE;

% Accuracy (from datasheet) and standard deviation
HS = struct();
HS.accuracy = deg2rad(1); % 3-sigma
HS.sigma = HS.accuracy / 3;

HS.max_slew_rate = deg2rad(14); % [deg/s]

% Horizontal, vertical FOV
HS.FSR = deg2rad([90, 80]);
HS.FOV = HS.FSR / 2;

% Generate a uniformly random static bias in the range 
% [-bias_max_HS, bias_max_HS] (roll and pitch angles have their own 
% distinct biases).
% The function rand generates a number between [0, 1], so you need to 
% scale and shift the range to your needs, so the equation is:
% -bias_max_HS + 2*bias_max_HS * rand(2, 1)
HS.bias_max = deg2rad(0.2); % [deg]
HS.bias = (2*rand(2, 1) - 1) * HS.bias_max;

% White noise amplitude
HS.sigma_w_noise = deg2rad(0.15);
% White noise seed (one for roll and pitch)
HS.seed_sigma_w_noise = randi([0, 2^32], 2, 1);

% Brown noise amplitude
HS.sigma_b_noise = deg2rad(0.15);
% Brown noise seed 
HS.seed_sigma_b_noise = randi([0 2^32], 2, 1);

% Check if the RSS of the deviations is within the range defined by the
% accuracy of the sensor
HS.sigma_bias_max = HS.bias_max / sqrt(3);
if sqrt(HS.sigma_bias_max^2 + HS.sigma_w_noise^2 + HS.sigma_b_noise^2) > HS.sigma
    error("Accuracy RSS exceeds the accuracy reported on the datasheet of the horizon sensor");
end

% Quantization error
HS.quant = HS.FSR / 2^32;

% Sampling time (from datasheet)
HS.update_rate = 2; % [Hz]
HS.Ts = 1 / HS.update_rate;

% Misalignment euler angles
HS.theta_eps_max = deg2rad(0.1); % [deg]
% Generate uniformly random misalignment euler angles in the range +-0.1deg
HS.theta_eps = (2*rand(3, 1) - 1) * HS.theta_eps_max;
% I - [theta cross]
HS.A_eps = eye(3) - [0, -HS.theta_eps(3), HS.theta_eps(2);
    HS.theta_eps(3), 0, -HS.theta_eps(1);
    -HS.theta_eps(2), HS.theta_eps(1), 0];

% Non-orthogonality error (NOE)
% Cross axis error (CAE) that causes non-orthogonality
HS.CAE = 0.01; % = 1%
% Lower-triangular matrix with 1s on diagonal and small lower entries
HS.L_NOE = eye(3) + tril(HS.CAE * (2*rand(3)-1), -1);
% Symmetric matrix with 1s on diagonal and small symmetric off-diagonals
HS.S_NOE_raw = HS.CAE * (2*rand(3)-1);
HS.S_NOE = eye(3) + 0.5 * (HS.S_NOE_raw + HS.S_NOE_raw.');
% Non orthogonality matrix
HS.O_NOE = HS.L_NOE*HS.S_NOE;

% /////Sun sensor/////
% Accuracy (from datasheet) and standard deviation
SS = struct();
SS.accuracy = deg2rad(0.2); % 2-sigma
SS.sigma = SS.accuracy / 2;

SS.max_slew_rate = deg2rad(70); % [deg/s]

% Full scale range of the sensor
SS.FSR = deg2rad(166);
SS.FOV = SS.FSR / 2;

% Generate a uniformly random static bias in the range 
% [-bias_max, bias_max] (roll and pitch angles have their own 
% distinct biases).
% The function rand generates a number between [0, 1], so you need to 
% scale and shift the range to your needs, so the equation is:
% -bias_max + 2*bias_max * rand(2, 1)
SS.bias_max = deg2rad(0.04); % [deg]
SS.bias = (2*rand(2, 1) - 1) * SS.bias_max;

% White noise amplitude
SS.sigma_w_noise = deg2rad(0.04);
% White noise seed (one for roll and pitch)
SS.seed_sigma_w_noise = randi([0, 2^32], 2, 1);

% Brown noise amplitude
SS.sigma_b_noise = deg2rad(0.035);
% Brown noise seed 
SS.seed_sigma_b_noise = randi([0 2^32], 2, 1);

% Check if the RSS of the deviations is within the range defined by the
% accuracy of the sensor
SS.sigma_bias_max = SS.bias_max / sqrt(3);
if sqrt(SS.sigma_bias_max^2 + SS.sigma_w_noise^2 + SS.sigma_b_noise^2) > SS.sigma
    error("Accuracy RSS exceeds the accuracy reported on the datasheet of the Sun sensor");
end

% SCALE FACTOR ERROR
% Unavailable on datasheet, however an estimation is made according to
% FoV (+/-83° from axis) and possible error 0.2°
SS.SF = 0.2/83;

% Assuming that we have a 32bit resolution, my quantization error is a
% negligible angle (1e-8°)
% quantization of measure 
SS.quant = SS.FSR / 2^32; % in which 32 is bit number

% Sampling time (from datasheet)
SS.update_rate = 2; % [Hz]
SS.Ts = 1 / SS.update_rate;

% Misalignment euler angles
SS.theta_eps_max = deg2rad(0.1); % [deg]
% Generate uniformly random misalignment euler angles in the range +-0.1deg
SS.theta_eps = (2*rand(3, 1) - 1) * SS.theta_eps_max;
% I - [theta cross]
SS.A_eps = eye(3) - [0, -SS.theta_eps(3), SS.theta_eps(2);
    SS.theta_eps(3), 0, -SS.theta_eps(1);
    -SS.theta_eps(2), SS.theta_eps(1), 0];

% Non-orthogonality error (NOE)
% Cross axis error (CAE) that causes non-orthogonality
SS.CAE = 0.01; % = 1%
% Lower-triangular matrix with 1s on diagonal and small lower entries
SS.L_NOE = eye(3) + tril(SS.CAE * (2*rand(3)-1), -1);
% Symmetric matrix with 1s on diagonal and small symmetric off-diagonals
SS.S_NOE_raw = SS.CAE * (2*rand(3)-1);
SS.S_NOE = eye(3) + 0.5 * (SS.S_NOE_raw + SS.S_NOE_raw.');
% Non orthogonality matrix
SS.O_NOE = SS.L_NOE*SS.S_NOE;


%%%%%%%%%%%%%%%%%%%%%
%%%   Actuators   %%%
%%%%%%%%%%%%%%%%%%%%%

% Construct reaction wheels direction matrix
A_RW = 1/sqrt(3) * [1, -1, -1, 1;
    1, 1, -1, -1;
    1, 1, 1, 1];
% Pseudo inverse of the reaction wheels direction matrix
A_RW_pinv = pinv(A_RW);

Mc_RW = [0; 0; 0]; % [N m]

% RW150
% Rotor inertia from datasheets
Ir_RW = 1.592*10^-3; % [kg m^2]

% RW35
% Ir_RW = 1.9*10^-4;

%% Run the model
% Simulation options
sim_options.SolverType = 'Fixed-step';
sim_options.Solver = 'ode4';
sim_options.FixedStep = num2str(sim_step_size);
sim_options.StartTime = '0.0';
sim_options.StopTime = num2str(T);
out = sim("dyn_kin_env_model.slx", sim_options);

elapsed_time = toc(simulation_time);
fprintf('Elapsed time: %.4f seconds\n', elapsed_time);

%% Analyze the results
time = out.omega_B.Time';
omega_B = out.omega_B.Data';
omega_BL = out.omega_BL.Data';
h_RW = out.h_RW.Data';

q_B = out.q_B.Data';
A_BN = out.A_BN.Data;
A_LN = out.A_LN.Data;

r_N = out.r_N.Data';
S_B = out.S_B.Data';

M_GG = out.M_GG.Data';
M_SRP = out.M_SRP.Data';
M_MT = out.M_MT.Data';

% Get the angular momentum and kinetic energy from the results of the
% simulation
h_B = I * omega_B;
h_B_norm = vecnorm(h_B, 2, 1);

h_tot = I*omega_B + A_RW*h_RW;
h_tot_norm = vecnorm(h_tot, 2, 1);

T_B = 0.5 * sum(omega_B .* h_B, 1);
Ir_RW_inv = (1 / Ir_RW) * eye(4);
T_RW = 0.5 * sum((h_RW' * Ir_RW_inv) .* h_RW', 2)';
T_tot = T_B + T_RW;

% Normalization error of the quaternion
quaternion_norm_error = abs(vecnorm(q_B, 2, 1) - 1);

% Check the orthogonality of the A matrix
orthogonality_error = zeros(1, size(A_BN, 3));
for index = 1:size(A_BN, 3)
    A_BNi = A_BN(:, :, index);
    orthogonality_error(index) = norm(A_BNi' * A_BNi - eye(3), 'fro');
end

% Horizon sensor outputs
% Ideal measure
angles_HS = out.angles_HS.Data';
angles_HS_m = out.angles_HS_m.Data';
time_angles_HS_m = out.angles_HS_m.Time;

% Plot the results
% Plot angular velocity components in three different subplots, one for
% each component
figure;
subplot(3, 1, 1);
plot(time, omega_B(1, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('\omega_x [rad/s]');
title('Angular velocity component \omega_x');

subplot(3, 1, 2);
plot(time, omega_B(2, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('\omega_y [rad/s]');
title('Angular velocity component \omega_y');

subplot(3, 1, 3);
plot(time, omega_B(3, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('\omega_z [rad/s]');
title('Angular velocity component \omega_z');

% Check if angular momentum and kinetic energy are constants with a plot
figure;
plot(time, h_B_norm, 'LineWidth', 1.5);
grid on;
xlabel('t [s]');
ylabel('h_B [kg m^2/s]');
title('Body Angular momentum');

figure;
plot(time, h_tot_norm, 'LineWidth', 1.5);
grid on;
xlabel('t [s]');
ylabel('h [kg m^2/s]');
title('Total Angular momentum');

figure;
plot(time, T_tot, 'LineWidth', 1.5);
grid on;
xlabel('t [s]');
ylabel('T [J]');
title('Rotational kinetic energy');

% Plot the angle velocity error
figure;
subplot(3, 1, 1);
plot(time, omega_BL(1, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('\omega_{BL,x} [rad/s]');
title('Angular velocity component \omega_{BL,x}');

subplot(3, 1, 2);
plot(time, omega_BL(2, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('\omega_{BL,y} [rad/s]');
title('Angular velocity component \omega_{BL,y}');

subplot(3, 1, 3);
plot(time, omega_BL(3, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('\omega_{BL,z} [rad/s]');
title('Angular velocity component \omega_{BL,z}');

% Plot norm error of the quaternion
figure;
plot(time, quaternion_norm_error, 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('Quaternion norm error');
title('Quaternion normality error');

% Plot orthogonality error of the DCM
figure;
semilogy(time, orthogonality_error, 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('Orthogonality error');
title('DCM orthogonality error');

% Plot coefficients
figure;
plot(Kroll, Kyaw, 'ko', 'MarkerSize', 9, 'MarkerFaceColor', 'r');
text(Kroll+0.04, Kyaw, sprintf('(%.3f, %.3f)', Kroll, Kyaw));
hold on;
points = linspace(-1, 1, 100);
plot(points, points);
xline(0); yline(0);
xlim([-1 1]); ylim([-1 1]);
xticks(-1:0.2:1); yticks(-1:0.2:1);
axis square;
grid on;
xlabel('K_r');
ylabel('K_y');
title('Coefficient relationship K_r versus K_y');

% Plot Gravity gradient perturbations
figure;
subplot(3, 1, 1);
plot(time, M_GG(1, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('M_{GG,x} [N m]');
title('Gravity-gradient torque component M_{GG,x}');

subplot(3, 1, 2);
plot(time, M_GG(2, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('M_{GG,y} [N m]');
title('Gravity-gradient torque component M_{GG,y}');

subplot(3, 1, 3);
plot(time, M_GG(3, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('M_{GG,z} [N m]');
title('Gravity-gradient torque component M_{GG,z}');

% Plot Solar Radiation Pressure perturbations
figure;
subplot(3, 1, 1);
plot(time, M_SRP(1, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('M_{SRP,x} [N m]');
title('Solar-radiation-pressure torque component M_{SRP,x}');

subplot(3, 1, 2);
plot(time, M_SRP(2, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('M_{SRP,y} [N m]');
title('Solar-radiation-pressure torque component M_{SRP,y}');

subplot(3, 1, 3);
plot(time, M_SRP(3, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('M_{SRP,z} [N m]');
title('Solar-radiation-pressure torque component M_{SRP,z}');

% Plot magnetic torque perturbations
figure;
subplot(3, 1, 1);
plot(time, M_MT(1, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('M_{MT,x} [N m]');
title('Magnetic torque component M_{MT,x}');

subplot(3, 1, 2);
plot(time, M_MT(2, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('M_{MT,y} [N m]');
title('Magnetic torque component M_{MT,y}');

subplot(3, 1, 3);
plot(time, M_MT(3, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('M_{MT,z} [N m]');
title('Magnetic torque component M_{MT,z}');

% Plot the norm of each perturbation in a logarithmic graph
figure;
semilogy(time, vecnorm(M_GG, 2, 1), ...
    time, vecnorm(M_SRP, 2, 1), ...
    time, vecnorm(M_MT, 2, 1), ...
    'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('M [N m]');
ylim([1e-8 inf]);
legend('Gravity Gradient', 'Solar Radiation Pressure', 'Magnetic Torque');
title('Comparison of the perturbations');

% Comparison between GG and MT perturbations combined and and GG, MT, SRP
% combined
figure;
plot(time, vecnorm(M_GG + M_MT, 2, 1), ...
    time, vecnorm(M_GG + M_MT + M_SRP, 2, 1), ...
    'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('M [N m]');
legend('GG + MT', 'GG + MT + SRP');
title('Comparison of combined perturbations');

% Plot position vector, Sun direction, local and body frame in inertial frame
figure;
hold on;
plotOrbit(r_N, alpha_G0);

N_pts = size(r_N, 2);
idx_samples = unique(round([1, 0.25*N_pts, 0.5*N_pts, 0.75*N_pts]));

% Visual scale for arrows [km]
axis_scale = 0.20 * R_E;

% Sun direction arrow at starting position (unit vector scaled for visibility)
p0 = r_N(:, 1);
h_sun = quiver3(p0(1), p0(2), p0(3), ...
    S_N0(1)*axis_scale*1.5, S_N0(2)*axis_scale*1.5, S_N0(3)*axis_scale*1.5, ...
    0, 'Color', [0.95, 0.75, 0.0], 'LineWidth', 2.2, 'MaxHeadSize', 0.5);
text(p0(1) + S_N0(1)*axis_scale*1.6, ...
    p0(2) + S_N0(2)*axis_scale*1.6, ...
    p0(3) + S_N0(3)*axis_scale*1.6, 'Sun', ...
    'Color', [0.7, 0.5, 0.0], 'FontWeight', 'bold');

% Axis colors: X = red, Y = green, Z = blue
col_x = [0.85, 0.1, 0.1];
col_y = [0.1, 0.7, 0.1];
col_z = [0.1, 0.2, 0.85];

for k = 1:numel(idx_samples)
    idx = idx_samples(k);
    p = r_N(:, idx);

    % Body frame (solid arrows): columns of A_BN' are [x_B, y_B, z_B] in inertial frame
    R_NB = A_BN(:, :, idx)';
    bx = R_NB(:, 1) * axis_scale;
    by = R_NB(:, 2) * axis_scale;
    bz = R_NB(:, 3) * axis_scale;

    h_bx = quiver3(p(1), p(2), p(3), bx(1), bx(2), bx(3), 0, '-', 'Color', col_x, 'LineWidth', 1.6, 'MaxHeadSize', 0.4);
    h_by = quiver3(p(1), p(2), p(3), by(1), by(2), by(3), 0, '-', 'Color', col_y, 'LineWidth', 1.6, 'MaxHeadSize', 0.4);
    h_bz = quiver3(p(1), p(2), p(3), bz(1), bz(2), bz(3), 0, '-', 'Color', col_z, 'LineWidth', 1.6, 'MaxHeadSize', 0.4);

    % Local frame (dashed arrows): plotted only at starting point (idx == 1)
    if idx == 1
        R_NL = A_LN(:, :, 1)';
        lx = R_NL(:, 1) * (0.85 * axis_scale);
        ly = R_NL(:, 2) * (0.85 * axis_scale);
        lz = R_NL(:, 3) * (0.85 * axis_scale);

        h_lx = quiver3(p(1), p(2), p(3), lx(1), lx(2), lx(3), 0, '--', 'Color', col_x, 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
        h_ly = quiver3(p(1), p(2), p(3), ly(1), ly(2), ly(3), 0, '--', 'Color', col_y, 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
        h_lz = quiver3(p(1), p(2), p(3), lz(1), lz(2), lz(3), 0, '--', 'Color', col_z, 'LineWidth', 1.2, 'MaxHeadSize', 0.35);
    end

    text(p(1), p(2), p(3), sprintf('  t_%.0f', time(idx)), 'FontSize', 8);

    if k == 1
        leg_handles = [h_bx, h_by, h_bz, h_lx, h_sun];
        leg_labels  = {'Body X (solid)', 'Body Y (solid)', 'Body Z (solid)', 'Local frame at t_0 (dashed)', 'Sun direction'};
    end
end

legend(leg_handles, leg_labels, 'Location', 'best');
grid on;
axis equal;
xlabel('x_N [km]'); ylabel('y_N [km]'); zlabel('z_N [km]');
title('Orbit, Body Frame, Local Frame (t_0), and Sun Direction');
view(3);

% Plot sun direction in body frame
figure;
subplot(3, 1, 1);
plot(time, S_B(1, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('S_{B,x}');
title('Sun direction component S_{B,x}');

subplot(3, 1, 2);
plot(time, S_B(2, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('S_{B,y}');
title('Sun direction component S_{B,y}');

subplot(3, 1, 3);
plot(time, S_B(3, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('S_{B,z}');
title('Sun direction component S_{B,z}');

% Check Horizon sensor ideal measure against the modeled one
figure;
plot(time, angles_HS(1, :), ...
    time, angles_HS(2, :), 'LineWidth', 1.5);
hold on;
plot(time_angles_HS_m, angles_HS_m(1, :), ...
    time_angles_HS_m, angles_HS_m(2, :), 'LineWidth', 1.5);
grid on;
xlabel('Time [s]');
ylabel('Angle [rad]');
legend('Ideal roll', 'Ideal pitch', 'Measured roll', 'Measured pitch');
title('Horizon sensor ideal versus modelled measure');