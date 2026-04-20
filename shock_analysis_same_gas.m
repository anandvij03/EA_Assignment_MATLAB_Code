%% ========================================================================
%  SHOCK TUBE ANALYTICAL SOLVER — AIR/AIR
%  Facility: D = 50mm, Ld = 1.25m, Lr = 3.60m
%  Driver: Air | Driven: Air
%  Target: Ms = 2.0 to 3.0
%% ========================================================================

clc; clear; close all;

%% -----------------------------------------------------------------------
%  FACILITY AND GAS PARAMETERS
%% -----------------------------------------------------------------------

% Tube geometry
L_driver    = 1.25;
L_driven    = 3.60;
D           = 0.05;
x_diaphragm = 0;
x_end_wall  = L_driven;
x_driver_end = -L_driver;

% Driven gas: Air
gamma1 = 1.4;
R1     = 287;
T1     = 300;
P1     = 101325;
a1     = sqrt(gamma1 * R1 * T1);

% Driver gas: Air (same as driven)
gamma4 = 1.4;
R4     = 287;
T4     = 300;
P4_max = 150e5;
a4     = sqrt(gamma4 * R4 * T4);   % same as a1

%% -----------------------------------------------------------------------
%  MODULE 1: Normal Shock Relations (identical to He/Air version)
%% -----------------------------------------------------------------------

Ms_range = 2.0 : 0.1 : 3.0;

fprintf('=================================================================\n');
fprintf(' MODULE 1: Normal Shock Relations (Region 1 -> 2)\n');
fprintf('=================================================================\n');
fprintf('%6s %10s %10s %10s %10s %10s\n', ...
    'Ms', 'p2/p1', 'rho2/rho1', 'T2/T1', 'u2 (m/s)', 'a2 (m/s)');
fprintf('%s\n', repmat('-',1,58));

for Ms = Ms_range
    p2_p1     = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);
    rho2_rho1 = (gamma1+1)*Ms^2 / ((gamma1-1)*Ms^2 + 2);
    T2_T1     = p2_p1 / rho2_rho1;
    Vs        = Ms * a1;
    u2        = Vs * (1 - 1/rho2_rho1);
    T2        = T2_T1 * T1;
    a2        = sqrt(gamma1 * R1 * T2);
    fprintf('%6.1f %10.3f %10.3f %10.3f %10.2f %10.2f\n', ...
        Ms, p2_p1, rho2_rho1, T2_T1, u2, a2);
end

%% -----------------------------------------------------------------------
%  MODULE 2: Isentropic Expansion (Region 4 -> 3)
%  Driver is now air — a4 = a1
%% -----------------------------------------------------------------------

fprintf('\n=================================================================\n');
fprintf(' MODULE 2: Isentropic Expansion (Region 4 -> 3)\n');
fprintf('=================================================================\n');
fprintf('%6s %10s %10s %10s %10s %10s\n', ...
    'Ms', 'u3 (m/s)', 'p3/p4', 'T3/T4', 'a3 (m/s)', 'Fan tail spd');
fprintf('%s\n', repmat('-',1,62));

for Ms = Ms_range
    p2_p1     = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);
    rho2_rho1 = (gamma1+1)*Ms^2 / ((gamma1-1)*Ms^2 + 2);
    Vs        = Ms * a1;
    u2        = Vs * (1 - 1/rho2_rho1);
    p2        = p2_p1 * P1;

    u3 = u2;

    % P4 from air/air shock tube relation
    bracket = 1 - ((gamma4-1)*(a1/a4)*(p2_p1-1)) / ...
        sqrt(2*gamma1*(2*gamma1 + (gamma1+1)*(p2_p1-1)));
    P4_P1 = p2_p1 * bracket^(-2*gamma4/(gamma4-1));
    P4    = P4_P1 * P1;

    p3_p4  = p2 / P4;
    T3_T4  = p3_p4^((gamma4-1)/gamma4);
    T3     = T3_T4 * T4;
    a3     = sqrt(gamma4 * R4 * T3);
    fan_tail = u3 - a3;

    fprintf('%6.1f %10.2f %10.4f %10.4f %10.2f %10.2f\n', ...
        Ms, u3, p3_p4, T3_T4, a3, fan_tail);
end

%% -----------------------------------------------------------------------
%  MODULE 3: Shock Tube Relation — Air/Air
%  Note: a1/a4 = 1 since both gases are air at same T
%% -----------------------------------------------------------------------

fprintf('\n=================================================================\n');
fprintf(' MODULE 3: Required Driver Pressure Ratio P4/P1 — Air/Air\n');
fprintf('=================================================================\n');
fprintf('%6s %12s %12s %12s\n', 'Ms', 'P4/P1', 'P4 (bar)', 'P1 (bar)');
fprintf('%s\n', repmat('-',1,44));

P4_P1_vec = zeros(size(Ms_range));

for k = 1:length(Ms_range)
    Ms    = Ms_range(k);
    p2_p1 = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);

    % Air/Air: a1/a4 = 1, gamma4 = gamma1 = 1.4
    bracket = 1 - ((gamma4-1)*(a1/a4)*(p2_p1-1)) / ...
        sqrt(2*gamma1*(2*gamma1 + (gamma1+1)*(p2_p1-1)));
    P4_P1 = p2_p1 * bracket^(-2*gamma4/(gamma4-1));
    P4_P1_vec(k) = P4_P1;

    P4_bar = P4_P1 * P1 / 1e5;
    P1_bar = P1 / 1e5;

    fprintf('%6.1f %12.2f %12.3f %12.4f\n', Ms, P4_P1, P4_bar, P1_bar);
end

%% -----------------------------------------------------------------------
%  MODULE 4: Reflected Shock Relations (identical formulation)
%% -----------------------------------------------------------------------

fprintf('\n=================================================================\n');
fprintf(' MODULE 4: Reflected Shock Relations (Region 2 -> 5)\n');
fprintf('=================================================================\n');
fprintf('%6s %10s %10s %10s %12s\n', ...
    'Ms', 'p5/p2', 'p5/p1', 'T5/T1', 'Wr (m/s)');
fprintf('%s\n', repmat('-',1,52));

for Ms = Ms_range
    p2_p1     = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);
    rho2_rho1 = (gamma1+1)*Ms^2 / ((gamma1-1)*Ms^2 + 2);
    T2_T1     = p2_p1 / rho2_rho1;
    Vs        = Ms * a1;
    u2        = Vs * (1 - 1/rho2_rho1);
    T2        = T2_T1 * T1;
    a2        = sqrt(gamma1 * R1 * T2);

    p5_p2  = ((3*gamma1-1)*Ms^2 - 2*(gamma1-1)) / ...
              ((gamma1-1)*Ms^2 + 2);
    Mr_val = sqrt(((gamma1+1)*p5_p2 + (gamma1-1)) / (2*gamma1));
    Wr     = u2 - Mr_val * a2;

    rho5_rho2 = ((gamma1+1)*p5_p2 + (gamma1-1)) / ...
                ((gamma1-1)*p5_p2 + (gamma1+1));
    T5_T2 = p5_p2 / rho5_rho2;
    T5_T1 = T5_T2 * T2_T1;
    p5_p1 = p5_p2 * p2_p1;

    fprintf('%6.1f %10.3f %10.3f %10.3f %12.2f\n', ...
        Ms, p5_p2, p5_p1, T5_T1, Wr);
end

%% -----------------------------------------------------------------------
%  MODULE 5: x-t DIAGRAM — Air/Air
%% -----------------------------------------------------------------------

Ms_user = input('Enter Mach number to plot (2.0 to 3.0): ');
if Ms_user < 2.0 || Ms_user > 3.0
    error('Mach number must be between 2.0 and 3.0');
end

fprintf('\n Generating x-t diagram for Ms = %.1f (Air/Air)...\n', Ms_user);

Ms = Ms_user;

p2_p1     = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);
rho2_rho1 = (gamma1+1)*Ms^2 / ((gamma1-1)*Ms^2 + 2);
T2_T1     = p2_p1 / rho2_rho1;
Vs        = Ms * a1;
u2        = Vs * (1 - 1/rho2_rho1);
T2        = T2_T1 * T1;
a2        = sqrt(gamma1 * R1 * T2);

bracket = 1 - ((gamma4-1)*(a1/a4)*(p2_p1-1)) / ...
    sqrt(2*gamma1*(2*gamma1 + (gamma1+1)*(p2_p1-1)));
P4_P1 = p2_p1 * bracket^(-2*gamma4/(gamma4-1));
P4    = P4_P1 * P1;
p3_p4 = (p2_p1 * P1) / P4;
T3_T4 = p3_p4^((gamma4-1)/gamma4);
T3    = T3_T4 * T4;
a3    = sqrt(gamma4 * R4 * T3);

fan_head = -a4;
fan_tail = u2 - a3;

p5_p2  = ((3*gamma1-1)*Ms^2 - 2*(gamma1-1)) / ...
          ((gamma1-1)*Ms^2 + 2);
Mr_val = sqrt(((gamma1+1)*p5_p2 + (gamma1-1)) / (2*gamma1));
Wr     = u2 - Mr_val * a2;

t_shock_end = L_driven / Vs;
t_cs_end    = L_driven / u2;
t_max       = t_cs_end * 1.4;
t_vec       = linspace(0, t_max, 500);

figure('Name', sprintf('x-t Diagram | Air/Air | Ms = %.1f', Ms_user), ...
    'Position', [100 100 900 650]);
hold on; grid on; box on;

% Incident shock
x_shock = Vs .* t_vec;
valid   = x_shock <= L_driven;
p1h = plot(x_shock(valid)*100, t_vec(valid)*1e3, 'b-', 'LineWidth', 2.0);

% Contact surface
x_cs  = u2 .* t_vec;
valid = x_cs <= L_driven & x_cs >= 0;
p2h = plot(x_cs(valid)*100, t_vec(valid)*1e3, 'r--', 'LineWidth', 1.8);

% Expansion fan head
x_fh  = fan_head .* t_vec;
valid = x_fh >= x_driver_end;
p3h = plot(x_fh(valid)*100, t_vec(valid)*1e3, 'm:', 'LineWidth', 1.5);

% Expansion fan tail
x_ft  = fan_tail .* t_vec;
valid = x_ft >= x_driver_end & x_ft <= L_driven;
plot(x_ft(valid)*100, t_vec(valid)*1e3, 'm:', 'LineWidth', 1.5);

% Reflected shock
t_refl = t_vec(t_vec >= t_shock_end);
x_refl = L_driven + Wr .* (t_refl - t_shock_end);
valid  = x_refl >= 0 & x_refl <= L_driven;
plot(x_refl(valid)*100, t_refl(valid)*1e3, 'b-', 'LineWidth', 2.0);

% Test time window
t_test = [t_shock_end, min(t_cs_end, t_max)] * 1e3;
p6h = plot([L_driven, L_driven]*100, t_test, 'g-', 'LineWidth', 5.0);

% Boundary lines
xline(0,               'k--', 'Diaphragm',   'LineWidth', 1.5, ...
    'LabelVerticalAlignment', 'bottom');
xline(L_driven*100,    'k-',  'End Wall',    'LineWidth', 1.5, ...
    'LabelVerticalAlignment', 'bottom');
xline(x_driver_end*100,'k-',  'Driver End',  'LineWidth', 1.5, ...
    'LabelVerticalAlignment', 'bottom');

% Region labels
% text(-10,  0.3,             '{\bf Region 4}', 'FontSize', 10);
% text(-8,   t_max*1e3*0.6,   '{\bf Region 3}', 'FontSize', 10);
% text(5,    0.3,             '{\bf Region 1}', 'FontSize', 10);
% text(10,   t_max*1e3*0.55,  '{\bf Region 2}', 'FontSize', 10);
% text(33,   t_max*1e3*0.88,  '{\bf Region 5}', 'FontSize', 10);

legend([p1h, p2h, p3h, p6h], ...
    {'Incident / Reflected Shock', ...
     'Contact Surface', ...
     'Expansion Fan', ...
     'Test Time Window'}, ...
    'Location', 'northwest', 'FontSize', 10);

xlabel('Position x (cm)', 'FontSize', 13);
ylabel('Time t (ms)',      'FontSize', 13);
title(sprintf('x-t Diagram — Ms = %.1f | Air/Air | D = 50 mm', Ms_user), ...
    'FontSize', 14, 'FontWeight', 'bold');

xlim([x_driver_end*100, L_driven*100]);
ylim([0, t_max*1e3]);

%% -----------------------------------------------------------------------
%  MODULE 6: Test Time Estimation
%% -----------------------------------------------------------------------

fprintf('\n=================================================================\n');
fprintf(' MODULE 6: Test Time Estimation — Air/Air\n');
fprintf('=================================================================\n');
fprintf('%6s %14s %14s %14s\n', ...
    'Ms', 't_ideal (ms)', 't_Mirels (ms)', 'Reduction (%)');
fprintf('%s\n', repmat('-',1,52));

for Ms = Ms_range
    p2_p1     = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);
    rho2_rho1 = (gamma1+1)*Ms^2 / ((gamma1-1)*Ms^2 + 2);
    Vs        = Ms * a1;
    u2        = Vs * (1 - 1/rho2_rho1);

    t_shock   = L_driven / Vs;
    t_cs      = L_driven / u2;
    t_ideal   = (t_cs - t_shock) * 1e3;

    BL_reduction = 0.45;
    t_mirels     = t_ideal * (1 - BL_reduction);

    fprintf('%6.1f %14.3f %14.3f %14.1f\n', ...
        Ms, t_ideal, t_mirels, BL_reduction*100);
end

fprintf('\n Note: Air/Air requires significantly higher P4/P1 than He/Air\n');
fprintf(' for the same Ms. Compare Module 3 outputs between both versions.\n');
fprintf('=================================================================\n');


%% -----------------------------------------------------------------------
%  MODULE 7: ENERGY AND EFFICIENCY ANALYSIS
%% -----------------------------------------------------------------------

fprintf('\n=================================================================\n');
fprintf(' MODULE 7: Energy and Efficiency Analysis\n');
fprintf('=================================================================\n');
fprintf('%6s %12s %12s %12s %12s\n', ...
    'Ms', 'P4 (bar)', 'E_avail (kJ)', 'E2 (kJ)', 'Eff (%)');
fprintf('%s\n', repmat('-',1,62));

% Geometry
A = pi * (D/2)^2;                 % Cross-sectional area
V_driver = A * L_driver;          % Driver volume

% Air properties
cv = R1 / (gamma1 - 1);           % Specific heat at constant volume
rho1 = P1 / (R1 * T1);            % Initial density

for Ms = Ms_range

    % --- Region 2 (shock relations) ---
    p2_p1     = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);
    rho2_rho1 = (gamma1+1)*Ms^2 / ((gamma1-1)*Ms^2 + 2);
    T2_T1     = p2_p1 / rho2_rho1;

    Vs = Ms * a1;
    u2 = Vs * (1 - 1/rho2_rho1);

    T2 = T2_T1 * T1;
    rho2 = rho2_rho1 * rho1;

    % --- Driver pressure ---
    bracket = 1 - ((gamma4-1)*(a1/a4)*(p2_p1-1)) / ...
        sqrt(2*gamma1*(2*gamma1 + (gamma1+1)*(p2_p1-1)));

    P4_P1 = p2_p1 * bracket^(-2*gamma4/(gamma4-1));
    P4 = P4_P1 * P1;

    P3 = p2_p1 * P1;   % contact surface pressure

    % --- Available energy (isentropic expansion) ---
    E_available = (P4 * V_driver / (gamma4 - 1)) * ...
        (1 - (P3/P4)^((gamma4-1)/gamma4));

    % --- Test time ---
    t_shock = L_driven / Vs;
    t_cs    = L_driven / u2;
    t_test  = (t_cs - t_shock);

    % Apply Mirels correction (~45%)
    t_test = t_test * 0.55;

    % --- Region 2 volume ---
    V2 = A * (Vs - u2) * t_test;

    % --- Useful energy in shocked gas ---
    E2 = rho2 * V2 * ( cv*(T2 - T1) + 0.5*u2^2 );

    % --- Efficiency ---
    eta = (E2 / E_available) * 100;

    fprintf('%6.1f %12.2f %12.2f %12.2f %12.2f\n', ...
        Ms, P4/1e5, E_available/1000, E2/1000, eta);

end

fprintf('=================================================================\n');

%% -----------------------------------------------------------------------
%  DESIGN POINT OUTPUT (Ms = 3.0)
%% -----------------------------------------------------------------------

%Ms = 3.0;

p2_p1     = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);
rho2_rho1 = (gamma1+1)*Ms^2 / ((gamma1-1)*Ms^2 + 2);
T2_T1     = p2_p1 / rho2_rho1;

Vs = Ms * a1;                          % Shock speed
u2 = Vs * (1 - 1/rho2_rho1);           % Particle velocity

fprintf('\n=================================================================\n');
fprintf(' DESIGN POINT RESULTS (for chosen Ms)\n');
fprintf('=================================================================\n');
fprintf('Shock Speed (U_s)       = %.2f m/s\n', Vs);
fprintf('Particle Velocity (u_2) = %.2f m/s\n', u2);
fprintf('Pressure Ratio (P2/P1)  = %.2f\n', p2_p1);
fprintf('=================================================================\n');


%% -----------------------------------------------------------------------
%  MODULE 8: ANALYTICAL RESULT PLOTS
%% -----------------------------------------------------------------------

fprintf('\n Generating plots for analytical results...\n');

% Preallocate
P4_bar_vec = zeros(size(Ms_range));
Eavail_vec = zeros(size(Ms_range));
E2_vec     = zeros(size(Ms_range));
eta_vec    = zeros(size(Ms_range));

% Geometry
A = pi * (D/2)^2;
V_driver = A * L_driver;

cv = R1 / (gamma1 - 1);
rho1 = P1 / (R1 * T1);

for k = 1:length(Ms_range)

    Ms = Ms_range(k);

    % --- Region 2 ---
    p2_p1     = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);
    rho2_rho1 = (gamma1+1)*Ms^2 / ((gamma1-1)*Ms^2 + 2);
    T2_T1     = p2_p1 / rho2_rho1;

    Vs = Ms * a1;
    u2 = Vs * (1 - 1/rho2_rho1);

    T2   = T2_T1 * T1;
    rho2 = rho2_rho1 * rho1;

    % --- Driver pressure ---
    bracket = 1 - ((gamma4-1)*(a1/a4)*(p2_p1-1)) / ...
        sqrt(2*gamma1*(2*gamma1 + (gamma1+1)*(p2_p1-1)));

    P4_P1 = p2_p1 * bracket^(-2*gamma4/(gamma4-1));
    P4 = P4_P1 * P1;

    % --- Energy ---
    P3 = p2_p1 * P1;

    E_available = (P4 * V_driver / (gamma4 - 1)) * ...
        (1 - (P3/P4)^((gamma4-1)/gamma4));

    % Test time
    t_shock = L_driven / Vs;
    t_cs    = L_driven / u2;
    t_test  = (t_cs - t_shock) * 0.55;

    V2 = A * (Vs - u2) * t_test;

    E2 = rho2 * V2 * ( cv*(T2 - T1) + 0.5*u2^2 );

    eta = (E2 / E_available) * 100;

    % Store
    P4_bar_vec(k) = P4 / 1e5;
    Eavail_vec(k) = E_available / 1000;
    E2_vec(k)     = E2 / 1000;
    eta_vec(k)    = eta;

end

%% ------------------ PLOT 1: P4 vs Ms ------------------
figure;
plot(Ms_range, P4_bar_vec, 'LineWidth', 2);
grid on;
xlabel('Shock Mach Number (M_s)');
ylabel('Driver Pressure P_4 (bar)');
title('Driver Pressure Requirement vs Mach Number');

%% ------------------ PLOT 2: Efficiency vs Ms ------------------
figure;
plot(Ms_range, eta_vec, 'LineWidth', 2);
grid on;
xlabel('Shock Mach Number (M_s)');
ylabel('Efficiency (%)');
title('Energy Efficiency vs Mach Number');

%% ------------------ OPTIONAL: Energy Plot ------------------
figure;
plot(Ms_range, Eavail_vec, 'LineWidth', 2); hold on;
plot(Ms_range, E2_vec, 'LineWidth', 2);
grid on;
xlabel('Shock Mach Number (M_s)');
ylabel('Energy (kJ)');
title('Energy Comparison vs Mach Number');
legend('Available Energy', 'Useful Energy (Region 2)');