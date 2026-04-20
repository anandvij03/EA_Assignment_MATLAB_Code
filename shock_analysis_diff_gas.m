%% ========================================================================
%  SHOCK TUBE ANALYTICAL SOLVER
%  Facility: D = 50mm, Ld = 1.25m, Lr = 3.60m
%  Driver: Helium | Driven: Air
%  Target: Ms = 2.0 to 3.0
%
%  Modules:
%    1. Normal Shock Relations        (Regions 1 -> 2)
%    2. Isentropic Expansion          (Regions 4 -> 3)
%    3. Shock Tube Relation           (P4/P1 for target Ms)
%    4. Reflected Shock Relations     (Regions 2 -> 5)
%    5. x-t Diagram
%    6. Test Time Estimation
%
%  Reference: Cite as [Your Name], GitHub, [Year]
%% ========================================================================

clc; clear; close all;

%% -----------------------------------------------------------------------
%  FACILITY AND GAS PARAMETERS
%% -----------------------------------------------------------------------

% Tube geometry
L_driver  = 1.25;   % Driver length [m]
L_driven  = 3.60;   % Driven length [m]
D         = 0.05;   % Internal diameter [m]

% Diaphragm at x = 0; driver occupies x < 0, driven x > 0
x_diaphragm = 0;
x_end_wall  = L_driven;       % Right end wall [m]
x_driver_end = -L_driver;     % Left (closed) end of driver [m]

% Driven gas: Air
gamma1 = 1.4;
R1     = 287;       % J/kg/K
T1     = 300;       % Initial temperature [K]
P1     = 10000;     % Initial driven pressure [Pa] (~0.1 bar, typical fill)
a1     = sqrt(gamma1 * R1 * T1);   % Speed of sound, Region 1

% Driver gas: Helium
gamma4 = 5/3;
R4     = 2077;      % J/kg/K
T4     = 300;       % Initial temperature [K]
P4_max = 150e5;     % Max driver pressure [Pa] = 150 bar
a4     = sqrt(gamma4 * R4 * T4);   % Speed of sound, Region 4

% Mach number sweep
Ms_range = 2.0 : 0.1 : 3.0;

%% -----------------------------------------------------------------------
%  MODULE 1: NORMAL SHOCK RELATIONS (Region 1 -> 2)
%  Incident shock moving into undisturbed air (Region 1)
%% -----------------------------------------------------------------------

fprintf('=================================================================\n');
fprintf(' MODULE 1: Normal Shock Relations (Region 1 -> 2)\n');
fprintf('=================================================================\n');
fprintf('%6s %10s %10s %10s %10s %10s\n', ...
    'Ms', 'p2/p1', 'rho2/rho1', 'T2/T1', 'u2 (m/s)', 'a2 (m/s)');
fprintf('%s\n', repmat('-',1,58));

for Ms = Ms_range
    % Pressure ratio
    p2_p1 = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);

    % Density ratio
    rho2_rho1 = (gamma1+1)*Ms^2 / ((gamma1-1)*Ms^2 + 2);

    % Temperature ratio
    T2_T1 = p2_p1 / rho2_rho1;

    % Post-shock velocity (lab frame)
    Vs = Ms * a1;
    u2 = Vs * (1 - 1/rho2_rho1);

    % Speed of sound in Region 2
    T2 = T2_T1 * T1;
    a2 = sqrt(gamma1 * R1 * T2);

    fprintf('%6.1f %10.3f %10.3f %10.3f %10.2f %10.2f\n', ...
        Ms, p2_p1, rho2_rho1, T2_T1, u2, a2);
end

%% -----------------------------------------------------------------------
%  MODULE 2: ISENTROPIC EXPANSION (Region 4 -> 3)
%  Expansion fan propagates leftward into driver (Helium)
%  Matching condition: u3 = u2, p3 = p2
%% -----------------------------------------------------------------------

fprintf('\n=================================================================\n');
fprintf(' MODULE 2: Isentropic Expansion (Region 4 -> 3)\n');
fprintf('=================================================================\n');
fprintf('%6s %10s %10s %10s %10s %10s\n', ...
    'Ms', 'u3 (m/s)', 'p3/p4', 'T3/T4', 'a3 (m/s)', 'Fan tail spd');
fprintf('%s\n', repmat('-',1,62));

for Ms = Ms_range
    % Get u2 and p2 from Module 1
    p2_p1   = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);
    rho2_rho1 = (gamma1+1)*Ms^2 / ((gamma1-1)*Ms^2 + 2);
    Vs      = Ms * a1;
    u2      = Vs * (1 - 1/rho2_rho1);
    p2      = p2_p1 * P1;

    % Contact surface matching: u3 = u2, p3 = p2
    u3 = u2;

    % From isentropic relation: u3 = (2*a4)/(gamma4-1) * (1 - (p3/p4)^(...))
    % Solve for p3/p4 given u3
    % u3 = (2*a4/(gamma4-1)) * [1 - (p3/p4)^((gamma4-1)/(2*gamma4))]
    % Rearranging:
    % (p3/p4)^((gamma4-1)/(2*gamma4)) = 1 - u3*(gamma4-1)/(2*a4)
    exp_factor = (gamma4-1) / (2*gamma4);

    % Need P4 from shock tube relation (use Module 3 result inline)
    % For now compute P4 from the full shock tube relation
    P4_P1 = p2_p1 * (1 - (gamma4-1)*(a1/a4)*(p2_p1-1) / ...
        sqrt(2*gamma1*(2*gamma1 + (gamma1+1)*(p2_p1-1))))^(-2*gamma4/(gamma4-1));
    P4 = P4_P1 * P1;

    p3_p4 = (p2 / P4);

    % Temperature ratio from isentropic
    T3_T4 = p3_p4^((gamma4-1)/gamma4);
    T3    = T3_T4 * T4;
    a3    = sqrt(gamma4 * R4 * T3);

    % Expansion fan head speed (leftward, into Region 4)
    fan_head = -a4;   % moves left at a4

    % Expansion fan tail speed (leftward, slower)
    fan_tail = u3 - a3;   % can be positive or negative

    fprintf('%6.1f %10.2f %10.4f %10.4f %10.2f %10.2f\n', ...
        Ms, u3, p3_p4, T3_T4, a3, fan_tail);
end

%% -----------------------------------------------------------------------
%  MODULE 3: SHOCK TUBE RELATION (P4/P1 for target Ms)
%% -----------------------------------------------------------------------

fprintf('\n=================================================================\n');
fprintf(' MODULE 3: Required Driver Pressure Ratio P4/P1\n');
fprintf('=================================================================\n');
fprintf('%6s %12s %12s %12s\n', 'Ms', 'P4/P1', 'P4 (bar)', 'P1 (bar)');
fprintf('%s\n', repmat('-',1,44));

P4_P1_vec = zeros(size(Ms_range));

for k = 1:length(Ms_range)
    Ms    = Ms_range(k);
    p2_p1 = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);

    % Full shock tube relation (He driver, air driven)
    bracket = 1 - ((gamma4-1)*(a1/a4)*(p2_p1-1)) / ...
        sqrt(2*gamma1*(2*gamma1 + (gamma1+1)*(p2_p1-1)));

    P4_P1 = p2_p1 * bracket^(-2*gamma4/(gamma4-1));
    P4_P1_vec(k) = P4_P1;

    P4_bar = P4_P1 * P1 / 1e5;
    P1_bar = P1 / 1e5;

    fprintf('%6.1f %12.2f %12.3f %12.4f\n', Ms, P4_P1, P4_bar, P1_bar);
end

%% -----------------------------------------------------------------------
%  MODULE 4: REFLECTED SHOCK RELATIONS (Region 2 -> 5)
%% -----------------------------------------------------------------------

fprintf('\n=================================================================\n');
fprintf(' MODULE 4: Reflected Shock Relations (Region 2 -> 5)\n');
fprintf('=================================================================\n');
fprintf('%6s %10s %10s %10s %12s\n', ...
    'Ms', 'p5/p2', 'p5/p1', 'T5/T1', 'Wr (m/s)');
fprintf('%s\n', repmat('-',1,52));

for Ms = Ms_range
    % Region 2 properties
    p2_p1     = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);
    rho2_rho1 = (gamma1+1)*Ms^2 / ((gamma1-1)*Ms^2 + 2);
    T2_T1     = p2_p1 / rho2_rho1;
    Vs        = Ms * a1;
    u2        = Vs * (1 - 1/rho2_rho1);
    T2        = T2_T1 * T1;
    a2        = sqrt(gamma1 * R1 * T2);

    % Reflected shock Mach number (shock moves into Region 2 gas)
    % Mr satisfies: u2 = (Wr + Vs_r) where Vs_r is reflected shock speed
    % Use the relation for reflected shock in terms of Ms:
    Mr = sqrt( ((gamma1+1)*Ms^2 + 2*(gamma1-1)*Ms^2 - 2) / ...
               (2*gamma1*Ms^2 - (gamma1-1)) * ...
               ((gamma1-1)*Ms^2 + 2) / (2*(gamma1+1)) + 1);

    % More standard: solve from p5/p2
    % p5/p2 = (2*gamma*Mr^2 - (gamma-1))/(gamma+1)
    % where Mr = (Wr - u2)/a2, Wr = reflected shock speed (leftward, so negative)
    % Use iterative approach or direct formula:
    % p5/p2 = (3*gamma-1)/(gamma+1) * Ms^2_eff ... use standard result:

    % Direct formula (Gaydon & Hurle):
    p5_p2 = (2*gamma1*(2*Ms^2 - 1) + 3 - gamma1) / (gamma1+1);
    % More accurate:
    p5_p2 = ( (3*gamma1-1)*Ms^2 - 2*(gamma1-1) ) / ...
            ( (gamma1-1)*Ms^2 + 2 );

    p5_p1 = p5_p2 * p2_p1;

    % Temperature ratio T5/T1
    rho5_rho2 = ( (gamma1+1)*p5_p2 + (gamma1-1) ) / ...
                ( (gamma1-1)*p5_p2 + (gamma1+1) );
    T5_T2 = p5_p2 / rho5_rho2;
    T5_T1 = T5_T2 * T2_T1;

    % Reflected shock speed in lab frame
    % In frame of Region 2 gas, reflected shock moves at Mr*a2
    % Wr (lab frame, leftward) = u2 - Mr*a2  ... need Mr
    Mr_val = sqrt( ((gamma1+1)*p5_p2 + (gamma1-1)) / (2*gamma1) );
    Wr = u2 - Mr_val * a2;   % negative = leftward

    fprintf('%6.1f %10.3f %10.3f %10.3f %12.2f\n', ...
        Ms, p5_p2, p5_p1, T5_T1, Wr);
end

%% -----------------------------------------------------------------------
%  MODULE 5: x-t DIAGRAM
%% -----------------------------------------------------------------------

fprintf('\n Generating x-t diagram...\n');

% Select two representative Mach numbers for plotting
Ms_plot = [2.0, 3.0];
colors  = {'b', 'r'};
t_max   = (L_driven / (2.0 * a1)) * 1.8;   % generous time window [s]

figure('Name','x-t Diagram','Position',[100 100 900 650]);
hold on; grid on; box on;

for idx = 1:length(Ms_plot)
    Ms  = Ms_plot(idx);
    col = colors{idx};

    % --- Wave speeds ---
    p2_p1     = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);
    rho2_rho1 = (gamma1+1)*Ms^2 / ((gamma1-1)*Ms^2 + 2);
    T2_T1     = p2_p1 / rho2_rho1;
    Vs        = Ms * a1;
    u2        = Vs * (1 - 1/rho2_rho1);
    T2        = T2_T1 * T1;
    a2        = sqrt(gamma1 * R1 * T2);

    % P4 from shock tube relation
    bracket = 1 - ((gamma4-1)*(a1/a4)*(p2_p1-1)) / ...
        sqrt(2*gamma1*(2*gamma1 + (gamma1+1)*(p2_p1-1)));
    P4_P1 = p2_p1 * bracket^(-2*gamma4/(gamma4-1));
    P4    = P4_P1 * P1;
    p3_p4 = (p2_p1 * P1) / P4;
    T3_T4 = p3_p4^((gamma4-1)/gamma4);
    T3    = T3_T4 * T4;
    a3    = sqrt(gamma4 * R4 * T3);

    fan_head = -a4;        % leftward
    fan_tail = u2 - a3;    % leftward (negative)

    % Reflected shock
    p5_p2  = ( (3*gamma1-1)*Ms^2 - 2*(gamma1-1) ) / ...
             ( (gamma1-1)*Ms^2 + 2 );
    Mr_val = sqrt( ((gamma1+1)*p5_p2 + (gamma1-1)) / (2*gamma1) );
    Wr     = u2 - Mr_val * a2;

    % --- Time of shock reaching end wall ---
    t_shock_end = L_driven / Vs;

    % --- Time vectors ---
    t_vec = linspace(0, t_max, 500);

    % Incident shock: x = Vs * t
    x_shock = Vs .* t_vec;
    valid   = x_shock <= L_driven;
    plot(x_shock(valid)*100, t_vec(valid)*1e3, ...
        [col,'-'], 'LineWidth', 2.0);

    % Contact surface: x = u2 * t
    x_cs  = u2 .* t_vec;
    valid = x_cs <= L_driven & x_cs >= 0;
    plot(x_cs(valid)*100, t_vec(valid)*1e3, ...
        [col,'--'], 'LineWidth', 1.5);

    % Expansion fan head: x = fan_head * t (leftward from x=0)
    x_fh  = fan_head .* t_vec;
    valid = x_fh >= x_driver_end;
    plot(x_fh(valid)*100, t_vec(valid)*1e3, ...
        [col,':'], 'LineWidth', 1.2);

    % Expansion fan tail: x = fan_tail * t
    x_ft  = fan_tail .* t_vec;
    valid = x_ft >= x_driver_end & x_ft <= L_driven;
    plot(x_ft(valid)*100, t_vec(valid)*1e3, ...
        [col,':'], 'LineWidth', 1.2);

    % Reflected shock: starts at end wall at t_shock_end
    % x = L_driven + Wr*(t - t_shock_end)
    t_refl = t_vec(t_vec >= t_shock_end);
    x_refl = L_driven + Wr .* (t_refl - t_shock_end);
    valid  = x_refl >= 0 & x_refl <= L_driven;
    plot(x_refl(valid)*100, t_refl(valid)*1e3, ...
        [col,'-'], 'LineWidth', 2.0);

    % Test time window at end wall
    % Bounded by: incident shock arrival and contact surface arrival
    t_cs_end = L_driven / u2;
    x_test   = [L_driven, L_driven] * 100;
    t_test   = [t_shock_end, min(t_cs_end, t_max)] * 1e3;
    plot(x_test, t_test, [col], 'LineWidth', 4.0, 'LineStyle', '-.');
end

% Diaphragm line
xline(0, 'k--', 'Diaphragm', 'LineWidth', 1.5, ...
    'LabelVerticalAlignment','bottom');

% End wall line
xline(L_driven*100, 'k-', 'End Wall', 'LineWidth', 1.5, ...
    'LabelVerticalAlignment','bottom');

% Driver end wall
xline(x_driver_end*100, 'k-', 'Driver End', 'LineWidth', 1.5, ...
    'LabelVerticalAlignment','bottom');

% Region labels (for Ms = 2 case, approximate positions)
%text(15, 0.3,  '{\bf Region 1}', 'FontSize', 10, 'Color', 'k');
%text(18, 1.8,  '{\bf Region 2}', 'FontSize', 10, 'Color', 'b');
%text(-8, 1.5,  '{\bf Region 3}', 'FontSize', 10, 'Color', 'b');
%text(-10, 0.3, '{\bf Region 4}', 'FontSize', 10, 'Color', 'k');
%text(33, 3.8,  '{\bf Region 5}', 'FontSize', 10, 'Color', 'b');

% Legend
legend({'Ms=2.0: Incident/Reflected Shock', ...
        'Ms=2.0: Contact Surface', ...
        'Ms=2.0: Expansion Fan', ...
        '', ...
        'Ms=2.0: Test Window', ...
        'Ms=3.0: Incident/Reflected Shock', ...
        'Ms=3.0: Contact Surface', ...
        'Ms=3.0: Expansion Fan', ...
        '', ...
        'Ms=3.0: Test Window'}, ...
    'Location', 'northwest', 'FontSize', 8);

xlabel('Position x (cm)', 'FontSize', 13);
ylabel('Time t (ms)',      'FontSize', 13);
title('x-t Diagram — Shock Tube Facility (He/Air, D = 50 mm)', ...
    'FontSize', 14, 'FontWeight', 'bold');

xlim([x_driver_end*100, L_driven*100]);
ylim([0, t_max*1e3]);

%% -----------------------------------------------------------------------
%  MODULE 6: TEST TIME ESTIMATION
%% -----------------------------------------------------------------------

fprintf('\n=================================================================\n');
fprintf(' MODULE 6: Test Time Estimation\n');
fprintf('=================================================================\n');
fprintf('%6s %14s %14s %14s\n', ...
    'Ms', 't_ideal (ms)', 't_Mirels (ms)', 'Reduction (%)');
fprintf('%s\n', repmat('-',1,52));

for Ms = Ms_range
    p2_p1     = (2*gamma1*Ms^2 - (gamma1-1)) / (gamma1+1);
    rho2_rho1 = (gamma1+1)*Ms^2 / ((gamma1-1)*Ms^2 + 2);
    Vs        = Ms * a1;
    u2        = Vs * (1 - 1/rho2_rho1);

    % Ideal test time at end wall
    % = time for contact surface to reach end wall
    %   minus time for shock to reach end wall
    t_shock = L_driven / Vs;
    t_cs    = L_driven / u2;
    t_ideal = (t_cs - t_shock) * 1e3;   % ms

    % Mirels correction: BL reduces test time
    % For turbulent BL in 50mm tube, reduction ~40-50% at Ms=2-3
    % Mirels parameter: K = (rho1/rho2) * sqrt(nu1 * t / D^2)
    % Conservative estimate: use 45% reduction for Ms=2-3 range
    % (from Mirels 1963 Fig. 5, turbulent regime, D=50mm)
    BL_reduction = 0.45;   % 45% reduction (conservative, turbulent BL)
    t_mirels = t_ideal * (1 - BL_reduction);

    fprintf('%6.1f %14.3f %14.3f %14.1f\n', ...
        Ms, t_ideal, t_mirels, BL_reduction*100);
end

fprintf('\n Note: Mirels correction assumes turbulent BL, 50mm tube.\n');
fprintf(' Actual test time depends on initial pressure P1.\n');
fprintf(' Increase P1 to suppress BL transition and recover test time.\n');
fprintf('=================================================================\n');