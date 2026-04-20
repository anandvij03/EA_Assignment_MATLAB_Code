%% Shock Tube Schlieren Analysis
clc;
clear;
close all;

gamma = 1.4;
R = 287;                      % J/kg-K
T1 = 300;                     % Initial driven gas temperature (K)
P1 = 101325;                  % Initial driven gas pressure (Pa)
Ms = 3.0;                     % Design Mach number

a1 = sqrt(gamma * R * T1);    % Speed of sound (m/s)
Us = Ms * a1;                 % Shock velocity (m/s)

% Shock relations
P2_P1 = 1 + (2 * gamma / (gamma + 1)) * (Ms^2 - 1);   % Shock strength

M2_sq = (1 + ((gamma - 1) / 2) * Ms^2) / ...
        (gamma * Ms^2 - ((gamma - 1) / 2));
M2 = sqrt(M2_sq);             % Post-shock Mach number

P4_P1 = P2_P1 * (1 + ((gamma - 1) / 2) * M2^2)^((2 * gamma) / (gamma - 1));

% Output
fprintf('Shock Tube Schlieren Parameters\n');
fprintf('Speed of Sound (a1) = %.7f m/s\n', a1);
fprintf('Shock Speed (Us) = %.7f m/s\n', Us);
fprintf('Shock Mach Number (Ms) = %.7f\n', Ms);
fprintf('Shock Strength (P2/P1) = %.7f\n', P2_P1);
fprintf('Driver Pressure Ratio (P4/P1) = %.7f\n', P4_P1);

% Range analysis
Ms_range = linspace(1, 4, 100);

P2_P1_range = 1 + (2 * gamma ./ (gamma + 1)) .* (Ms_range.^2 - 1);

M2_range = sqrt((1 + ((gamma - 1) / 2) .* Ms_range.^2) ./ ...
               (gamma .* Ms_range.^2 - ((gamma - 1) / 2)));

P4_P1_range = P2_P1_range .* ...
              (1 + ((gamma - 1) / 2) .* M2_range).^((2 * gamma) / (gamma - 1));

% Plot
figure;
plot(Ms_range, P2_P1_range, 'b', 'LineWidth', 2); hold on;
plot(Ms_range, P4_P1_range, 'r', 'LineWidth', 2);

plot(Ms, P2_P1, 'bo', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
plot(Ms, P4_P1, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');

grid on;
xlabel('Shock Mach Number (M_s)');
ylabel('Pressure Ratio');
title('Shock Tube Pressure Ratios vs Shock Mach Number');

legend('P_2 / P_1 (Shock Strength)', ...
       'P_4 / P_1 (Driver Pressure Ratio)', ...
       'Design Point (P_2/P_1)', ...
       'Design Point (P_4/P_1)');