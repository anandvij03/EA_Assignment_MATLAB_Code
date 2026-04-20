clc; clear;

% -----------------------------
% Gas properties
% -----------------------------
gases.helium.gamma = 1.66;
gases.helium.R     = 2077;

gases.air.gamma    = 1.4;
gases.air.R        = 287;

gases.nitrogen.gamma = 1.4;
gases.nitrogen.R     = 296.8;

% -----------------------------
% Conditions
% -----------------------------
T1 = 300; % Driven (air)
T4 = 300; % Driver

% Driven gas = air
gas1 = gases.air;

% Mach range
Ms_values = linspace(2.0, 3.0, 6);

% -----------------------------
% Function for speed of sound
% -----------------------------
sound_speed = @(gamma, R, T) sqrt(gamma * R * T);

% -----------------------------
% Loop over driver gases
% -----------------------------
driver_list = {'helium', 'nitrogen', 'air'};

for i = 1:length(driver_list)

    driver_name = driver_list{i};
    gas4 = gases.(driver_name);

    fprintf('\nDriver Gas: %s | Driven Gas: Air\n', upper(driver_name));
    fprintf('----------------------------------------\n');

    for j = 1:length(Ms_values)

        Ms = Ms_values(j);

        gamma1 = gas1.gamma;
        gamma4 = gas4.gamma;

        a1 = sound_speed(gamma1, gas1.R, T1);
        a4 = sound_speed(gamma4, gas4.R, T4);

        % Two-gas pressure ratio relation
        term1 = 1 + (2 * gamma1 / (gamma1 + 1)) * (Ms^2 - 1);

        term2 = 1 - ((gamma4 - 1) / (gamma1 + 1)) * ...
                (a1 / a4) * ((Ms^2 - 1) / Ms);

        P4_P1 = term1 / (term2^(2 * gamma4 / (gamma4 - 1)));

        fprintf('Ms = %.2f  -->  P4/P1 = %.2f\n', Ms, P4_P1);
    end
end