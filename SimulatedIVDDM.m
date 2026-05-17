%% Simulated Illuminated I-V Curve (SOTA Double-Diode Model)
% Generates an illuminated I-V curve from optical and dark I-V parameters

%% 1 Define Physical Constants
q = 1.602e-19;      % Elementary charge (C)
k = 1.381e-23;      % Boltzmann constant (J/K)
T = 300;            % Temperature (K) - Room temperature
V_th = (k * T) / q; % Thermal voltage (V)

%% 2 Input Calculated Parameters
% Prefer values handed off by the master script or the standalone extraction
% scripts. Fall back to the original demo values only if nothing is present.
if ~exist('I_ph', 'var') || isempty(I_ph)
    if exist('J_sc', 'var') && exist('CellArea_cm2', 'var') && isfinite(J_sc) && isfinite(CellArea_cm2)
        I_ph = J_sc * CellArea_cm2 * 1e-3; % mA/cm^2 -> A
    else
        I_ph = 0.02799;
    end
end

if ~exist('I01', 'var') || isempty(I01)
    if exist('I01_opt', 'var') && isfinite(I01_opt)
        I01 = I01_opt;
    else
        I01 = 1e-10;
    end
end

if ~exist('I02', 'var') || isempty(I02)
    if exist('I02_opt', 'var') && isfinite(I02_opt)
        I02 = I02_opt;
    else
        I02 = 2.956e-7;
    end
end

if ~exist('n1', 'var') || isempty(n1)
    if exist('n1_opt', 'var') && isfinite(n1_opt)
        n1 = n1_opt;
    else
        n1 = 1.44;
    end
end

if ~exist('n2', 'var') || isempty(n2)
    if exist('n2_opt', 'var') && isfinite(n2_opt)
        n2 = n2_opt;
    else
        n2 = 2.5;
    end
end

if ~exist('R_s', 'var') || isempty(R_s)
    if exist('Rs_ddm', 'var') && isfinite(Rs_ddm)
        R_s = Rs_ddm;
    elseif exist('Rs_sdm_opt', 'var') && isfinite(Rs_sdm_opt)
        R_s = Rs_sdm_opt;
    else
        R_s = 0.0001;
    end
end

if ~exist('R_sh', 'var') || isempty(R_sh)
    if exist('Rsh_ddm', 'var') && isfinite(Rsh_ddm)
        R_sh = Rsh_ddm;
    elseif exist('Rsh_sdm_opt', 'var') && isfinite(Rsh_sdm_opt)
        R_sh = Rsh_sdm_opt;
    else
        R_sh = 1108;
    end
end

fprintf('Using illuminated inputs: I_ph=%.4g A, I01=%.3e A, I02=%.3e A, n1=%.3f, n2=%.3f, R_s=%.4g Ω, R_sh=%.4g Ω\n', ...
    I_ph, I01, I02, n1, n2, R_s, R_sh);

%% 3 Setup the Voltage Vector
% Guess a starting Voc to create the voltage axis based on the dominant n1 diode
Voc_guess = (n1 * V_th) * log(I_ph / I01);
V = linspace(0, Voc_guess * 1.05, 150); % Create voltage array

%% 4 Calculate Current (I) using fsolve (Iterative DDM Method)
I = zeros(size(V));

% Setup the implicit DDM equation (f(I) = 0)
fsolve_options = optimoptions('fsolve', 'Display', 'off');
I_guess = I_ph; % Good starting guess for current near V=0

for i = 1:length(V)
    % The DDM illuminated equation
    ddm_eq = @(I_var) I_ph - I01*(exp((V(i) + I_var*R_s)/(n1*V_th)) - 1) ...
                           - I02*(exp((V(i) + I_var*R_s)/(n2*V_th)) - 1) ...
                           - (V(i) + I_var*R_s)/R_sh - I_var;
                           
    % Solve for I at this specific Voltage step
    I(i) = fsolve(ddm_eq, I_guess, fsolve_options);
    
    % Update guess for the next voltage step
    if I(i) > 0
        I_guess = I(i);
    else
        I_guess = 0;
    end
end

%% 5 Extract Performance Metrics
P = V .* I; % Calculate Power

% Find Maximum Power Point
[P_mpp, mpp_idx] = max(P);
V_mpp = V(mpp_idx);
I_mpp = I(mpp_idx);

% Find Jsc and Voc exactly where the curve crosses the axes
I_sc = interp1(V, I, 0, 'pchip');

% To find Voc safely, only interpolate over the valid decreasing section
valid_idx = I > -0.1 * I_ph; 
V_oc = interp1(I(valid_idx), V(valid_idx), 0, 'pchip');

% Calculate Fill Factor (FF)
FF = P_mpp / (I_sc * V_oc);

fprintf('\n=== DDM Illuminated Performance Metrics ===\n');
fprintf('Isc : %.4f A\n', I_sc); 
fprintf('Voc : %.4f V\n', V_oc);
fprintf('FF  : %.2f %%\n', FF * 100);
fprintf('Pmax: %.4f W\n', P_mpp);
fprintf('===========================================\n');

%% 6 Plotting the Simulation
figure;
plot(V, I, 'b-', 'LineWidth', 2); 
hold on;
plot(V_mpp, I_mpp, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r'); % Mark MPP
yline(0, 'k--'); 
xline(0, 'k--'); 
hold off;

xlabel('Voltage (V)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Current (A)', 'FontSize', 12, 'FontWeight', 'bold');
title('Simulated Illuminated I-V Curve (DDM)', 'FontSize', 14);
grid on;
axis([0 V_oc*1.1 0 I_sc*1.1]);