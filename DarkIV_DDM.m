%% Solar Cell Dark I-V Characterization Using Lambert W Function & DDM
%  This script analyzes dark current measurements to extract the following solar cell parameters:
%  - Saturation Current (I0)
%  - Ideality Factor (n)
%  - Series Resistance (Rs)
%  - Shunt Resistance (Rsh)
%
%  Unlike Dark_IV_final.m, this version uses the Lambert W function for
%  analytical solution instead of iterative solving loops.

%% 1 Load and Validate Data
% Use the cleaned positive reference dataset as the default shape template.
default_filename = "Dr_Richards_Dark_IV_Exact_Area.csv";
if ~exist('filename', 'var') || isempty(filename)
    filename = default_filename;
end

% Check file exists
if ~isfile(filename)
    error('Data file not found: %s', filename);
end

% Robust import for mixed-format CSVs (e.g., noisy lab exports with both J and I columns)
try
    tbl = readtable(filename, 'VariableNamingRule', 'preserve');
    var_names = string(tbl.Properties.VariableNames);
    var_names_l = lower(var_names);
    is_numeric = varfun(@isnumeric, tbl, 'OutputFormat', 'uniform');
    num_cols = find(is_numeric);

    if isempty(num_cols)
        error('No numeric columns found.');
    end

    v_candidates = num_cols(contains(var_names_l(num_cols), "voltage") | contains(var_names_l(num_cols), "v"));
    if isempty(v_candidates)
        v_col = num_cols(1);
    else
        v_col = v_candidates(1);
    end

    i_candidates = num_cols(contains(var_names_l(num_cols), "current") & contains(var_names_l(num_cols), "a"));
    if isempty(i_candidates)
        i_candidates = num_cols(contains(var_names_l(num_cols), "current") | contains(var_names_l(num_cols), "i") | contains(var_names_l(num_cols), "j"));
    end
    i_candidates = setdiff(i_candidates, v_col, 'stable');
    if isempty(i_candidates)
        i_candidates = setdiff(num_cols, v_col, 'stable');
    end

    if numel(i_candidates) > 1
        max_abs = zeros(size(i_candidates));
        for c = 1:numel(i_candidates)
            col_data = tbl{:, i_candidates(c)};
            col_data = col_data(isfinite(col_data));
            if isempty(col_data)
                max_abs(c) = inf;
            else
                max_abs(c) = max(abs(col_data));
            end
        end
        plausible = find(max_abs > 0 & max_abs < 5);
        if ~isempty(plausible)
            i_col = i_candidates(plausible(1));
        else
            [~, idx_min] = min(max_abs);
            i_col = i_candidates(idx_min);
        end
    else
        i_col = i_candidates(1);
    end

    V = tbl{:, v_col};
    I = tbl{:, i_col};

    fprintf('Using data file: %s\n', filename);
    fprintf('Selected columns: V="%s", I="%s"\n', var_names(v_col), var_names(i_col));
    
    % Ensure numeric conversion in case scientific notation was read as text
    if istext(V) || iscell(V)
        V = str2double(V);
    end
    if istext(I) || iscell(I)
        I = str2double(I);
    end
    
    fprintf('Data types after import: V is %s, I is %s\n', class(V), class(I));
    fprintf('V range: %.6e to %.6e\n', min(V), max(V));
    fprintf('I range: %.6e to %.6e\n', min(I), max(I));

    % If only current-density J column is available, convert mA/cm^2 -> A using area.
    i_name_l = var_names_l(i_col);
    if contains(i_name_l, "ma/cm") || contains(i_name_l, "ma cm") || contains(i_name_l, "j")
        if ~exist('cell_area_cm2', 'var') || ~isfinite(cell_area_cm2) || cell_area_cm2 <= 0
            cell_area_cm2 = 1.0;
        end
        I = I .* 1e-3 .* cell_area_cm2;
        fprintf('Converted current density to current using cell_area_cm2 = %.6g cm^2\n', cell_area_cm2);
    end
catch
    data = readmatrix(filename);
    V = data(:,1);
    I = data(:,2);
    if size(data, 2) >= 3
        max2 = max(abs(data(:,2)), [], 'omitnan');
        max3 = max(abs(data(:,3)), [], 'omitnan');
        if isfinite(max3) && max3 > 0 && max3 < max2
            I = data(:,3);
        end
    end
end

valid_rows = isfinite(V) & isfinite(I);
V = V(valid_rows);
I = I(valid_rows);

% Keep the imported current values unchanged.
% If a dataset is already log-transformed, it should be converted before this script runs.

% Sort by voltage so the diagnostic plots and fits are easier to read.
[V, sort_idx] = sort(V);
I = I(sort_idx);

% Keep a copy of the raw imported trace for plotting
V_raw = V;
I_raw = I;

% Collapse duplicate voltages by averaging currents for derivative-based
% diagnostics (prevents division-by-zero in numerical differentiation)
[Vg, ~, idxu] = unique(V);
Ig = accumarray(idxu, I, [], @mean);

% Use grouped (unique-V) arrays for all downstream calculations
V = Vg;
I = Ig;

if numel(V) < 20
    error('Insufficient usable data points after cleaning (need at least 20)');
end

% Validation: Check for NaNs (Not a Number) and insufficient data points
if any(isnan(V)) || any(isnan(I))   
    error('Data contains NaN values');
end
% Error message if there are too few data points to execute code
if length(V) < 20
    error('Insufficient data points (need at least 20)');
end

%% 2 Define Physical Constants
q = 1.602176634e-19;  % Electron charge (C)
k = 1.380649e-23;     % Boltzmann constant (J/K)
T = 300;              % Temperature (K) - Assumed room temp

%% 3 Diagnostic Plots (Visualising the Physics)

% Figure 1: Standard Linear Plot
figure(1); clf; % Plot the raw I-V data
plot(V_raw, I_raw, 'b.-', 'LineWidth', 1);
xlabel('Voltage (V)', 'FontSize', 10);
ylabel('Current (A)', 'FontSize', 10);
title({'Dark Current Measurements','I-V'}, 'Fontsize', 14);
grid on;

% Add a text box summary of the current and voltage ranges
statsText = sprintf('Key Parameters:\n  I range = %.2e - %.2e A\n  V range = %.2f - %.2f V', ...
    min(I), max(I), min(V), max(V));
annotation('textbox', [0.15 0.7 0.3 0.2], 'String', statsText, ...
    'FitBoxToText','on', 'BackgroundColor','white','FontSize', 10, 'EdgeColor','black');

% Figure 2: Semi-Log Plot
% Used to identify the "Exponential Region"
% In a log plot, an ideal diode looks linear
figure(2); clf; %plot semi-log of I-V data
semilogy(V_raw, abs(I_raw), 'b.-', 'LineWidth', 1);
xlabel('Voltage (V)', 'FontSize', 10);
ylabel('|Current| (A)', 'FontSize', 10);
title({'Dark Current Measurements','log(I)-V'}, 'Fontsize', 14);
grid on;

% Figure 3: Dynamic Resistance
% Calculates dV/dI from a centered derivative to reduce point-to-point
% jitter without altering the imported I-V trace itself.
dI_dV = gradient(I, V);
Rdiff = 1 ./ dI_dV;
Rdiff(~isfinite(Rdiff) | (Rdiff <= 0)) = NaN;

figure(3); clf; %plot semi-log of dynamic resistance
semilogy(V, Rdiff, 'b.-', 'LineWidth', 1);
xlabel('Voltage (V)','FontSize',10);
ylabel('Dynamic Resistance (Ω)', 'FontSize', 10);
title({'Dark Current Measurements', 'Dynamic Resistance vs Voltage'}, 'FontSize', 14);
grid on;

% Figure 4: Local Ideality Factor
% 'n' should ideally be between 1 and 2 in the ideal region.
% Estimate d(ln I)/dV via local linear regression (windowed slope) for a
% stable derivative on irregularly spaced lab data.
I_abs_safe = max(abs(I), 1e-30);
logI = log(I_abs_safe);
V_mid = V;

n_local = NaN(size(V));
N = numel(V);
win = min(11, N);
if mod(win, 2) == 0
    win = win - 1;
end
half_win = floor(win / 2);

for ii = 1:N
    lo = max(1, ii - half_win);
    hi = min(N, ii + half_win);
    if (hi - lo + 1) < 3
        continue;
    end
    p_local = polyfit(V(lo:hi), logI(lo:hi), 1);
    slope_local = p_local(1);
    % Relax threshold for weak exponentials; use absolute value and allow very small positive slopes
    if isfinite(slope_local) && abs(slope_local) > 1e-15
        n_local(ii) = q / (k * T * abs(slope_local));
    end
end

% Keep local ideality only in physically plausible range.
n_local(n_local < 0.5 | n_local > 8) = NaN;

figure(4); clf; %plot the local ideality factor
plot(V_mid, n_local, 'b.-', 'LineWidth', 1);
xlabel('Voltage (V)','FontSize', 10);
ylabel('Ideality Factor (n)', 'FontSize', 10);
title('Local Ideality Factor vs Voltage', 'FontSize', 14);
grid on;

%% 4 Region Detection: Exponential (Ideal Diode) Region 
% finnd the "straight line" part of the semi-log plot automatically

min_points = 5;  % Minimum number of points required for a valid fit

I_abs = abs(I);
I_floor = max(1e-12, 1e-4 * max(I_abs));    % Define a noise floor (ignore extremely small currents)
I_valid = I_abs > I_floor;                  % Boolean mask for valid points
Vv = V(I_valid);    
Iv = I_abs(I_valid);

% Fallback: If data after mask isnt sufficient number, use everything
if isempty(Vv)  
    warning('All currents below threshold; using entire dataset for exponential fit.');
    Vv = V;
    Iv = I_abs;
    I_valid = true(size(I_abs));
end

% Logic: Analysing the slope of log(I)
% Use a percentile-based clustering of d(log I)/dV to find the central
% exponential behaviour so the method adapts to both small- and large-scale traces.
if numel(Vv) < min_points
    warning('Insufficient forward-bias points for exponential fit; using midrange fallback.');
    exp_start = max(1, round(0.4 * length(Vv)));
    exp_end = min(length(Vv), exp_start + min_points - 1);
else
    logIv = log(Iv);
    dlogI_dV = diff(logIv) ./ diff(Vv);

    if isempty(dlogI_dV)
        warning('Unable to compute exponential derivative; using midrange fallback.');
        exp_start = max(1, round(0.4 * length(Vv)));
        exp_end = min(length(Vv), exp_start + min_points - 1);
    else
        % Smooth derivative moderately
        smooth_win_exp = max(3, round(0.03 * length(dlogI_dV)));
        dlogI_dV_smooth = movmedian(dlogI_dV, smooth_win_exp, 'omitnan');

        % Compute central percentile bounds and select derivative values within them
        p_low = prctile(dlogI_dV_smooth(isfinite(dlogI_dV_smooth)), 15);
        p_high = prctile(dlogI_dV_smooth(isfinite(dlogI_dV_smooth)), 85);
        stable_mask = dlogI_dV_smooth >= p_low & dlogI_dV_smooth <= p_high;
        stable_idx = find(stable_mask);

        if isempty(stable_idx)
            warning('No central exponential region detected — using midrange fallback.');
            center_idx = round(0.5 * length(Vv));
            half_span = max(1, round(0.15 * length(Vv)));
            exp_start = max(1, center_idx - half_span);
            exp_end = min(length(Vv), center_idx + half_span);
        else
            % Find the longest contiguous run of stable indices
            breaks = [0; find(diff(stable_idx) > 1); length(stable_idx)];
            best_len = 0; best_range = [1, min_points];
            for bi = 1:length(breaks)-1
                block = stable_idx(breaks(bi)+1:breaks(bi+1));
                % Map derivative indices to Vv indices: derivative k corresponds to Vv indices k and k+1
                v_lo = block(1);
                v_hi = block(end) + 1;
                len_block = v_hi - v_lo + 1;
                if len_block > best_len
                    best_len = len_block;
                    best_range = [v_lo, v_hi];
                end
            end

            % Ensure minimum span
            span = max(min_points, best_len);
            exp_start = best_range(1);
            exp_end = min(length(Vv), exp_start + span - 1);
        end
    end
end

% Safety check: Ensure indices are valid
if exp_end <= exp_start 
    exp_end = min(length(Vv), exp_start + min_points - 1);
end
fit_idx = exp_start:exp_end;           

% Map the calculated indices back to the original full array
exp_fit = false(size(V)); % Logical mask for the exponential region in the original data
exp_indices = find(I_valid); % Indices of all valid points
exp_indices = exp_indices(fit_idx); % Indices of valid points in the exponential region
exp_fit(exp_indices) = true; % This logical mask marks the Exponential Region

%% 5 Region Detection: Shunt (Rsh) and Series (Rs)
% Use ONLY d(log I)/dV percentile clustering to identify regions,
% independent of n_local success. This ensures robust detection even for weak exponentials.
fit_Rsh = false(size(V));  % Logical mask for the Rsh region
fit_Rs = false(size(V));   % Logical mask for the Rs region
rsh_idx = []; % Indices for Rsh region
rs_idx = []; % Indices for Rs region

% Compute d(log I)/dV on the valid (I_abs > threshold) data
if numel(Vv) > 2
    logIv = log(Iv);
    dlogI_dV_all = diff(logIv) ./ diff(Vv);
    dlogI_dV_all = abs(dlogI_dV_all); % Use absolute value to ignore sign
    
    if ~isempty(dlogI_dV_all) && any(isfinite(dlogI_dV_all))
        % Percentile-based clustering: Rsh has LOW d(log I)/dV (flat),
        % exponential has MID d(log I)/dV, Rs has HIGH d(log I)/dV (steep)
        p_low = prctile(dlogI_dV_all(isfinite(dlogI_dV_all)), 20);   % Lowest 20%
        p_mid = prctile(dlogI_dV_all(isfinite(dlogI_dV_all)), 50);   % Median
        p_high = prctile(dlogI_dV_all(isfinite(dlogI_dV_all)), 80);  % Highest 20%
        
        % Identify Rsh region: lowest d(log I)/dV
        rsh_mask = dlogI_dV_all <= p_low;
        rsh_derivative_idx = find(rsh_mask);
        if ~isempty(rsh_derivative_idx)
            % Map from derivative indices back to Vv/Iv indices
            rsh_vv_idx = unique([rsh_derivative_idx, rsh_derivative_idx + 1]);
            rsh_vv_idx = rsh_vv_idx(rsh_vv_idx >= 1 & rsh_vv_idx <= numel(Vv));
            % Map from Vv back to original V indices
            valid_idx_map = find(I_valid);
            rsh_idx = valid_idx_map(rsh_vv_idx);
        end
        
        % Identify Rs region: highest d(log I)/dV
        rs_mask = dlogI_dV_all >= p_high;
        rs_derivative_idx = find(rs_mask);
        if ~isempty(rs_derivative_idx)
            % Map from derivative indices back to Vv/Iv indices
            rs_vv_idx = unique([rs_derivative_idx, rs_derivative_idx + 1]);
            rs_vv_idx = rs_vv_idx(rs_vv_idx >= 1 & rs_vv_idx <= numel(Vv));
            % Map from Vv back to original V indices
            valid_idx_map = find(I_valid);
            rs_idx = valid_idx_map(rs_vv_idx);
        end
    end
end

% Fallbacks if automatic detection failed
if isempty(rsh_idx)
    rsh_idx = 1:max(min_points, round(0.08 * length(V))); % Use first 8% of data
end

if isempty(rs_idx)
    rs_idx = (length(V) - max(min_points, round(0.08 * length(V))) + 1):length(V); % Use last 8%
end

% Ensure Rsh and Rs do not overlap, and neither overlaps with exponential
if any(exp_fit)
    v_exp_min = min(V(exp_fit));
    v_exp_max = max(V(exp_fit));
    
    % Rsh must be below exponential region
    rsh_idx = rsh_idx(V(rsh_idx) < v_exp_min);
    if numel(rsh_idx) < min_points
        low_candidates = find(V < v_exp_min);
        if ~isempty(low_candidates)
            take_n = min(numel(low_candidates), max(min_points, round(0.08 * length(V))));
            rsh_idx = low_candidates(1:take_n);
        else
            rsh_idx = 1:max(min_points, round(0.05 * length(V)));
        end
    end
    
    % Rs must be above exponential region
    rs_idx = rs_idx(V(rs_idx) > v_exp_max);
    if numel(rs_idx) < min_points
        high_candidates = find(V > v_exp_max);
        if ~isempty(high_candidates)
            take_n = min(numel(high_candidates), max(min_points, round(0.08 * length(V))));
            rs_idx = high_candidates(max(1, end - take_n + 1):end);
        else
            rs_idx = (length(V) - max(min_points, round(0.05 * length(V))) + 1):length(V);
        end
    end
end

fit_Rsh(rsh_idx) = true;
fit_Rs(rs_idx) = true;

%% 6 Visualize Identified Regions
% This plot visually confirms if the automatic detection logic worked correctly.
figure(5); clf;
semilogy(V, abs(I), 'k.-', 'LineWidth', 0.5, 'DisplayName', 'Measured Data'); 
hold on; grid on;

% Highlights of the three distinct regions
semilogy(V(fit_Rsh), abs(I(fit_Rsh)), 'o', 'MarkerSize', 7, ...
    'MarkerEdgeColor', [0.2 0.6 1.0], 'MarkerFaceColor', 'none', ...
    'DisplayName', sprintf('Rsh region (n=%d pts)', sum(fit_Rsh)));
semilogy(V(exp_fit), abs(I(exp_fit)), 'o', 'MarkerSize', 6, ...
    'MarkerEdgeColor', [1 0 0], 'MarkerFaceColor', 'none', ...
    'DisplayName', sprintf('Exponential region (n=%d pts)', sum(exp_fit)));
semilogy(V(fit_Rs), abs(I(fit_Rs)), 'o', 'MarkerSize', 7, ...
    'MarkerEdgeColor', [1 0 1], 'MarkerFaceColor', 'none', ...
    'DisplayName', sprintf('Rs region (n=%d pts)', sum(fit_Rs)));

xlabel('Voltage (V)', 'FontSize', 10);
ylabel('|Current| (A)', 'FontSize', 10);
title('Automatically Identified Fit Regions', 'FontSize', 14);
legend('Location', 'best');

%% 7 Parameter Extraction (The Math)

% FIRST: Detect if this is a weak exponential before using any region
% (This affects how we extract Rs and Rsh)
if sum(exp_fit) >= 3
    V_exp = V(exp_fit);
    I_exp = I(exp_fit);
    dV_exp = max(V_exp) - min(V_exp);
    dI_exp = max(I_exp) - min(I_exp);
    % If current change is < 50% of its average, it's weak exponential
    I_avg_exp = mean(I_exp);
    exponential_strength = dI_exp / I_avg_exp;
else
    exponential_strength = 1.0; % default: assume normal
end

% 1 Exponential: Fit line to ln(I) vs V
%  Slope = q/(nkT), Intercept = ln(I0)
p_exp = polyfit(V(exp_fit), log(max(abs(I(exp_fit)), 1e-30)), 1); % Fit a line to the log of the current in the exponential region
I0 = exp(p_exp(2)); % Saturation current (I0) from the intercept
n = q / (p_exp(1) * k * T); % Ideality factor (n) from the slope, rearranged from the diode equation

% For weak exponentials, keep extracted I0 and n as-is (they naturally become large for weak curves)
% Just ensure n stays in reasonable range [0.5, 200] to avoid numerical issues
if n < 0.5
    n = 1.0;
elseif n > 200
    n = 200;  % Cap at 200 to avoid numerical overflow in exponentials
end

% 2 Shunt Resistance: Fit line to I vs V (Linear)
%    I = V/Rsh -> Slope = 1/Rsh
% Fit and verify quality (R^2). If poor, fallback to first 10% of voltages.
fit_x = V(fit_Rsh);
fit_y = I(fit_Rsh);
if numel(fit_x) >= 2
    p_sh = polyfit(fit_x, fit_y, 1); % fit slope and intercept
    y_pred = polyval(p_sh, fit_x);
    SSres = sum((fit_y - y_pred).^2);
    SStot = sum((fit_y - mean(fit_y)).^2);
    if SStot == 0
        R2_sh = 0;
    else
        R2_sh = 1 - SSres / SStot;
    end

    % If slope is too small or fit quality poor, fallback
    if ~isfinite(p_sh(1)) || abs(p_sh(1)) < 1e-15 || R2_sh < 0.6
        rsh_tail_n = max(min_points, round(0.1 * length(V)));
        rsh_tail_idx = 1:rsh_tail_n;
        p_sh_fb = polyfit(V(rsh_tail_idx), I(rsh_tail_idx), 1);
        p_sh = p_sh_fb;
        Rsh = 1 / max(p_sh(1), 1e-30);
    else
        Rsh = 1 / max(p_sh(1), 1e-30);
    end
else
    % Not enough points selected: fallback to first data slice
    rsh_tail_n = max(min_points, round(0.1 * length(V)));
    rsh_tail_idx = 1:rsh_tail_n;
    p_sh = polyfit(V(rsh_tail_idx), I(rsh_tail_idx), 1);
    Rsh = 1 / max(p_sh(1), 1e-30);
    R2_sh = NaN;
end

% 3 Series Resistance: Fit line to V vs I (Linear at high current)
%    V = I*Rs -> Slope = Rs
% BUT: For weak exponentials, high-voltage points are saturated (ΔI ≈ 0),
% making V/I ratio unreliable. Detect this and use default instead.

% Always calculate polyfit for visualization
p_s = polyfit(I(fit_Rs), V(fit_Rs), 1);

if exponential_strength < 0.5
    % Weak exponential: use default Rs instead of plateau polyfit
    Rs = 1.0;
else
    % Normal exponential: use polyfit result
    Rs = p_s(1);
end

% Fallback guards for noisy datasets where region detection can select non-physical points
if ~isfinite(Rsh) || Rsh <= 0
    rsh_tail_n = max(min_points, round(0.1 * length(V)));
    rsh_tail_idx = 1:rsh_tail_n;
    p_sh = polyfit(V(rsh_tail_idx), I(rsh_tail_idx), 1);
    Rsh = 1 / max(p_sh(1), 1e-30);
end

% Enforce reasonable bounds on Rs
if ~isfinite(Rs) || Rs <= 0 || Rs > 50
    % For weak exponentials, already set to 1 Ω above
    % For strong exponentials with bad polyfit, use fallback from last 12%
    rs_tail_n = max(min_points, round(0.12 * length(V)));
    rs_tail_idx = (length(V) - rs_tail_n + 1):length(V);
    p_s_fb = polyfit(I(rs_tail_idx), V(rs_tail_idx), 1);
    Rs = max(p_s_fb(1), 1e-9);
end

%% 8 Display Extracted Parameters

fprintf('\n=== Extracted Diode Parameters ===\n');
fprintf('Saturation current (I0) = %.3e A\n', I0);
fprintf('Ideality factor (n)     = %.3f\n', n);
fprintf('Series resistance (Rs)  = %.3f Ω\n', Rs);
fprintf('Shunt resistance (Rsh)  = %.2e Ω\n', Rsh);
fprintf('Thermal voltage (Vt)    = %.4f V\n', k*T/q);

%% 9 Verification Plotting (Linear Fits)
% Figure 6: Check Rsh fit quality using R^2 
figure(6); clf;
plot(V(fit_Rsh), I(fit_Rsh), 'bo', 'DisplayName', 'Rsh region data');
hold on; grid on;
V_Rsh_fit = linspace(min(V(fit_Rsh)), max(V(fit_Rsh)), 100);
I_Rsh_fit = p_sh(1) * V_Rsh_fit + p_sh(2);
plot(V_Rsh_fit, I_Rsh_fit, 'b-', 'LineWidth', 2, ...
    'DisplayName', sprintf('Fit: I = %.3e·V', p_sh(1)));
xlabel('Voltage (V)'); ylabel('Current (A)');
title(sprintf('Shunt Resistance: Rsh = %.2e Ω', Rsh));
legend('Location', 'best');

% Figure 7: Check Rs fit quality using R^2
figure(7); clf;
plot(I(fit_Rs), V(fit_Rs), 'mo', 'DisplayName', 'Rs region data');
hold on; grid on;
I_Rs_fit = linspace(min(I(fit_Rs)), max(I(fit_Rs)), 100);
V_Rs_fit = p_s(1) * I_Rs_fit + p_s(2);
plot(I_Rs_fit, V_Rs_fit, 'm-', 'LineWidth', 2, ...
    'DisplayName', sprintf('Fit: V = %.3f·I', p_s(1)));
xlabel('Current (A)'); ylabel('Voltage (V)');
title(sprintf('Series Resistance: Rs = %.3f Ω', Rs));
legend('Location', 'best');

%% 10 Model Comparison (Full reconstruction vs diode and input data)
figure(8); clf;
semilogy(V, abs(I), 'k.', 'MarkerSize', 8, 'DisplayName', 'Measured'); 
hold on; grid on;

% smooth voltage vector for simulation
Vfit = linspace(min(V), max(V), 300);

% Model 1: Simple Diode (No parasitic resistances)
I_simple = I0 * (exp(q * Vfit / (n * k * T)) - 1);

% Model 2: Full Diode (With Rs and Rsh)
% Iterative solution because I appears on both sides: (THIS IS MAIN COMPARISON WITH LAMBERT W FUNC)
% I = I0(exp(q(V-IRs)/nkT)-1) + (V-IRs)/Rsh
I_full = zeros(size(Vfit));
for i = 1:length(Vfit)
    if i == 1
        I_guess = max(I_simple(i), 0);
    else
        I_guess = I_full(i-1);
    end

    for iter = 1:80
        expo = exp(q * (Vfit(i) - I_guess * Rs) / (n * k * T));
        f_val = I0 * (expo - 1) + (Vfit(i) - I_guess * Rs) / Rsh - I_guess;
        df_val = -I0 * expo * (q * Rs / (n * k * T)) - (Rs / Rsh) - 1;

        if ~isfinite(df_val) || abs(df_val) < 1e-14
            break;
        end

        step = -f_val / df_val;
        step = max(min(step, 0.02), -0.02);
        I_new = max(I_guess + step, 0);

        if abs(I_new - I_guess) < 1e-12 * max(1, abs(I_guess))
            I_guess = I_new;
            break;
        end

        I_guess = I_new;
    end

    if i > 1 && I_guess < I_full(i-1)
        I_guess = I_full(i-1);
    end

    I_full(i) = I_guess;
end

% Model 3: Lambert W Analytical Solution
Vt = n * k * T / q;
Gsh = 1 / Rsh;
I_lambert = zeros(size(Vfit));
Rs_eff = max(Rs, 1e-12);
for i = 1:length(Vfit)
    denom = Vt * (1 + Rs_eff * Gsh);
    arg = (Rs_eff * I0 / denom) * exp((Rs_eff * I0 + Vfit(i)) / denom);
    W_val = lambertw(arg);
    I_lambert(i) = (Vt / Rs_eff) * W_val + (Vfit(i) - I0 * Rsh) / (Rs_eff + Rsh);       
end

measured_line = semilogy(V, abs(I), 'k.', 'MarkerSize', 8, 'DisplayName', 'Measured');
hold on; grid on;
simple_line = semilogy(Vfit, I_simple, 'b--', 'LineWidth', 1.5, 'DisplayName', 'Simple diode');
iterative_line = semilogy(Vfit, I_full, 'r-', 'LineWidth', 2, 'DisplayName', 'Full model (Rs+Rsh) - Iterative');
lambert_line = semilogy(Vfit, I_lambert, 'g:', 'LineWidth', 2.5, 'DisplayName', 'Full model (Rs+Rsh) - Lambert W');

xlabel('Voltage (V)'); ylabel('|Current| (A)');
title('Model Fit Comparison');
legend([measured_line, simple_line, iterative_line, lambert_line], ...
    {'Measured', 'Simple diode', 'Full model (Rs+Rsh) - Iterative', 'Full model (Rs+Rsh) - Lambert W'}, ...
    'Location', 'best');

figure(9); clf;
measured_zoom_line = semilogy(V, abs(I), 'k.', 'MarkerSize', 8, 'DisplayName', 'Measured');
hold on; grid on;
simple_zoom_line = semilogy(Vfit, I_simple, 'b--', 'LineWidth', 1.5, 'DisplayName', 'Simple diode');
iterative_zoom_line = semilogy(Vfit, I_full, 'r-', 'LineWidth', 2, 'DisplayName', 'Full model (Rs+Rsh) - Iterative');
lambert_zoom_line = semilogy(Vfit, I_lambert, 'g:', 'LineWidth', 2.5, 'DisplayName', 'Full model (Rs+Rsh) - Lambert W');

zoom_start = Vfit(max(1, round(0.75 * numel(Vfit))));
xlim([zoom_start, max(Vfit)]);
xlabel('Voltage (V)'); ylabel('|Current| (A)');
title('Model Fit Comparison - High Voltage Zoom');
legend([measured_zoom_line, simple_zoom_line, iterative_zoom_line, lambert_zoom_line], ...
    {'Measured', 'Simple diode', 'Full model (Rs+Rsh) - Iterative', 'Full model (Rs+Rsh) - Lambert W'}, ...
    'Location', 'best');

% Calculate how well of a fit (R-squared)
I_interp = interp1(Vfit, I_full, V, 'linear', 'extrap');
R2 = 1 - sum((abs(I) - abs(I_interp)).^2) / sum((abs(I) - mean(abs(I))).^2);
fprintf('\nOverall Fit Quality R² = %.4f\n', R2);

%% 11 Comparison: Lambert W vs Iterative Method
% compares the results from Lambert W with the iterative method
% (I_lambert and I_full were computed in Section 10 for Figure 8)

fprintf('\nMethod Comparison\n');

% Calculate difference between methods
max_diff = max(abs(I_lambert - I_full));
mean_diff = mean(abs(I_lambert - I_full));
rel_diff = mean(abs((I_lambert - I_full) ./ max(abs(I_full), 1e-12))) * 100;

fprintf('Maximum difference:  %.3e A\n', max_diff);
fprintf('Mean difference:     %.3e A\n', mean_diff);
fprintf('Mean relative diff:  %.4f %%\n', rel_diff);


%% 12 Single-Diode Model (SDM) Extraction (Particle Swarm Optimization)
% Extract I0, n, Rs, and Rsh using PSO for the single-diode model.

fprintf('\nStarting SDM Extraction via Particle Swarm\n');

% Calculate thermal voltage
V_th = (k * T) / q;

% Define the Objective Function (Calculates Logarithmic RMSE)
% x = [I0, n, Rs, Rsh]
objectiveFunc_sdm = @(x) calculate_sdm_rmse(x, V, I, V_th);

% Define Parameter Bounds [Lower Bound; Upper Bound]
% For weak exponentials, allow much higher n values since they naturally arise
if exponential_strength < 0.5
    lb_sdm = [ 1e-13, 1.0, 1e-4, 1e4 ];
    ub_sdm = [ 1e-8,  200, 10,   1e8 ];
else
    lb_sdm = [ 1e-15, 1.0, 1e-4, 1e2 ];
    ub_sdm = [ 1e-5,  2.5, 50,   1e7 ];
end

% Configure the Swarm Options
options_sdm = optimoptions('particleswarm', ...
    'SwarmSize', 200, ...          
    'MaxIterations', 500, ...      
    'Display', 'iter', ...         
    'FunctionTolerance', 1e-8);    

% Run the Optimizer
rng('default'); % Set random seed for repeatability
[opt_params_sdm, best_rmse_sdm] = particleswarm(objectiveFunc_sdm, 4, lb_sdm, ub_sdm, options_sdm);

% Extract Parameters
I0_sdm_opt = opt_params_sdm(1);
n_sdm_opt  = opt_params_sdm(2);
Rs_sdm_opt = opt_params_sdm(3);
Rsh_sdm_opt = opt_params_sdm(4);

fprintf('\nSingle-Diode Extracted Parameters\n');
fprintf('I0  : %.3e A\n', I0_sdm_opt);
fprintf('n   : %.3f\n', n_sdm_opt);
fprintf('Rs  : %.4f Ω\n', Rs_sdm_opt);
fprintf('Rsh : %.2f Ω\n', Rsh_sdm_opt);
fprintf('Final SDM RMSE : %.4e\n', best_rmse_sdm);
fprintf('==============================================\n');

%% 13 Simulate SDM curve and Add to Figure 8
% Calculate I_sdm for the Vfit array to plot it on Figure 8.
I_sdm = zeros(size(Vfit));

for i = 1:length(Vfit)
    I_guess_sdm = I_lambert(i); 
    
    for iter = 1:50
        Vdiode = Vfit(i) - I_guess_sdm * Rs_sdm_opt;
        
        I_new = I0_sdm_opt * (exp(Vdiode / (n_sdm_opt * V_th)) - 1) + ...
                Vdiode / Rsh_sdm_opt;
        
        % Damping factor
        I_guess_sdm = 0.5 * I_guess_sdm + 0.5 * I_new;
        
        % Convergence check
        if abs(I_new - I_guess_sdm) < 1e-12
            break;
        end
    end
    I_sdm(i) = I_guess_sdm;
end

% Bring Figure 8 back to the front and add the SDM plot
figure(8);
hold on;
semilogy(Vfit, abs(I_sdm), 'c-', 'LineWidth', 2.5, 'DisplayName', 'SDM - Particle Swarm');
legend('Location', 'best');
hold off;

% Add the SDM curve to the high-voltage zoom figure as well.
figure(9);
hold on;
semilogy(Vfit, abs(I_sdm), 'c-', 'LineWidth', 2.5, 'DisplayName', 'SDM - Particle Swarm');
legend('Location', 'best');
hold off;

% Calculate SDM R-squared for comparison
I_sdm_interp = interp1(Vfit, I_sdm, V, 'linear', 'extrap');
R2_sdm = 1 - sum((abs(I) - abs(I_sdm_interp)).^2) / sum((abs(I) - mean(abs(I))).^2);
fprintf('SDM Fit Quality R² = %.4f\n\n', R2_sdm);

%% 14. DDM Extraction (Particle Swarm Optimization)
% To compare the analytical Single-Diode Model (Lambert W) against the 
% Double-Diode Model (DDM), we will extract I01, I02, n1, n2, Rs, and Rsh using PSO.

fprintf('\nStarting DDM Extraction via Particle Swarm\n');

% Calculate thermal voltage
V_th = (k * T) / q;

% Define the Objective Function (Calculates Logarithmic RMSE)
% x = [I01, I02, n1, n2, Rs_ddm, Rsh_ddm]
objectiveFunc = @(x) calculate_ddm_rmse(x, V, I, V_th);

% Define Parameter Bounds [Lower Bound; Upper Bound]
% For weak exponentials, allow much higher n values
if exponential_strength < 0.5
    lb = [ 1e-23, 1e-13, 1.0, 1.0, 1e-4, 1e4 ];
    ub = [ 1e-8,  1e-8,  200, 200, 10,   1e8 ];
else
    lb = [ 1e-25, 1e-15, 1.0, 1.5, 1e-4, 1e2 ];
    ub = [ 1e-10, 1e-5,  1.5, 2.5, 50,   1e7 ];
end

% Configure the Swarm Options
options = optimoptions('particleswarm', ...
    'SwarmSize', 200, ...          
    'MaxIterations', 500, ...      
    'Display', 'iter', ...         
    'FunctionTolerance', 1e-8);    

% Run the Optimizer
rng('default'); % Set random seed for repeatability
[opt_params, best_rmse] = particleswarm(objectiveFunc, 6, lb, ub, options);

% Extract Parameters
I01_opt = opt_params(1);
I02_opt = opt_params(2);
n1_opt  = opt_params(3);
n2_opt  = opt_params(4);
Rs_ddm  = opt_params(5);
Rsh_ddm = opt_params(6);

fprintf('\nDouble-Diode Extracted Parameters \n');
fprintf('I01 (Radiative) : %.3e A\n', I01_opt);
fprintf('I02 (SRH/Trap)  : %.3e A\n', I02_opt);
fprintf('n1  (Bulk)      : %.3f\n', n1_opt);
fprintf('n2  (Depletion) : %.3f\n', n2_opt);
fprintf('Rs              : %.4f Ω\n', Rs_ddm);
fprintf('Rsh             : %.2f Ω\n', Rsh_ddm);
fprintf('Final DDM RMSE  : %.4e\n', best_rmse);
fprintf('==============================================\n');

%% 15 Simulate DDM curve and Add to Figure 8
% calculate I_ddm for the Vfit array to plot it on Figure 8.
I_ddm = zeros(size(Vfit));

for i = 1:length(Vfit)
    % Seed the DDM guess with the Lambert W SDM solution for extreme stability
    I_guess_ddm = I_lambert(i); 
    
    for iter = 1:50
        Vdiode = Vfit(i) - I_guess_ddm * Rs_ddm;
        
        I_new = I01_opt * (exp(Vdiode / (n1_opt * V_th)) - 1) + ...
                I02_opt * (exp(Vdiode / (n2_opt * V_th)) - 1) + ...
                Vdiode / Rsh_ddm;
        
        % Damping factor (0.5) to prevent exponential oscillations 
        I_guess_ddm = 0.5 * I_guess_ddm + 0.5 * I_new;
        
        % Convergence check
        if abs(I_new - I_guess_ddm) < 1e-12
            break;
        end
    end
    I_ddm(i) = I_guess_ddm;
end

% Bring Figure 8 back to the front and add the DDM plot
figure(8);
hold on;
semilogy(Vfit, abs(I_ddm), 'm-', 'LineWidth', 2.5, 'DisplayName', 'DDM - Particle Swarm');

% Improve readability by anchoring the lower y-limit at 1e-10.
y_all = [abs(I(:)); abs(I_simple(:)); abs(I_full(:)); abs(I_lambert(:)); abs(I_sdm(:)); abs(I_ddm(:))];
y_all = y_all(isfinite(y_all) & y_all > 0);
if isempty(y_all)
    y_top = 1;
else
    y_top = max(y_all) * 1.2;
end
ylim([1e-10, max(y_top, 1e-9)]);

legend('Location', 'best');
hold off;

% Add the DDM curve to the high-voltage zoom figure and refresh legend.
figure(9);
hold on;
semilogy(Vfit, abs(I_ddm), 'm-', 'LineWidth', 2.5, 'DisplayName', 'DDM - Particle Swarm');

y_zoom_all = [abs(I(:)); abs(I_simple(:)); abs(I_full(:)); abs(I_lambert(:)); abs(I_sdm(:)); abs(I_ddm(:))];
y_zoom_mask_fit = isfinite(Vfit) & (Vfit >= zoom_start) & (Vfit <= max(Vfit));
y_zoom_models = [abs(I_simple(y_zoom_mask_fit)); abs(I_full(y_zoom_mask_fit)); ...
                 abs(I_lambert(y_zoom_mask_fit)); abs(I_sdm(y_zoom_mask_fit)); abs(I_ddm(y_zoom_mask_fit))];
y_zoom_models = y_zoom_models(isfinite(y_zoom_models) & y_zoom_models > 0);
if isempty(y_zoom_models)
    y_zoom_min = 1e-10;
    y_zoom_top = 1;
else
    y_zoom_min = min(y_zoom_models) * 0.85;
    y_zoom_top = max(y_zoom_models) * 1.15;
end
ylim([max(y_zoom_min, 1e-12), max(y_zoom_top, 1.1 * max(y_zoom_min, 1e-12))]);

legend('Location', 'best');
hold off;

% Calculate DDM R-squared for comparison
I_ddm_interp = interp1(Vfit, I_ddm, V, 'linear', 'extrap');
R2_ddm = 1 - sum((abs(I) - abs(I_ddm_interp)).^2) / sum((abs(I) - mean(abs(I))).^2);
fprintf('DDM Fit Quality R² = %.4f\n\n', R2_ddm);



%% HELPER FUNCTION: SDM RMSE Calculation
function rmse = calculate_sdm_rmse(params, V_meas, I_meas, V_th)
    I0  = params(1); 
    n   = params(2); 
    Rs  = params(3); 
    Rsh = params(4);
    
    V_internal = V_meas - I_meas .* Rs;
    I_calc = I0 .* (exp(V_internal ./ (n .* V_th)) - 1) + ...
             (V_internal ./ Rsh);
                
    error = log10(abs(I_meas) + 1e-15) - log10(abs(I_calc) + 1e-15);
    rmse = sqrt(mean(error.^2));
end

%% HELPER FUNCTION: DDM RMSE Calculation 
function rmse = calculate_ddm_rmse(params, V_meas, I_meas, V_th)
    I01 = params(1); I02 = params(2); 
    n1  = params(3); n2  = params(4); 
    Rs  = params(5); Rsh = params(6);
    
    V_internal = V_meas - I_meas .* Rs;
    I_calc = I01 .* (exp(V_internal ./ (n1 .* V_th)) - 1) + ...
             I02 .* (exp(V_internal ./ (n2 .* V_th)) - 1) + ...
             (V_internal ./ Rsh);
                
    error = log10(abs(I_meas) + 1e-15) - log10(abs(I_calc) + 1e-15);
    rmse = sqrt(mean(error.^2));
end