%% 
%% 
%% Master_Tandem_3Layer_Solar_Cell_Simulation.m

% 3-layer tandem pipeline:
% 1) Optical cascade with photon carry-over between layers
% 2) Dark I-V DDM extraction for each layer from separate CSV files
% 3) Illuminated I-V per layer plus tandem current-matching and MPP analysis

clear; clc; close all;

%%  1. GLOBAL INPUTS

script_dir = fileparts(mfilename('fullpath'));

AM15_filename = 'AM1.5Spectrum.xls';
DarkIV_filenames = {
    'AlGaAsDarkIV.csv', ... % Layer 1
    'Dr_Richards_Dark_IV_Exact_Area.csv', ... % Layer 2
    'GeDarkCurrentDataIV.csv'  ... % Layer 3
};

num_layers = 3;     % number of layers in the tandem stack
if numel(DarkIV_filenames) ~= num_layers
    error('DarkIV_filenames must contain exactly %d files.', num_layers);
end

% Per-layer optical parameters (Input before running code)
Eg_eV = [1.9, 1.31, 0.67]; %band gap 
Eu_eV = [0.008, 0.030, 0.005];  %urbach energy
z_cm = [5e-5, 3e-4, 1e-4];  %depth
alpha_constant_cm = [10e4, 1e4, 10e3];  %absorption coefficient constant

CellArea_cm2 = 1.0;  %cell area in cm^2
Area_m2 = CellArea_cm2 * 1e-4;

% Physical constants
q = 1.602176634e-19; %electron charge in coulombs
k = 1.380649e-23; %Boltzmann constant in J/K
T = 300; %temperature in Kelvin
V_th = (k * T) / q; %thermal voltage in volts at room temperature

%% 2. OPTICAL CASCADE FOR 3 LAYERS



fprintf('\nOptical Cascade (3 Layers)\n');

data_opt = readmatrix(AM15_filename, 'Sheet', 'SMARTS2', 'Range', 'A4:J2005');
wavelength = data_opt(:, 1);
energy_eV = data_opt(:, 2);
spectral_incident_flux = data_opt(:, 8);
incident_photons = data_opt(:, 10);

if any(~isfinite(incident_photons)) || any(incident_photons < 0)
    error('Invalid incident photon data in AM1.5 file.'); 
end % check for valid incident photon data

alpha_layers = zeros(numel(energy_eV), num_layers); %absorption coefficient for each layer and energy
absorbed_photons_layers = zeros(numel(energy_eV), num_layers); %number of photons absorbed in each layer and energy
absorbed_spectral_flux_layers = zeros(numel(energy_eV), num_layers); %spectral flux absorbed in each layer and energy
photons_in_layers = zeros(numel(energy_eV), num_layers); %number of photons entering each layer at each energy

photons_remaining = incident_photons; %initially all photons are available to the first layer
I_ph_layers = zeros(num_layers, 1); %photocurrent generated in each layer based on absorbed photons
J_sc_layers_mAcm2 = zeros(num_layers, 1); %short-circuit current density for each layer in mA/cm^2
total_absorbed_photons_layers = zeros(num_layers, 1); %total number of photons absorbed in each layer (integrated over energy)x

for L = 1:num_layers %loop over each layer in the tandem stack
    photons_in_layers(:, L) = photons_remaining; %record how many photons enter this layer at each energy

    alpha_L = zeros(size(energy_eV)); %absorption coefficient for this layer at each energy
    above_gap = (energy_eV >= Eg_eV(L)); %determine which energies are above the band gap of this layer
    alpha_L(above_gap) = alpha_constant_cm(L); %for energies above the band gap, use the constant absorption coefficient
    below_gap = ~above_gap; %for energies below the band gap, use an exponential tail based on the Urbach energy
    alpha_L(below_gap) = alpha_constant_cm(L) .* exp((energy_eV(below_gap) - Eg_eV(L)) / Eu_eV(L)); % exponential tail below the band gap
    alpha_layers(:, L) = alpha_L;

    absorption_frac = 1 - exp(-alpha_L .* z_cm(L)); %fraction of photons absorbed in this layer based on Beer-Lambert law
    absorbed_L = photons_remaining .* absorption_frac; %number of photons absorbed in this layer at each energy
    absorbed_L = min(max(absorbed_L, 0), photons_remaining); %`ensure absorbed photons do not exceed available photons and are non-negative

    absorbed_photons_layers(:, L) = absorbed_L; %record the absorbed photons for this layer at each energy
    absorbed_spectral_flux_layers(:, L) = spectral_incident_flux .* (absorbed_L ./ max(photons_remaining, 1e-30)); %calculate the absorbed spectral flux for this layer at each energy

    photons_remaining = photons_remaining - absorbed_L; %update the remaining photons for the next layer by subtracting the absorbed photons in this layer
    photons_remaining = max(photons_remaining, 0); %make sure there are no negative photons remaining due to numerical issues

    total_abs = sum(absorbed_L); %integrate the absorbed photons over all energies to get the total absorbed photons for this layer
    total_absorbed_photons_layers(L) = total_abs; %record the total absorbed photons for this layer

    J_sc_layers_mAcm2(L) = total_abs * q * 0.1; %calculate the short-circuit current density for this layer in mA/cm^2 (0.1 converts from A/m^2 to mA/cm^2)
    I_ph_layers(L) = total_abs * q * Area_m2; %calculate the photocurrent generated in this layer by multiplying the total absorbed photons by the charge of an electron and the cell area

    fprintf('Layer %d: Eg=%.2f eV, z=%.2e cm, Jsc=%.2f mA/cm^2, Iph=%.5f A\n', ...
        L, Eg_eV(L), z_cm(L), J_sc_layers_mAcm2(L), I_ph_layers(L)); 
end

figure('Name', 'Optical Cascade: Absorbed Spectral Flux by Layer'); 
plot(wavelength, spectral_incident_flux, 'k--', 'LineWidth', 1.5, 'DisplayName', 'Incident Flux'); hold on; grid on;
colors = lines(num_layers); %use MATLAB's built-in line color order for the layers
for L = 1:num_layers %loop over each layer again to plot the absorbed spectral flux as a function of wavelength for each layer
    plot(wavelength, absorbed_spectral_flux_layers(:, L), '-', 'Color', colors(L,:), 'LineWidth', 1.6, ...
        'DisplayName', sprintf('Layer %d absorbed', L)); %plot the absorbed spectral flux for each layer as a function of wavelength
end
xlabel('Wavelength (nm)');
ylabel('Spectral Photon Flux');
title('Optical Cascade: Flux Absorbed by Each Layer');
legend('Location', 'best');

% DarkIV_DDM uses fixed figure numbers (1 to 9) close earlier optical figures, and recreate a full optical figure set after dark extraction is complete.
close(gcf); %this is done to recreate figures at end ready for report

generation_points_per_layer = 200;
generation_depth_cm = [];
generation_rate_total = [];
generation_rate_layers = cell(num_layers, 1);

cumulative_depth_cm = 0;
for L = 1:num_layers
    local_depth_cm = linspace(0, z_cm(L), generation_points_per_layer);
    G_local = zeros(size(local_depth_cm));

    for idx = 1:numel(local_depth_cm)
        z_local = local_depth_cm(idx);
        G_lambda = alpha_layers(:, L) .* photons_in_layers(:, L) .* exp(-alpha_layers(:, L) .* z_local);
        G_local(idx) = sum(G_lambda);
    end

    if L == 1
        generation_depth_cm = local_depth_cm;
        generation_rate_total = G_local;
    else
        generation_depth_cm = [generation_depth_cm, cumulative_depth_cm + local_depth_cm(2:end)];
        generation_rate_total = [generation_rate_total, G_local(2:end)];
    end

    generation_rate_layers{L} = struct('depth_cm', cumulative_depth_cm + local_depth_cm, 'rate', G_local);
    cumulative_depth_cm = cumulative_depth_cm + z_cm(L);
end

layer_boundaries_cm = cumsum(z_cm(1:end-1));
layer_boundaries_um = layer_boundaries_cm * 1e4;
generation_run_stamp = datestr(now, 'yyyymmdd_HHMMSS');
generation_output_dir = fullfile(script_dir, 'GenerationRate_Outputs', generation_run_stamp);
if ~exist(generation_output_dir, 'dir')
    mkdir(generation_output_dir);
end

figure('Name', 'Optical Cascade: Generation Rate vs Depth');
semilogy(generation_depth_cm * 1e4, generation_rate_total, 'r-', 'LineWidth', 2.0);
hold on; grid on;
for b = 1:numel(layer_boundaries_um)
    xline(layer_boundaries_um(b), 'k:', 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
xlabel('Depth inside device, z (\mum)');
ylabel('Generation Rate, G(z) (pairs/s/cm^3)');
title('Carrier Generation Rate Profile Across 3 Layers');
xlim([0, sum(z_cm) * 1e4]);

generation_fig_fig = fullfile(generation_output_dir, sprintf('GenerationRate_Profile_3Layer_%s.fig', generation_run_stamp));
generation_fig_png = fullfile(generation_output_dir, sprintf('GenerationRate_Profile_3Layer_%s.png', generation_run_stamp));
savefig(gcf, generation_fig_fig);
print(gcf, generation_fig_png, '-dpng', '-r300');

%% 3. DARK I-V DDM EXTRACTION (3 .csv files with dark I-V data for each layer)



fprintf('\nDark I-V DDM Extraction (3 Layers) \n');

dark_data = cell(num_layers, 1); %to store the raw dark I-V data for each layer, which will be used for plotting and analysis later
ddm_params = struct('I01', zeros(num_layers,1), 'I02', zeros(num_layers,1), ...
                    'n1', zeros(num_layers,1), 'n2', zeros(num_layers,1), ...
                    'Rs', zeros(num_layers,1), 'Rsh', zeros(num_layers,1), ...
                    'rmse', zeros(num_layers,1)); %to store the extracted DDM parameters for each layer, including the RMSE of the fit for quality assessment
legacy_dark_figures = cell(num_layers, 1); %to store the cloned figures generated during the dark I-V extraction for each layer, which will be reformatted and exported at the end of the script

for L = 1:num_layers
    filename = DarkIV_filenames{L}; %get the filename for the current layer
    use_workspace_filename = true; % set to true to use the filename from the workspace variable, which allows for dynamic filenames if needed. If false, it will use the filename directly from the cell array.

    figs_before = findall(groot, 'Type', 'figure'); %record the existing figures before running the dark I-V extraction so that it can identify which new figures are created by the DarkIV_DDM script for this layer
    run(fullfile(script_dir, 'DarkIV_DDM.m')); %run the dark I-V extraction script, which is expected to read the specified CSV file, perform DDM fitting, and generate figures. The script should use the filename variable that we set here for the current layer.
    figs_after = findall(groot, 'Type', 'figure');  %record the figures after running the dark I-V extraction so that it can identify which new figures were created by the DarkIV_DDM script for this layer. alows cloning of figures with new names and then close the originals.
    new_dark_figs = setdiff(figs_after, figs_before); %identify the new figures created by the DarkIV_DDM script for this layer by comparing the figure handles before and after running the script. This allows us to clone only the relevant figures for this layer and avoid interference from any other figures that may have been open before.
    legacy_dark_figures{L} = clone_figures_with_prefix(new_dark_figs, sprintf('Layer %d DarkIV_DDM', L)); %clone the new figures created by the DarkIV_DDM script for this layer and give them a new name prefix that includes the layer number. This allows for keeping the original figures generated by the DarkIV_DDM script intact while creating new copies that can be format and export later without affecting the originals. The cloned figures are stored in a cell array for later use.
    close(new_dark_figs); %closes the figures 

    if ~exist('I01_opt', 'var') || ~exist('I02_opt', 'var') || ~exist('n1_opt', 'var') || ~exist('n2_opt', 'var') || ~exist('Rs_ddm', 'var') || ~exist('Rsh_ddm', 'var')
        error('DarkIV_DDM.m did not produce expected DDM outputs for layer %d.', L); %check that the expected DDM parameters were produced by the DarkIV_DDM, throw error if any are missing 
    end

    ddm_params.I01(L) = I01_opt; %store I01 for this layer in the ddm_params struct array for later use and analysis
    ddm_params.I02(L) = I02_opt; % store I02 for this layer in the ddm_params struct array for later use and analysis
    ddm_params.n1(L)  = n1_opt; %store n1 for this layer in the ddm_params struct array for later use and analysis
    ddm_params.n2(L)  = n2_opt; %store n2 for this layer in the ddm_params struct array for later use and analysis
    ddm_params.Rs(L)  = Rs_ddm; %store Rs for this layer in the ddm_params struct array for later use and analysis. 
    ddm_params.Rsh(L) = Rsh_ddm; %store Rsh for this layer in the ddm_params struct array for later use and analysis
    if exist('best_rmse', 'var') 
        ddm_params.rmse(L) = best_rmse; %store the RMSE of the DDM fit for this layer in the ddm_params struct array for later use and analysis.
    else
        ddm_params.rmse(L) = NaN;
    end

    if exist('V', 'var') && exist('I', 'var') %if the DarkIV_DDM script produced V and I variables in the workspace, use those for the dark I-V data for this layer.
        dark_data{L} = struct('V', V, 'I', I, 'filename', DarkIV_filenames{L}); %store the dark I-V data for this layer in the dark_data cell array for later use and analysis, including the filename for reference
    else
        [V_dark, I_dark] = load_dark_iv_robust(DarkIV_filenames{L}); %if the DarkIV_DDM script did not produce V and I variables, attempt to load the dark I-V data directly from the CSV file using a robust loading function that can handle various formats and clean the data. This ensures that the dark I-V data for this layer even is available ifthe DarkIV_DDM script does not output it in the expected way.
        dark_data{L} = struct('V', V_dark, 'I', I_dark, 'filename', DarkIV_filenames{L}); %store the dark I-V data for this layer in the dark_data cell array for later use and analysis, including the filename for reference
    end

    fprintf('Layer %d dark fit (%s): I01=%.3e, I02=%.3e, n1=%.3f, n2=%.3f, Rs=%.4f, Rsh=%.2f, RMSE=%.3e\n', ...
        L, DarkIV_filenames{L}, ddm_params.I01(L), ddm_params.I02(L), ddm_params.n1(L), ddm_params.n2(L), ...
        ddm_params.Rs(L), ddm_params.Rsh(L), ddm_params.rmse(L)); %print out the extracted DDM parameters for this layer in a formatted way for easy reference and comparison between layers. This includes the filename, I01, I02, n1, n2, Rs, Rsh, and RMSE of the fit.
end 


%% 3.1 COMBINED OPTICAL INCIDENT VS ABSORBED PLOT (ALL 3 LAYERS)




fprintf('\n Combined Optical Incident vs Absorbed Plot \n'); 

figure('Name', 'Optical: Incident vs Absorbed by 3 Layers'); 
plot(wavelength, spectral_incident_flux, 'k--', 'LineWidth', 1.8, 'DisplayName', 'Incident Flux');
hold on; grid on;
for L = 1:num_layers
    layer_incoming_flux = spectral_incident_flux .* (photons_in_layers(:, L) ./ max(incident_photons, 1e-30)); 
    layer_absorption_frac = absorbed_photons_layers(:, L) ./ max(photons_in_layers(:, L), 1e-30);
    layer_absorbed_flux = layer_incoming_flux .* layer_absorption_frac;

    plot(wavelength, layer_absorbed_flux, '-', 'Color', colors(L,:), 'LineWidth', 1.8, ...
        'DisplayName', sprintf('Layer %d absorbed', L));
end
xlabel('Wavelength (nm)');
ylabel('Spectral Photon Flux');
title('Incident vs Absorbed Spectral Flux (3-Layer Tandem)');
legend('Location', 'best');
xlim([min(wavelength), max(wavelength)]);


%%  4. ILLUMINATED I-V FOR EACH LAYER



fprintf('\nIlluminated I-V Per Layer\n');

V_ill_layers = cell(num_layers, 1); %to store the voltage arrays for the illuminated I-V curves for each layer, which will be used for plotting and analysis later. Each cell will contain the voltage array corresponding to the illuminated I-V curve for that layer.
I_ill_layers = cell(num_layers, 1); %to store the current arrays for the illuminated I-V curves for each layer, which will be used for plotting and analysis later. Each cell will contain the current array corresponding to the illuminated I-V curve for that layer.
metrics = struct('I_sc', zeros(num_layers,1), 'V_oc', zeros(num_layers,1), ...
                 'FF', zeros(num_layers,1), 'P_mpp', zeros(num_layers,1), ...
                 'V_mpp', zeros(num_layers,1), 'I_mpp', zeros(num_layers,1)); %to store the performance metrics extracted from the illuminated I-V curves for each layer, including short-circuit current (I_sc), open-circuit voltage (V_oc), fill factor (FF), maximum power point (P_mpp), voltage at MPP (V_mpp), and current at MPP (I_mpp). This will allow for easy comparison of the performance of each layer under illumination.

for L = 1:num_layers
    [V_ill, I_ill, m] = simulate_illuminated_ddm_curve( ...
        I_ph_layers(L), ddm_params.I01(L), ddm_params.I02(L), ddm_params.n1(L), ddm_params.n2(L), ...
        ddm_params.Rs(L), ddm_params.Rsh(L), V_th); %simulate the illuminated I-V curve for this layer using the extracted DDM parameters and the photocurrent generated from the optical cascade. This function will solve the implicit DDM equation under illumination to get the voltage and current arrays for the illuminated I-V curve, as well as extract the performance metrics from that curve.

    V_ill_layers{L} = V_ill; %store the voltage array for the illuminated I-V curve for this layer in the V_ill_layers cell array for later use and analysis
    I_ill_layers{L} = I_ill; %store the current array for the illuminated I-V curve for this layer in the I_ill_layers cell array for later use and analysis
    metrics.I_sc(L) = m.I_sc; %store the short-circuit current for this layer in the metrics struct array for later use and analysis
    metrics.V_oc(L) = m.V_oc; %store the open-circuit voltage for this layer in the metrics struct array for later use and analysis
    metrics.FF(L)   = m.FF; %store the fill factor for this layer in the metrics struct array for later use and analysis
    metrics.P_mpp(L)= m.P_mpp; %store the maximum power for this layer in the metrics struct array for later use and analysis
    metrics.V_mpp(L)= m.V_mpp; %store the voltage at maximum power for this layer in the metrics struct array for later use and analysis
    metrics.I_mpp(L)= m.I_mpp; %store the current at maximum power for this layer in the metrics struct array for later use and analysis

    fprintf('Layer %d illuminated: Isc=%.4f A, Voc=%.4f V, FF=%.2f%%, Pmax=%.4f W\n', ...
        L, m.I_sc, m.V_oc, 100*m.FF, m.P_mpp); 

end

figure('Name', 'Illuminated I-V Curves: 3 Layers');
hold on; grid on;
for L = 1:num_layers 
    plot(V_ill_layers{L}, I_ill_layers{L}, 'LineWidth', 2.0, 'Color', colors(L,:), ...
        'DisplayName', sprintf('Layer %d', L)); %plot the illuminated I-V curve for each layer
end
yline(0, 'k--'); xline(0, 'k--');
xlabel('Voltage (V)');
ylabel('Current (A)');
title('Illuminated I-V Curves for 3-Layer Tandem Subcells');
legend('Location', 'best');

x_min = min(cellfun(@(v) min(v(:)), V_ill_layers));
x_max = max(cellfun(@(v) max(v(:)), V_ill_layers));
xlim([x_min, x_max]);
ylim([-0.2, 0.1]);


%%  5. TANDEM CURRENT MATCHING & MPP



fprintf('\n  Tandem Current Matching and MPP \n');

I_oper_series = min(metrics.I_sc); %the operating current for the tandem stack under current-matching conditions
I_grid = linspace(0, I_oper_series, 400); %create a current grid from 0 to the series operating current, used to calculate the voltages

V_tandem = zeros(size(I_grid)); %initialise the tandem voltage array
for L = 1:num_layers
    V_layer_at_I = voltage_at_current(I_grid, V_ill_layers{L}, I_ill_layers{L});
    V_tandem = V_tandem + V_layer_at_I; %the voltage of the tandem stack at each current point
end

P_tandem = I_grid .* V_tandem; %calculate the power of the tandem stack
[P_mpp_tandem, idx_mpp_t] = max(P_tandem); %find the maximum power point for the tandem stack and its index in the current grid
I_mpp_tandem = I_grid(idx_mpp_t); %the current at the maximum power point for the tandem stack
V_mpp_tandem = V_tandem(idx_mpp_t); %the voltage at the maximum power point for the tandem stack
V_oc_tandem = V_tandem(1); %the open circuit voltage for the tandem stack is the voltage at zero current

fprintf('Series operating current limit (current-matched): %.4f A\n', I_oper_series);
fprintf('Tandem MPP: V=%.4f V, I=%.4f A, Pmax=%.4f W\n', V_mpp_tandem, I_mpp_tandem, P_mpp_tandem);

V_oper_layers = zeros(num_layers, 1); %calculate the operating voltage for each layer at the series operating current 
P_oper_layers = zeros(num_layers, 1); %calculate the operating power for each layer at the series operating current
for L = 1:num_layers
    V_oper_layers(L) = voltage_at_current(I_oper_series, V_ill_layers{L}, I_ill_layers{L}); %the operating voltage for this layer at the series operating current
    P_oper_layers(L) = I_oper_series * V_oper_layers(L); %the operating power for this layer at the series operating current
end


figure('Name', 'Tandem: Current Matching');
subplot(2,1,1);
bar(1:num_layers, metrics.I_sc, 0.55, 'FaceColor', [0.3 0.6 0.85]); hold on; grid on;
yline(I_oper_series, 'r--', 'LineWidth', 1.8, 'DisplayName', 'Series operating current');
yline(I_mpp_tandem, 'g--', 'LineWidth', 1.8, 'DisplayName', 'Tandem MPP current');
xticks(1:num_layers);
xticklabels({'Layer 1', 'Layer 2', 'Layer 3'});
xlabel('Subcell');
ylabel('Current (A)');
title('Current Matching Across 3 Layers');
legend('I_{sc} per layer', 'Series operating current', 'Tandem MPP current', 'Location', 'best');


figure('Name', 'Tandem: I-V / P-V with MPP');
yyaxis left;
plot(V_tandem, I_grid, 'b-', 'LineWidth', 2.0); hold on;
plot(V_mpp_tandem, I_mpp_tandem, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
ylabel('Current (A)');

yyaxis right;
plot(V_tandem, P_tandem, 'm-', 'LineWidth', 2.0);
ylabel('Power (W)');

xlabel('Tandem Voltage (V)');
title(sprintf('Tandem I-V / P-V with MPP (V_{oc}=%.3f V)', V_oc_tandem));
grid on;


figure('Name', 'Standalone Layer Comparison');
for L = 1:num_layers
    subplot(num_layers, 1, L);
    plot(V_ill_layers{L}, I_ill_layers{L}, 'LineWidth', 2.0, 'Color', colors(L,:), ...
        'DisplayName', sprintf('Layer %d I-V', L));
    hold on; grid on;
    plot(V_oper_layers(L), I_oper_series, 'ko', 'MarkerSize', 7, 'MarkerFaceColor', 'k', ...
        'DisplayName', 'Series operating point');
    plot(metrics.V_mpp(L), metrics.I_mpp(L), 'rs', 'MarkerSize', 7, 'MarkerFaceColor', 'r', ...
        'DisplayName', 'Standalone MPP');
    yline(I_oper_series, 'k:', 'HandleVisibility', 'off');
    ylabel('Current (A)');
    title(sprintf('Layer %d as Standalone Cell', L));
    legend('Location', 'best');
    if L == num_layers
        xlabel('Voltage (V)');
    end
end

linkaxes(findall(gcf, 'Type', 'axes'), 'y');
ylim([-0.2, 0.1]);






%%  6.1. SAVE OUTPUTS

output_path = fullfile(script_dir, 'MasterPipelineOutputs_3Layer.mat');
save(output_path, ...
    'AM15_filename', 'DarkIV_filenames', 'Eg_eV', 'Eu_eV', 'z_cm', 'alpha_constant_cm', ...
    'CellArea_cm2', 'Area_m2', 'q', 'k', 'T', 'V_th', ...
    'wavelength', 'energy_eV', 'spectral_incident_flux', 'incident_photons', ...
    'photons_in_layers', 'absorbed_photons_layers', 'alpha_layers', 'absorbed_spectral_flux_layers', ...
    'total_absorbed_photons_layers', 'J_sc_layers_mAcm2', 'I_ph_layers', ...
    'generation_depth_cm', 'generation_rate_total', 'generation_rate_layers', 'layer_boundaries_cm', 'layer_boundaries_um', ...
    'generation_run_stamp', 'generation_output_dir', 'generation_fig_fig', 'generation_fig_png', ...
    'dark_data', 'ddm_params', 'V_ill_layers', 'I_ill_layers', 'metrics', ...
    'I_oper_series', 'I_grid', 'V_tandem', 'P_tandem', 'I_mpp_tandem', 'V_mpp_tandem', 'P_mpp_tandem', 'V_oc_tandem');

fprintf('Saved 3-layer tandem outputs to: %s\n', output_path);
fprintf('3-Layer Tandem Master Pipeline Complete\n');

%% THE HELPER FUNCTIONS

function [V_clean, I_clean] = load_dark_iv_robust(filename) 
    % LOAD_DARK_IV_ROBUST: Reads and cleans real-world dark I-V data
    
    % 1. Read data as a table to easily search headers
    opts = detectImportOptions(filename);
    T = readtable(filename, opts);
    varNames = T.Properties.VariableNames;
    
    % 2. Identify the Voltage Column
    % Primary search: 'V' or 'Voltage'
    v_idx = find(contains(varNames, 'V', 'IgnoreCase', true) | contains(varNames, 'Voltage', 'IgnoreCase', true), 1);
    % Fallback: Check for 'x' (common in generic CSVs where x=voltage, y=current)
    if isempty(v_idx)
        v_idx = find(strcmpi(varNames, 'x'), 1);
    end
    if isempty(v_idx)
        error('Could not find a Voltage column in %s (tried: V, Voltage, x)', filename);
    end
    V_raw = T{:, v_idx};
    
    % 3. Identify the Current Column (Avoid Current Density 'J' or 'sci' duplicates)
    i_idx = [];
    for i = 1:length(varNames)
        name = varNames{i};
        if (contains(name, 'Current', 'IgnoreCase', true) || contains(name, 'I', 'IgnoreCase', true)) ...
           && ~contains(name, 'J', 'IgnoreCase', true) ...
           && ~contains(name, 'sci', 'IgnoreCase', true)
            i_idx = i;
            break; % Grab the first match
        end
    end
    % Fallback: Check for 'y' (common in generic CSVs where x=voltage, y=current)
    if isempty(i_idx)
        i_idx = find(strcmpi(varNames, 'y'), 1);
    end
    if isempty(i_idx)
        error('Could not find a Current (A) column in %s (tried: Current, I, y)', filename);
    end
    I_raw = T{:, i_idx};
    
    % Ensure numeric conversion in case scientific notation was read as text
    if istext(V_raw) || iscell(V_raw)
        V_raw = str2double(V_raw);
    end
    if istext(I_raw) || iscell(I_raw)
        I_raw = str2double(I_raw);
    end
    
    fprintf('Loaded %s: V type=%s, I type=%s | V: %.6e to %.6e | I: %.6e to %.6e\n', ...
        filename, class(V_raw), class(I_raw), min(V_raw), max(V_raw), min(I_raw), max(I_raw));
    
    % 4. Strip out any NaN (Not a Number) rows
    valid_mask = ~isnan(V_raw) & ~isnan(I_raw);
    V = V_raw(valid_mask);
    I = I_raw(valid_mask);
    
    % Keep the imported current values unchanged.
    % If a dataset is already log-transformed, convert it before running this script.
    
    % 5. Handle Negative Noise and Exact Zeros (THE FIX FOR REAL DATA)
    I = abs(I); % Convert negative instrument noise to positive
    zero_mask = (I == 0); 
    V(zero_mask) = [];
    I(zero_mask) = []; % Exact zeros break log10(), so we strip them
    
    % 7. Sort Data without collapsing duplicates so the trace matches the source CSV.
    [V, sort_idx] = sort(V);
    I = I(sort_idx);
    
    % 8. Final Sanity Check
    if numel(V) < 20
        error('Insufficient usable data points after cleaning in file: %s', filename);
    end

    V_clean = V;
    I_clean = I;
end


function rmse = calculate_ddm_rmse(params, V_meas, I_meas, V_th) %function to calculate the RMSE of the DDM fit given the parameters, measured voltage and current, and thermal voltage. This is used as the objective function for optimization during the DDM fitting process. It calculates the internal voltage by accounting for series resistance, then computes the calculated current from the DDM equation using the provided parameters. Finally, it computes the error between the log of the measured current and the log of the calculated current, and returns the root mean square error as a measure of fit quality.
    I01 = params(1); I02 = params(2);
    n1 = params(3); n2 = params(4);
    Rs = params(5); Rsh = params(6);

    V_internal = V_meas - I_meas .* Rs;
    I_calc = I01 .* (exp(V_internal ./ (n1 .* V_th)) - 1) + ...
             I02 .* (exp(V_internal ./ (n2 .* V_th)) - 1) + ...
             (V_internal ./ Rsh);

    err = log10(abs(I_meas) + 1e-15) - log10(abs(I_calc) + 1e-15);
    rmse = sqrt(mean(err.^2));
end

function [V_ill, I_ill, metrics] = simulate_illuminated_ddm_curve(I_ph, I01, I02, n1, n2, R_s, R_sh, V_th) %function to simulate the illuminated I-V curve for a solar cell given the photocurrent and DDM parameters. It first estimates a reasonable voltage range for the illuminated I-V curve based on the photocurrent and ideality factor, then iteratively solves the implicit DDM equation at each voltage point to get the corresponding current under illumination. It uses fsolve to find the current that satisfies the DDM equation for each voltage point. After obtaining the illuminated I-V curve, it extracts key performance metrics such as short-circuit current (I_sc), open-circuit voltage (V_oc), fill factor (FF), maximum power point (P_mpp), voltage at MPP (V_mpp), and current at MPP (I_mpp) for analysis.
    Voc_guess = max((n1 * V_th) * log(max(I_ph / max(I01, 1e-30), 1 + 1e-12)), 0.05);
    V_ill = linspace(0, Voc_guess * 1.15, 220);
    I_ill = zeros(size(V_ill));

    fsolve_options = optimoptions('fsolve', 'Display', 'off');
    I_guess = max(I_ph, 0);

    for i = 1:numel(V_ill)
        ddm_eq = @(I_var) I_ph ...
            - I01 * (exp((V_ill(i) + I_var * R_s) / (n1 * V_th)) - 1) ...
            - I02 * (exp((V_ill(i) + I_var * R_s) / (n2 * V_th)) - 1) ...
            - (V_ill(i) + I_var * R_s) / R_sh ...
            - I_var;

        I_ill(i) = fsolve(ddm_eq, I_guess, fsolve_options);
        if I_ill(i) > 0
            I_guess = I_ill(i);
        else
            I_guess = 0;
        end
    end

    P = V_ill .* I_ill;
    [P_mpp, mpp_idx] = max(P);
    V_mpp = V_ill(mpp_idx);
    I_mpp = I_ill(mpp_idx);

    I_sc = interp1(V_ill, I_ill, 0, 'pchip', 'extrap');

    valid_idx = I_ill > -0.1 * max(I_ph, 1e-12);
    I_for_voc = I_ill(valid_idx);
    V_for_voc = V_ill(valid_idx);
    [I_for_voc, sort_idx] = sort(I_for_voc);
    V_for_voc = V_for_voc(sort_idx);
    [I_for_voc, unique_idx] = unique(I_for_voc, 'stable');
    V_for_voc = V_for_voc(unique_idx);
    V_oc = interp1(I_for_voc, V_for_voc, 0, 'pchip', 'extrap');

    FF = P_mpp / max(I_sc * V_oc, 1e-30);

    metrics = struct('I_sc', I_sc, 'V_oc', V_oc, 'FF', FF, ...
                     'P_mpp', P_mpp, 'V_mpp', V_mpp, 'I_mpp', I_mpp);
end

function V_at_Iq = voltage_at_current(I_query, V_curve, I_curve) %function to find the voltage corresponding to a given current (or array of currents) on an I-V curve defined by V_curve and I_curve. It first checks for valid finite values in the curve, then sorts the curve by current and removes duplicates. Finally, it uses interpolation to find the voltage at the queried current values, allowing for extrapolation if the query is outside the range of the curve. This is used to find the operating voltage for each layer at the series operating current during the tandem current matching analysis.
    valid = isfinite(V_curve) & isfinite(I_curve);
    Vv = V_curve(valid);
    Iv = I_curve(valid);

    [Iv_sorted, sort_idx] = sort(Iv, 'ascend');
    V_sorted = Vv(sort_idx);
    [Iv_unique, unique_idx] = unique(Iv_sorted, 'stable');
    V_unique = V_sorted(unique_idx);

    if numel(Iv_unique) < 2
        V_at_Iq = zeros(size(I_query));
        return;
    end

    V_at_Iq = interp1(Iv_unique, V_unique, I_query, 'pchip', 'extrap');
end

function cloned_figs = clone_figures_with_prefix(fig_handles, prefix) %function to clone a set of figure handles and give the cloned figures new names with a specified prefix. This is used during the dark I-V extraction process to create copies of the figures generated by the DarkIV_DDM script for each layer, allowing us to keep the original figures intact while creating new ones that can be formatted and exported later without affecting the originals. The function takes in the figure handles to clone and a prefix string to add to the figure names. It returns an array of handles to the cloned figures.
    fig_handles = fig_handles(isgraphics(fig_handles, 'figure'));
    cloned_figs = gobjects(0);

    for i = 1:numel(fig_handles)
        src = fig_handles(i);

        src_name = string(get(src, 'Name'));
        if strlength(strtrim(src_name)) == 0
            src_name = "Figure_" + string(src.Number);
        end

        dst = figure('Name', sprintf('%s - %s', prefix, char(src_name)));
        src_axes = findall(src, 'Type', 'axes');
        src_axes = flipud(src_axes); % Preserve visual stacking order.
        src_legends = findall(src, 'Type', 'Legend');
        src_children = [src_axes(:); src_legends(:)];
        if ~isempty(src_children)
            try
                copyobj(src_children, dst);
            catch
                for a = 1:numel(src_axes)
                    copyobj(src_axes(a), dst);
                end
            end
        end

        try
            set(dst, 'Color', get(src, 'Color'));
        catch
        end

        cloned_figs(end+1, 1) = dst; %#ok<AGROW>
    end
end

