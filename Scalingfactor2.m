%% ScalingFactor.m
% This script calculates the absorbed photon flux and photocurrent density (Jsc)
% Updated to include an Urbach Tail for sub-bandgap absorption.

% 1 Load the data from Excel
if ~exist('AM15_filename', 'var') || isempty(AM15_filename)
    AM15_filename = 'AM1.5Spectrum.xls';
end

filename = AM15_filename; 
data = readmatrix(filename, 'Sheet', 'SMARTS2', 'Range', 'A4:J2005');   % Reads in relevant columns of data

% Extract the specific columns we need
wavelength = data(:, 1);               % Column A (Wavelength in nm)
energy_eV = data(:, 2);                % Column B (Energy in eV) 
spectral_incident_flux = data(:, 8);   % Column H (Spectral Flux) 
incident_photons = data(:, 10);        % Column J (Photons per Bin) 

% 2 Define your Material & Design variables (EDIT THESE VARIABLES!)
if ~exist('z', 'var') |
| isempty(z)
    z = 1e-4;           % Device Thickness (1 micrometer = 1e-4 cm)
end
if ~exist('alpha_constant', 'var') || isempty(alpha_constant)
    alpha_constant = 1e4; % Absorption coefficient above bandgap (constant in cm^-1)
end

if ~exist('Eg_eV', 'var') || isempty(Eg_eV)
    Eg_eV = 1.1;        % Band Gap of the material in eV (Example: Silicon = 1.1 eV)
end
if ~exist('Eu_eV', 'var') || isempty(Eu_eV)
    Eu_eV = 0.015;      % Urbach Energy in eV (e.g., 15 meV). Adjust based on your material's disorder!
end

% 3 Create the Energy-Dependent Absorption Coefficient (Urbach Tail)
alpha_array = zeros(size(energy_eV));

% Above the bandgap: Absorption is constant
above_gap = (energy_eV >= Eg_eV);
alpha_array(above_gap) = alpha_constant;

% Below the bandgap: Absorption decays exponentially (Urbach Tail)
below_gap = (energy_eV < Eg_eV);
alpha_array(below_gap) = alpha_constant .* exp((energy_eV(below_gap) - Eg_eV) / Eu_eV);

% Apply the Beer-Lambert law using the new energy-dependent alpha array
base_absorption = (1 - exp(-alpha_array .* z));

% Calculate the final absorption profile
% No abrupt mask needed anymore; the alpha_array naturally tails off!
absorbed_photons_per_bin = incident_photons .* base_absorption; 


% 4 Integration (Sum) to find total absorbed photons 
total_absorbed_photons = sum(absorbed_photons_per_bin);
fprintf('Total Absorbed Photons (with Eg = %.2f eV and Eu = %.3f eV): %.2e photons/s/m^2\n', Eg_eV, Eu_eV, total_absorbed_photons);


% 5 Calculate the Photocurrent density (Jsc) 
q = 1.602e-19; % electron charge in Coulombs
photocurrent_density_Am2 = total_absorbed_photons * q; % Units: Amps / m^2
% Convert to standard solar cell units (mA/cm^2)
J_sc = photocurrent_density_Am2 * 0.1;
fprintf('Ideal Short-Circuit Current (Jsc): %.2f mA/cm^2\n', J_sc);


% 6 Prepare data for the modified first visual graph
% Applies the new base absorption to the Spectral Flux for plotting
absorbed_spectral_flux = spectral_incident_flux .* base_absorption;
% Calculates the ideal cut-off wavelength for vertical marker
lambda_cutoff = 1240 / Eg_eV;


% 7 Plot Figure 1: Spectral Flux with Urbach Tail
figure; 
plot(wavelength, spectral_incident_flux, 'k--', 'LineWidth', 1.5); % Black dashed (total available)
hold on; 
plot(wavelength, absorbed_spectral_flux, 'b-', 'LineWidth', 1.5); % Blue solid (actual absorbed)

% Adds a vertical red line showing where the nominal Eg is
xline(lambda_cutoff, 'r:', 'LineWidth', 2, 'Label', ['Nominal Eg (' num2str(Eg_eV) ' eV)']);

hold off;

xlabel('Wavelength (nm)');
ylabel('Spectral Photon Flux (photons/s/m^2/nm)');
title(['Incident vs. Absorbed Spectral Flux (Eg = ' num2str(Eg_eV) ' eV, Eu = ' num2str(Eu_eV*1000) ' meV)']);
legend('Incident Flux (Available)', 'Absorbed Flux (Captured)');
grid on;
xlim([min(wavelength) max(wavelength)]); % x-axis range based on data


% 8 Plotting Generation Rate G(z) Profile 
W = z; % Device total thickness

% Create an array of 100 points from the surface (0) to the back of the layer(W)
depths = linspace(0, W, 100); 
G_profile = zeros(length(depths), 1);

% Loop through each depth slice to calculate the total G profile
for i = 1:length(depths)
    current_depth_z = depths(i);
    
    % Use the new alpha_array for G(z) 
    % Sub-bandgap photons now contribute slightly to generation deep in the device
    G_lambda = alpha_array .* incident_photons .* exp(-alpha_array .* current_depth_z);
    G_profile(i) = sum(G_lambda);
end

% Plot Figure 2: G(z) Profile
figure; 
% multiply depths by 1e4 to plot the x-axis in micrometers instead of cm
semilogy(depths * 1e4, G_profile, 'r-', 'LineWidth', 2); 
xlabel('Depth inside device, z (\mum)');
ylabel('Generation Rate, G(z) (pairs/s/cm^3)');
title('Carrier Generation Rate Profile (G(z)) with Urbach Tail');
grid on;