%% SEPSIS-PIC: Multiplexed SiN Microring Biosensor Simulation
% Demonstrator script modeling a multiplexed photonic ring biosensor.
% Built with base MATLAB functions only.
%
% Note: This is an illustrative engineering and signal-processing simulation, 
% not a clinical diagnostic tool. Parameters like Kd, kinetics, and cross-talk 
% are explicit design assumptions for exploring multi-channel reconstruction.

clear; close all; clc;
rng(7);

%% 1. Define Design Parameters
p.lambda0_nm = [1549.55, 1550.00, 1550.45]; % Nominal resonances [nm]
p.lambdaRef_nm = 1551.00;                  % Non-functionalized reference ring
p.radius_um = 30;                          % Ring radius [um]
p.neff = 1.80;                              % Assumed effective index
p.ng = 1.90;                                % Assumed group index
p.selfCoupling = 0.95;                      % Field self-coupling amplitude
p.roundTripAmplitude = 0.98;                % Round-trip field transmission
p.bulkSensitivity_nm_RIU = 180;             % Scaling reference from literature
p.tempCoeff_pm_K = -16.6;                   % Thermal sensitivity coefficient
p.measurementNoise_pm = 2.0;                % 1-sigma resonance estimation noise

% Biomarkers: CRP [ng/mL], PCT [ng/mL], IL-6 [pg/mL]
p.Kd = [10.0; 0.50; 10.0];                  % Dissociation constants
p.surfaceShiftFullOccupancy_pm = [120; 100; 110];

% Cross-talk matrix M: rows = sensor channel, cols = target biomarker
p.crossTalk = [1.00 0.03 0.02;
               0.02 1.00 0.05;
               0.03 0.04 1.00];

% First-order time constants to approach equilibrium [minutes]
p.tau_min = [5; 4; 3];

%% 2. Setup Synthetic Sample & Binding Kinetics
C_true = [20; 1.0; 30];                     % Synthetic concentrations
theta_eq = C_true ./ (p.Kd + C_true);       % Equilibrium surface occupancy

t_min = linspace(0, 20, 300);
theta_t = zeros(3, numel(t_min));
for k = 1:3
    theta_t(k,:) = theta_eq(k) .* (1 - exp(-t_min ./ p.tau_min(k)));
end

%% Basic Sanity Checks
assert(abs((p.Kd(1)/(p.Kd(1)+p.Kd(1))) - 0.5) < 1e-12, 'Langmuir occupancy must be 0.5 at C = Kd.');
assert(all(diag(p.crossTalk) == 1), 'Cross-talk matrix diagonal must be unity.');

%% 3. Optical Shift & Thermal Disturbance Model
A_pm = diag(p.surfaceShiftFullOccupancy_pm) * p.crossTalk;

% Check matrix conditioning to prevent catastrophic noise amplification
condA = cond(A_pm);
assert(condA < 10, 'Warning: Cross-sensitivity matrix is ill-conditioned.');

bindingShift_pm = A_pm * theta_eq;

% Common-mode environmental offsets
deltaT_K = 1.5;
deltaNbulk_RIU = 2.0e-5;
bulkShift_pm = p.bulkSensitivity_nm_RIU * deltaNbulk_RIU * 1000;
thermalShift_pm = p.tempCoeff_pm_K * deltaT_K;

referenceShift_pm = bulkShift_pm + thermalShift_pm;
rawSensorShift_pm = bindingShift_pm + bulkShift_pm + thermalShift_pm;

% Ideal differential referencing cancels common-mode shifts
differentialShift_pm = rawSensorShift_pm - referenceShift_pm;

%% 4. Noise Injection & Concentration Reconstruction
sigmaDiff_pm = sqrt(2) * p.measurementNoise_pm;
measuredShift_pm = differentialShift_pm + sigmaDiff_pm .* randn(3,1);

% Step 1: Deconvolve cross-sensitivity matrix to estimate surface occupancy (theta)
theta_est = A_pm \ measuredShift_pm;
theta_est = min(max(theta_est, 0), 0.999); % Bound physical occupancy between [0, 1]

% Step 2: Apply inverse Langmuir relation to reconstruct concentrations
C_est = p.Kd .* theta_est ./ (1 - theta_est);

%% 5. Plot Multiplexed Microring Spectra
lambda_nm = linspace(1548.8, 1551.7, 5000);
lambda_m = lambda_nm * 1e-9;
L_m = 2 * pi * p.radius_um * 1e-6;

figure('Name','SEPSIS-PIC | Spectra','Color','w');
hold on; grid on;
labels = {'CRP ring','PCT ring','IL-6 ring','Reference ring'};
colors = lines(4);
allShift_pm = [rawSensorShift_pm; referenceShift_pm];
baseNm = [p.lambda0_nm(:); p.lambdaRef_nm];

for k = 1:4
    lambdaRes_nm = baseNm(k) + allShift_pm(k)/1000;
    phi = 2 * pi * p.ng * L_m .* (1./lambda_m - 1/(lambdaRes_nm*1e-9));
    a = p.roundTripAmplitude;
    r = p.selfCoupling;
    T = (a^2 + r^2 - 2*a*r*cos(phi)) ./ (1 + (a*r)^2 - 2*a*r*cos(phi));
    plot(lambda_nm, 10*log10(max(T,1e-8)), 'LineWidth', 1.4, 'Color', colors(k,:));
end
xlabel('Wavelength (nm)'); ylabel('Through-port transmission (dB)');
title('Multiplexed Microring Transmission Spectra');
legend(labels,'Location','best'); ylim([-35 1]);

%% 6. Plot Binding Kinetics
figure('Name','SEPSIS-PIC | Kinetics','Color','w');
plot(t_min, theta_t(1,:), 'LineWidth', 1.8); hold on;
plot(t_min, theta_t(2,:), 'LineWidth', 1.8);
plot(t_min, theta_t(3,:), 'LineWidth', 1.8);
grid on; xlabel('Time (min)'); ylabel('Surface Occupancy (\theta)');
title('Target Biomarker Capture Kinetics');
legend('CRP','PCT','IL-6','Location','southeast');

%% 7. Plot Single-Channel Calibration Curves
figure('Name','SEPSIS-PIC | Calibration','Color','w');
tiledlayout(1,3,'Padding','compact');
names = {'CRP (ng/mL)','PCT (ng/mL)','IL-6 (pg/mL)'};
for k = 1:3
    nexttile;
    C = logspace(log10(p.Kd(k)/100), log10(p.Kd(k)*100), 300);
    th = C ./ (p.Kd(k) + C);
    shift = p.surfaceShiftFullOccupancy_pm(k) .* th;
    semilogx(C, shift, 'LineWidth', 1.8); grid on;
    xlabel(names{k}); ylabel('Binding Shift (pm)');
    title(['Channel ', num2str(k)]);
end

%% 8. Temperature Drift & Compensation
dT = linspace(-3, 3, 121);
uncomp_pm = p.tempCoeff_pm_K .* dT;
comp_pm = uncomp_pm - uncomp_pm;

figure('Name','SEPSIS-PIC | Thermal Compensation','Color','w');
plot(dT, uncomp_pm, 'LineWidth', 1.8); hold on;
plot(dT, comp_pm, '--', 'LineWidth', 1.8);
grid on; xlabel('Temperature Offset (K)'); ylabel('Apparent Resonance Shift (pm)');
title('Common-Mode Thermal Drift and Reference Subtraction');
legend('Unreferenced Sensor','Differential Reference Sensor','Location','best');

%% 9. Plot Cross-Sensitivity Matrix
figure('Name','SEPSIS-PIC | Cross-Sensitivity','Color','w');
imagesc(p.crossTalk); axis image; colorbar;
xticks(1:3); yticks(1:3);
xticklabels({'CRP','PCT','IL-6'}); yticklabels({'CRP ring','PCT ring','IL-6 ring'});
xlabel('Sample Biomarker'); ylabel('Functionalized Ring');
title('Cross-Reactivity Matrix (M)');

%% 10. Monte-Carlo Uncertainty Analysis
Nmc = 2000;
Cmc = zeros(3, Nmc);
for n = 1:Nmc
    y = differentialShift_pm + sigmaDiff_pm .* randn(3,1);
    th = A_pm \ y;
    th = min(max(th, 0), 0.999);
    Cmc(:,n) = p.Kd .* th ./ (1 - th);
end
relErrPct = 100 * (Cmc - C_true) ./ C_true;

figure('Name','SEPSIS-PIC | Monte Carlo Error','Color','w');
tiledlayout(1,3,'Padding','compact');
for k = 1:3
    nexttile;
    histogram(relErrPct(k,:), 35);
    grid on; xlabel('Relative Error (%)'); ylabel('Count');
    title(names{k});
end
sgtitle('Monte-Carlo Concentration Reconstruction Error (N = 2,000)');

%% 11. Command Window Summary
fprintf('\n================ SEPSIS-PIC SIMULATION SUMMARY ================\n');
fprintf('Matrix Condition Number: %.2f (Good Conditioning)\n', condA);
fprintf('True Concentrations:\n');
fprintf('  CRP: %.2f ng/mL | PCT: %.2f ng/mL | IL-6: %.2f pg/mL\n', C_true(1), C_true(2), C_true(3));
fprintf('Reconstructed Concentrations (Single Noisy Run):\n');
fprintf('  CRP: %.2f ng/mL | PCT: %.2f ng/mL | IL-6: %.2f pg/mL\n', C_est(1), C_est(2), C_est(3));
fprintf('===============================================================\n');