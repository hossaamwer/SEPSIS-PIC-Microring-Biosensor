# SEPSIS-PIC: Multiplexed SiN Microring Biosensor

A one-day MATLAB analytical/circuit-level demonstrator for multiplexed optical
measurement of three sepsis-associated biomarkers: CRP, procalcitonin (PCT),
and IL-6. The project models functionalized microring resonators, a reference
ring, simplified binding response, temperature/bulk-index common-mode drift,
cross-reactivity, measurement noise, and concentration reconstruction.

## Important scope statement

This is an **illustrative engineering simulation**, not a clinical diagnostic
device, patient model, or validated assay. It does not diagnose sepsis.
CRP, PCT, and IL-6 are adjunctive biomarkers; none should be used alone to
diagnose sepsis. Values for Kd, surface shift, cross-reactivity, kinetic time
constants, noise, and synthetic sample concentrations are explicit design
assumptions and must be replaced by assay-specific experimental data.

## Run

1. Open MATLAB.
2. Set the current folder to this repository.
3. Run `src/sepsis_pic_simulation.m`.

The script is designed for base MATLAB (recent release recommended). It uses
`tiledlayout`, `histogram`, `sgtitle`, and standard matrix operations. If your
MATLAB release does not support `tiledlayout` or `sgtitle`, replace those
layouts with separate `figure` windows and `title` calls.

## Model overview

### Surface occupancy
For biomarker j, the equilibrium Langmuir occupancy is

    theta_j = C_j / (Kd_j + C_j)

The time response is represented by a first-order illustrative approximation

    theta_j(t) = theta_eq,j * (1 - exp(-t/tau_j))

This is a reduced model, not a full transport-reaction model of a microfluidic
assay. The time constants are assumed for demonstration.

### Multiplexed response and cross-reactivity

    y_bind = diag(Ksurf) * M * theta

`M` is a cross-reactivity matrix. Its diagonal entries are 1 and off-diagonal
entries are small assumed values. `Ksurf` is the assumed full-occupancy
surface-induced resonance shift per channel.

### Microring spectrum

The all-pass single-bus ring through-port approximation is

    T(phi) = (a^2 + r^2 - 2*a*r*cos(phi)) /
             (1 + (a*r)^2 - 2*a*r*cos(phi))

where `a` is round-trip field transmission, `r` is the self-coupling field
coefficient, and `phi` is phase detuning from resonance.

### Common-mode drift

    delta_lambda_common = S_bulk * delta_n_bulk + K_T * delta_T

The reference ring is assumed to experience the same common-mode shift but no
specific biomarker binding. The example thermal coefficient (-16.6 pm/K) is
taken from a published SiN slot-waveguide ring-sensor study; it is not a
universal coefficient for all SiN ring geometries. Differential subtraction ideally removes the
common-mode contribution. Real devices have mismatch and residual drift; those
should be added in a second iteration.

### Reconstruction

    theta_est = A \ y_measured
    C_est = Kd .* theta_est ./ (1 - theta_est)

This linear inversion is a simplified calibrated readout. A production
algorithm should use constrained nonlinear fitting and measured calibration
curves.

## Figures produced

1. Multiplexed resonance spectra.
2. Illustrative binding kinetics.
3. Per-biomarker calibration curves.
4. Temperature drift before/after reference subtraction.
5. Cross-reactivity matrix.
6. Monte-Carlo relative concentration-estimation error.

## Validation checklist

- Check that zero concentration gives zero ideal binding shift.
- Check that occupancy approaches 1 as concentration becomes much larger than Kd.
- Check that occupancy equals 0.5 at C = Kd.
- Check that resonance minimum moves in the direction of the imposed wavelength shift.
- Check that common-mode temperature shift cancels under ideal reference subtraction.
- Check that setting cross-talk off-diagonal terms to zero decouples channels.
- Check that reducing measurement noise narrows Monte-Carlo error distributions.

## Suggested next improvements

- Replace assumed Kd and surface shifts with published or measured assay data.
- Add residual reference-ring mismatch and temperature-gradient terms.
- Add microfluidic mass transport and analyte depletion.
- Add a nonlinear least-squares concentration estimator with confidence intervals.
- Add a wavelength scan/readout model, detector noise, and resonance-fitting error.
- Compare single-ring, dual-ring, and three-channel multiplexed architectures.

## References
- Gylfason et al. report a SiN slot-waveguide ring sensor temperature
  dependence of -16.6 pm/K and demonstrate differential on-chip referencing:
  https://doi.org/10.1364/OE.18.003226

- Fraunhofer HHI, Photonic Biosensors:
  https://www.hhi.fraunhofer.de/en/departments/hybrid-integration-and-sensing/technologies-and-solutions/hybrid-pics/sin-integration-platform/photonic-biosensors.html
- Fraunhofer IPMS, Photonic Biosensors:
  https://www.ipms.fraunhofer.de/en/Components-and-Systems/Integrated-Photonics/Photonic-Biosensors.html
- Gylfason et al., On-chip temperature compensation in an integrated slot-waveguide
  ring resonator refractive index sensor array, Optics Express (2010):
  https://doi.org/10.1364/OE.18.003226
- Japanese Clinical Practice Guidelines for Management of Sepsis and Septic Shock
  2024 (biomarker interpretation):
  https://pmc.ncbi.nlm.nih.gov/articles/PMC11907869/
- Silicon nitride microring biosensing with integrated filter-bank spectrometer:
  https://pubs.acs.org/doi/10.1021/acssensors.2c02276
