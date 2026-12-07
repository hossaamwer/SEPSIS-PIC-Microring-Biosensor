# SEPSIS-PIC — Technical Note

## Objective
Develop a reduced-order MATLAB simulation of a multiplexed silicon-nitride
microring biosensor concept for measuring CRP, PCT, and IL-6 in a liquid sample.

## Research question
Can a three-channel microring architecture, combined with a non-functionalized
reference ring, estimate multiple biomarker concentrations under common-mode
temperature and bulk-refractive-index drift, cross-reactivity, and measurement
noise?

## Architecture
A broadband tunable optical source interrogates three functionalized microring
sensors and one reference ring. Each sensing ring is coated with a different
capture receptor. Biomarker binding changes the local effective refractive
index and shifts the ring resonance. The reference ring is assumed not to bind
the target biomarkers and is used to estimate common-mode drift. A readout
algorithm subtracts the reference shift and estimates the three concentrations.

## Model
Equilibrium surface occupancy is represented by the Langmuir expression
theta_j = C_j/(Kd_j+C_j). A first-order exponential is used for illustrative
time response. The vector of binding-induced wavelength shifts is
y = diag(Ksurf) M theta, where M represents cross-reactivity. Common-mode
wavelength drift is represented by S_bulk*delta_n_bulk + K_T*delta_T.
A standard all-pass ring through-port transfer function is used to generate
spectra. Concentrations are reconstructed by inverting the calibrated
cross-sensitivity matrix and applying the inverse Langmuir relation.

## Assumptions and limitations
All biomarker concentrations in the demonstration are synthetic. Kd values,
surface shifts, cross-reactivity, kinetic time constants, and measurement noise
are assumed design parameters, not literature-validated assay constants.
The model does not include full electromagnetic field simulation, detailed
antibody-antigen chemistry, microfluidic transport, nonspecific adsorption,
sample preparation, clinical cohort variability, or clinical classification.
Ideal reference subtraction assumes matched temperature and bulk-index response.
The example -16.6 pm/K thermal coefficient comes from a particular SiN
slot-waveguide ring-sensor study and should not be generalized to another
geometry without calibration.
A real device will have residual mismatch and requires experimental calibration.

CRP, PCT, and IL-6 are adjunctive biomarkers. No single one is sufficient to
diagnose sepsis. This project is a photonic sensing systems simulation, not a
medical device or diagnostic claim.

## Validation
The MATLAB script supports checks of Langmuir limits, resonance-shift direction,
common-mode cancellation, cross-channel decoupling, and noise sensitivity.
These checks should be run and documented before presenting results.

## Planned figures
- Microring transmission spectra.
- Binding occupancy versus time.
- Calibration curves.
- Temperature compensation.
- Cross-reactivity matrix.
- Monte-Carlo concentration-estimation error.

## Conclusion
The demonstrator illustrates how multiplexed microring resonators and a
reference channel could be combined into a photonic biosensing readout.
Performance claims require assay-specific calibration and experimental data.
