# Perturbed Earth–Moon halo orbit families — Floquet analysis

MATLAB code for the revised paper *A Comparative Floquet Study of Perturbed
Earth–Moon Halo Orbit Families: Periodic Orbits, Bicircular
Resonances and Station-Keeping Cost* (A. Osadugba, S. Oyefusi).

Every table, figure and number in the paper is produced by this code.

## Quick start

```matlab
>> run_all_analysis          % everything, in order (a few hours)
```
or one stage at a time:
```matlab
>> run('src/main_01_orbit_families.m')    % families, bifurcations, Richardson seeds
>> run('src/main_02_perturbed_orbits.m')  % orbits re-solved in each perturbed model
>> run('src/main_03_bicircular.m')        % moving Sun: resonant orbits + solar phase
>> run('src/main_04_station_keeping.m')   % Monte-Carlo station-keeping cost
>> run('src/main_05_numerical_checks.m')  % JPL catalogue, tolerances, trace/det checks
>> run('src/make_tables.m')               % writes results/tables/*.tex for LaTeX
```
Requirements: MATLAB R2019b or later (no toolboxes needed; `webread` is used
for the JPL check). Stage 4 runs its Monte-Carlo samples in parallel if the Parallel Computing
Toolbox is installed (otherwise serially). Stages 1-3 also run in GNU Octave 8,
except the figures.

## What each stage does

| Stage | Output | Paper |
|---|---|---|
| 1 Planar Lyapunov families → halo bifurcation (ν₂ = +1) → halo families to NRHO; vertical families; Richardson seeds | `data/families.mat` | Sect. 4.1, Figs. 1–3, Table 2 |
| 2 Every orbit re-solved in each autonomous model (fixed Sun, SRP, lunar J₂, Earth radiation, all) before its monodromy matrix is computed | `data/perturbed.mat` | Sect. 4.2, Fig. 4, Table 3 |
| 3 Bicircular model: p:q synodic-resonant periodic orbits by homotopy on the Sun's mass; one-month finite-time exponents vs Sun phase | `data/bicircular.mat` | Sects. 4.3–4.4, Figs. 5–6, Tables 4–5 |
| 4 x-axis-crossing station keeping, Monte Carlo over navigation/execution errors | `data/station_keeping.mat` | Sect. 4.5, Fig. 7, Table 6 |
| 5 JPL periodic-orbit catalogue benchmark, tolerance study, tr M = Σρ and det M = 1 checks | `data/checks.mat` | Sect. 4.6 |

## Models and parameters
All constants are in `functions/model_params.m` (canonical Earth–Moon units,
μ = 0.0121505856, LU = 384 400 km, TU = 375 200 s; Sun from the bicircular
model; spacecraft A/m = 0.01 m²/kg, C_r = 1.3). Perturbing accelerations, with
explicit vector origins, are in `functions/pert_accel.m`.

## Folder layout
```
functions/   building blocks (dynamics, correctors, continuation, plots)
src/         the five analysis stages and make_tables
data/        saved results (.mat)
results/     figures/ (PDF + PNG), tables/ (LaTeX), run_log.txt
legacy/      scripts of the first submission (kept for transparency, see legacy/README.md)
```

## Note on the first submission
The first version's L1 and L3 orbits were vertical Lyapunov orbits, and its
perturbed multipliers were computed along the unperturbed initial state
(not a periodic orbit of the perturbed model). Both issues are corrected
here; see the paper and `legacy/README.md`.

## License
MIT
