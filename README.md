# Floquet Stability Analysis of Halo Orbits
## Earth-Moon Cislunar Dynamics Framework

A MATLAB framework for analyzing the stability of periodic halo orbits in the Circular Restricted Three-Body Problem (CR3BP) using Floquet theory and perturbation modeling.

---

## Quick Start

### Prerequisites
- MATLAB R2019b or later
- Optimization Toolbox

### Installation
```bash
cd floquet_stability_analysis
setup_paths
```

### Run Complete Analysis
```matlab
run_all_analysis
```

This generates:
- **data/** - 5 MAT files with numerical results
- **results/** - 10+ analysis plots (PNG files)

---

## Analysis Workflow

### Step 1: Design Halo Orbits
```matlab
main_01_halo_orbit_design
```
**Output**: `data/refined_orbits.mat`
- Refined initial conditions for L1, L2, L3 halo orbits
- Periods and amplitudes
- Convergence metrics

### Step 2: Floquet Stability Analysis
```matlab
main_02_floquet_stability
```
**Output**: `data/stability_results.mat`
- Monodromy matrices
- Floquet multipliers (eigenvalues)
- STM evolution plots

### Step 3: Perturbation Analysis
```matlab
main_03_srp_perturbation
main_04_perturbation_suite
```
**Output**: `data/perturbation_results.mat`
- Solar radiation pressure effects
- Lunar J2, Earth albedo, Sun gravity
- Comparative stability metrics

### Step 4: Extract Results for Publication
```matlab
extract_paper_tables
```
**Output**: Formatted tables (copy-paste into Word/LaTeX)
- Table 1: Refined orbital initial conditions
- Table 2: Floquet multipliers (unperturbed)
- Table 3-4: Perturbed multipliers
- Table 5: Error metrics

---

## Key Parameters

| Parameter | Value | Description |
|-----------|-------|---|
| μ | 0.0121505856 | Earth-Moon mass ratio |
| LU | 384,400 km | Canonical length unit |
| TU | 375,200 s | Canonical time unit |
| **L1 z-amplitude** | 0.01 LU | 3,844 km |
| **L2 z-amplitude** | 0.02 LU | 7,688 km |
| **L3 z-amplitude** | 0.03 LU | 11,532 km |

---

## Results Summary

### Refined Halo Orbits
Three canonical halo orbits designed around L1, L2, L3 with periodicity errors < 1e-10.

### Floquet Stability
Eigenvalue analysis shows:
- **L1, L2**: Marginally stable (multipliers near unit circle)
- **L3**: Stable configuration
- **Solar gravity**: 88-98% Floquet shift (most destabilizing)
- **J2, SRP, Albedo**: < 5% effects

### Perturbation Ranking
1. **Solar gravity** - Dominant effect
2. **Lunar J2** - Modest (~1-5%)
3. **Earth albedo** - Minor (< 1%)
4. **Solar radiation pressure** - Minimal (< 1%)

---

## File Organization

```
floquet_stability_analysis/
├── src/
│   ├── main_01_halo_orbit_design.m
│   ├── main_02_floquet_stability.m
│   ├── main_03_srp_perturbation.m
│   ├── main_04_perturbation_suite.m
│   ├── main_07_error_analysis.m
│   └── main_08_corrector_convergence.m
├── functions/              # Custom functions
├── data/                   # Generated MAT files
├── results/                # Generated plots
├── setup_paths.m
├── run_all_analysis.m
└── extract_paper_tables.m
```

---

## Usage Examples

### Extract specific values
```matlab
load('data/refined_orbits.mat')
L1_period = periods(1)
L2_initial_state = orbit_states(2, 1:6)

load('data/stability_results.mat')
L1_floquet = floquet_multipliers{1}
L1_max_eigenvalue = max(abs(L1_floquet))
```

### Run single analysis
```matlab
main_01_halo_orbit_design    % Just orbit design
main_02_floquet_stability    % Just stability analysis
```

### Customize parameters
Edit these in main scripts:
- `Az_km_list` - Halo orbit amplitudes
- `odeset('RelTol', ...)` - Integration accuracy
- Perturbation parameters in main_04

---

## Output Files

### Data Files (data/)
- `refined_orbits.mat` - Orbit trajectories, periods, initial conditions
- `stability_results.mat` - Monodromy matrices, Floquet multipliers
- `perturbation_results.mat` - Perturbed stability results
- `error_analysis_results.mat` - Error metrics

### Plots (results/)
- `floquet_multipliers.png` - Unit circle visualization
- `perturbation_comparison.png` - All perturbations
- `monte_carlo_analysis.png` - Sensitivity analysis
- `corrector_convergence.png` - Algorithm performance

---

## Methodology

**Orbit Refinement**: Single-shooting differential correction with half-period symmetry
- Convergence tolerance: ||F|| < 1e-10
- Integration tolerances: RelTol=1e-12, AbsTol=1e-12
- Typical iterations: 15-25

**Stability Analysis**: Floquet theory via monodromy matrix eigenvalues
- State Transition Matrix (STM) integrated as 42D system
- Full period integration with variational equations
- High-precision eigenvalue computation

**Perturbations**: Modeled as accelerations in CR3BP
- Solar gravity: Constant Sun position [389, 0, 0] LU
- Lunar J2: J2 = 2.032e-4, R_moon = 1737.1 km
- Earth albedo: Reflected + thermal radiation
- Solar radiation pressure: P0 = 4.56e-6 N/m²

---

## Performance

| Task | Time |
|------|------|
| Orbit design | 3-5 min |
| Floquet analysis | 1 min |
| Each perturbation | 1-5 min |
| Error analysis (1000 MC) | 3 min |
| **Total** | **~15 min** |

---

## References

- Howell, K. C. (1984). Three-dimensional periodic halo orbits. *Celestial Mechanics*, 32(1), 53-71.
- Richardson, D. L. (1980). Analytic construction of periodic orbits about the collinear points. *Celestial Mechanics*, 22(3), 241-253.
- Gómez, G., et al. (2001). Dynamics and mission design near libration points. World Scientific.

---

## License

MIT License - See LICENSE file

---

**Questions?** See COMPLETE_FIX_GUIDE.md or check inline code comments.

**Last Updated**: August 2025
