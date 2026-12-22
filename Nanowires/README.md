# Strain and disorder in superconducting nanowires

This MATLAB package calculates the low-energy states of a proximitized semiconductor nanowire with Rashba spin–orbit coupling, Zeeman splitting and superconducting pairing. It solves a finite Bogoliubov–de Gennes (BdG) Hamiltonian with open boundaries for a **single chain** or a **strip of coupled chains**.

Use these models to track where low-energy states localize as strain, disorder or the Zeeman field changes. For example, you can keep one impurity configuration fixed, compare one-sided and symmetric strain, and then separate the effects of the band-edge shift from changes in hopping and spin–orbit coupling.

| Calculation | [1D wire](1D) | [Quasi-1D strip](Quasi1D) |
|---|---|---|
| Spatial distribution | Two Majorana-component densities along the wire | Energy-filtered density across the strip and a disorder map |
| Spectral observables | BdG spectrum, splitting and finite-size excitation scale | Low-energy eigenpairs, splitting and finite-size excitation scale |
| Majorana polarization | Signed sums over the two halves | Normalized complex polarization in each half and their correlation |
| Strain | One-sided or symmetric along the wire | One-sided or symmetric along the length, across the width, or both |
| Disorder | Clean, 7 stored realizations, or generated | Clean, 15 stored realizations, or generated |
| Parameter studies | Field sweeps, response comparisons, signed coefficient scans and $M(x)$ | Configurable fixed-field calculations and functions for custom sweeps |

[Quick start](#quick-start) · [Scripts](#choosing-a-script) · [Parameters](#model-parameters) · [Strain](#strain-profiles) · [Band-edge response](#strain-response-channels) · [Disorder](#disorder) · [Sweeps](#parameter-sweeps) · [Examples](#worked-examples) · [Outputs](#interpreting-the-results) · [Export](#saving-results) · [File reference](#file-reference) · [Manuscript figures](#reproducing-the-manuscript-figures)

## Quick start

The examples were tested with **MATLAB R2023b**. Generating new 1D disorder uses `normrnd` from Statistics and Machine Learning Toolbox. Clean and stored runs and the strip disorder generator use base MATLAB.

Start in the `Nanowires` directory of a writable local copy of the repository. This directory contains the `1D` and `Quasi1D` subdirectories. Save any open work first. The main scripts clear workspace variables, and `Wavefunction_plot_all4.m` closes open figures. Run each model from its own folder. Both folders contain a function named `VIMP_generate.m` with different inputs. If MATLAB reports an input-count error, run `which VIMP_generate -all` and check that the intended folder appears first.

**Single chain.** Run this block in the MATLAB Command Window. The figure shows the two component densities. The four numbers are the splitting and excitation scale in units of $\Delta$, followed by the left and right polarizations.

```matlab
cd('1D')
Wavefunction_plot
disp([deltaE_pair/delta, xi/delta, MPx_L, MPx_R])
cd('..')
```

**Coupled chains.** This block produces a density map and the corresponding disorder map. The last three numbers are the two polarization magnitudes and the real part of their correlation.

```matlab
cd('Quasi1D')
Quasi1Dwire_Wavefunction
disp([deltaE_pair/delta, xi/delta, mod_MP_L, mod_MP_R, real(results.correlator)])
cd('..')
```

| Supplied example | Expected output, rounded |
|---|---|
| 1D, symmetric strain 2.5%, stored realization 4 | `[0.053251  0.320074  -0.521392  0.521392]` |
| Strip, longitudinal symmetric strain 4%, stored realization 15 | `[0.013566  0.411068  0.957475  0.992861  -0.950639]` |

## Choosing a script

Each script has its own input block. **Replace the existing assignments in a working copy, save the file and run the complete script.** Assignments made at the command prompt before a script runs are cleared or overwritten. For calculations that leave the scripts untouched, use the [worked examples](#worked-examples).

| Objective | Entry point | Settings |
|---|---|---|
| Inspect a 1D state at one field | [Wavefunction_plot.m](1D/Wavefunction_plot.m) | Section 1 for the model and field, Section 3 for disorder |
| Follow the spectrum and polarization as the field changes | [Energy_spectrum_MPOL_plot.m](1D/Energy_spectrum_MPOL_plot.m) | Sections 1–3 for the model, field grid and disorder |
| Compare the three strain responses at one field | [Wavefunction_plot_all4.m](1D/Wavefunction_plot_all4.m) | Sections 1–2. Set a nonzero strain to distinguish the responses. |
| Compare densities and $M(x)$ at different scalar coefficients | [run_Cseries_Wavefunction_plot_all4.m](1D/run_Cseries_Wavefunction_plot_all4.m) | `cfg` block. Check `cfg.make_overview` before running. |
| Repeat a field sweep for several scalar coefficients | [run_Cseries_Energy_spectrum_MPOL_plot.m](1D/run_Cseries_Energy_spectrum_MPOL_plot.m) | `C_values_meV` and the `cfg` block |
| Calculate a quasi-1D strip at one field | [Quasi1Dwire_Wavefunction.m](Quasi1D/Quasi1Dwire_Wavefunction.m) | Section 1 contains the model, strain, disorder, solver and export settings. |

### Relationship between the 1D simulation scripts

Several scripts evaluate the same physical observables using the same underlying Bogoliubov–de Gennes Hamiltonian. They are provided separately to facilitate individual calculations, comparisons between strain-response channels, and systematic parameter studies.

- **Single-configuration calculations.**
  `Wavefunction_plot.m` calculates the spatial distribution of the Majorana components at a fixed Zeeman field, whereas `Energy_spectrum_MPOL_plot.m` calculates the energy spectrum, energy            splitting, excitation scale, and Majorana polarization as functions of the Zeeman field.

- **Comparison of strain-response channels.**
  `Wavefunction_plot_all4.m` compares the scalar band-edge shift, hopping and Rashba spin–orbit modulation, and their combined contribution for the same strain profile and disorder realization.       The corresponding spectral calculations can be performed using `Energy_spectrum_MPOL_plot.m` by selecting each response channel separately.

- **Dependence on the scalar-response coefficient.**
  `run_Cseries_Wavefunction_plot_all4.m` and `run_Cseries_Energy_spectrum_MPOL_plot.m` automate calculations for a specified set of scalar-response coefficients $C_{\varepsilon}$. The former          evaluates the spatial distributions of the Majorana components and the corresponding profiles of $M(x)$ at a fixed Zeeman field. The latter performs a Zeeman-field sweep for each coefficient.

The coefficient-series scripts allow the magnitude and sign of $C_{\varepsilon}$ to be varied while keeping the remaining model parameters, strain profile, and disorder realization fixed.

### Organization of the supporting functions

#### Single-coefficient calculations and parameter scans

The coefficient-series scripts use dedicated computational routines to perform repeated calculations.

- `calculate_Cseries_wavefunction_1D.m` evaluates the low-energy states, Majorana-component densities, polarization, and the spatial profile of $M(x)$ for a specified scalar-response coefficient.

- `Energy_spectrum_MPOL_plot_one_C.m` performs a Zeeman-field sweep for a single scalar-response coefficient using the parameters supplied by `run_Cseries_Energy_spectrum_MPOL_plot.m`.

These routines are called automatically by their respective coefficient-series scripts.

#### Additional strain-response comparison

The script `run_four_modes_energy_MPOL.m` provides an extended comparison of the strain-response channels, including an additional reference calculation in which the kinetic diagonal is held fixed under hopping modulation.

The three physical strain-response channels considered in the main analysis are `band_shift_only`, `kinetic_soc_only`, and `combined`.

#### Visualization and data export

The functions with the prefix `Cseries7_` provide individual plots, comparative layouts, graphical labels, and data visualization for the coefficient-dependent calculations. They are called automatically by the corresponding simulation scripts.

The comparative overview layouts require seven scalar-response coefficients. For calculations involving any other number of coefficients, set `cfg.make_overview = false`.

#### Relationship between the 1D and quasi-1D implementations

The `1D` and `Quasi1D` directories are organized as self-contained simulation packages.

Both directories contain `build_strain_model_1D.m`. The quasi-1D implementation uses this function to construct the strain-dependent coefficients along the longitudinal and transverse directions through `build_strain_model_quasi1D.m`.

Both directories also contain a function named `VIMP_generate.m`, with separate implementations for the respective system geometries. The 1D implementation specifies the impurity density per micrometre, whereas the quasi-1D implementation specifies the impurity density per lattice site.

Each simulation should therefore be executed from its corresponding model directory.

#### Quasi-1D diagonalization and physical observables

The quasi-1D implementation separates the numerical solution of the BdG Hamiltonian from the evaluation of physical observables.

- `solve_low_energy_quasi1D.m` calculates the eigenvalues and eigenvectors using the selected numerical solver.
- `diagnostics_quasi1D.m` evaluates the low-energy spectral quantities, spatial densities, Majorana polarization, and polarization correlation.

Both functions are called by `Quasi1Dwire_Wavefunction.m`.

#### Validation routines

- `validate_Cseries_graphics_fix.m` checks the graphical functionality required for the coefficient-dependent spectral plots before performing the field sweeps.

- `validate_quasi1D.m` performs numerical consistency checks on a reduced lattice, including Hermiticity, particle-hole symmetry, the single-chain limit, agreement between full and sparse diagonalization, and selected properties of Majorana polarization.

## Model parameters

The parameter functions set the geometry and unstrained energy scales. The plotting scripts set the chemical potential `mu`, Zeeman energy `h`, strain and disorder. Energies are in **meV**. A setting of `h = 4*delta` means a Zeeman energy of $4\Delta$, or 1.2 meV for the default gap.

| Parameter | Single chain | Coupled strip |
|---|---|---|
| Parameter function | [paramset(0)](1D/paramset.m) | [paramsetquasi1D(0)](Quasi1D/paramsetquasi1D.m) |
| Sites | `N = 400` | `Nx = 400` along the wire, `Ny = 5` across it |
| BdG matrix dimension | 1,600 | 8,000 |
| Grid spacing `as` | 50 Å = 5 nm | 50 Å = 5 nm |
| Effective mass | $0.03m_e$ | $0.03m_e$ |
| Hopping | `t0` ≈ 50.79976 meV | `tx0` and `ty0` ≈ 50.79976 meV each |
| Rashba bond amplitude | `alpha0` = 5 meV | `alpha0` and `alphay0` = 5 meV each |
| Induced gap | `delta` = 0.3 meV | `delta` = 0.3 meV |
| Chemical potential in the main plot | `3.3333*delta` | `3*delta` |
| Zeeman energy in the main plot | `4*delta` | `5.33333*delta` |

For a smaller strip, `paramsetquasi1D(1)` selects 100 × 5 sites and a **0.6 meV gap**. Choose clean or generated disorder for this size. The stored strip arrays require 400 × 5 sites. The supplied 1D parameter function accepts only set 0. Its stored arrays and the clean profile returned by `VIMP_stored(0)` all contain 400 elements.

The strip uses `mu_reference = 'legacy_center'`, with kinetic diagonal $K_x+K_y-2t_{y0}$. For `'band_bottom'` the diagonal is $K_x+K_y$. To preserve the same Hamiltonian when switching from the first convention to the second, increase `mu` by `2*ty0` for a strip with more than one chain.

## Strain profiles

`epsilon0` is the maximum longitudinal strain as a nonnegative fraction. For instance, `0.02` represents 2%. With normalized coordinate $s_i=(i-1)/(N-1)$, the profile controls where the strain is largest.

| `profile_flag` | Site strain | Spatial interpretation |
|---|---|---|
| `'one'` or `'linear'` | $\varepsilon_0 s_i$ | Zero at the first site, maximum at the last site |
| `'both'` or `'symmetric'` | $2\varepsilon_0\lvert s_i-1/2\rvert$ | Equal maxima at the two ends, minimum at the center |

In a 400-site symmetric wire the two central sites have strain $\varepsilon_0/399$. Internal bonds use the mean of the strains at their two endpoints.

**Single chain.** Set `epsilon0 = 0.02` and `profile_flag = 'one'` for a 2% ramp toward the right end. Changing only `profile_flag` to `'both'` applies the same maximum at both ends. Use `epsilon0 = 0` for the unstrained reference.

**Strip.** The additional parameter `epsilon0_y` controls strain across the width. Both directions use the same `profile_flag`, each with its own normalized coordinate.

| Example | `epsilon0` | `epsilon0_y` | `profile_flag` |
|---|---:|---:|---|
| Unstrained strip | 0 | 0 | `'both'` |
| Longitudinal ramp | 0.02 | 0 | `'one'` |
| Symmetric longitudinal strain | 0.02 | 0 | `'both'` |
| Transverse ramp | 0 | 0.01 | `'one'` |
| Symmetric transverse strain | 0 | 0.01 | `'both'` |
| Symmetric strain along both directions | 0.02 | 0.005 | `'both'` |

## Strain response channels

The **profile** specifies the mechanical strain at each site. The **response channel** determines which electronic parameters change. Both models support the same three physical channels.

| `study_mode` | Scalar potential | Hopping and Rashba amplitudes |
|---|---|---|
| `'band_shift_only'` | Strain dependent | Fixed |
| `'kinetic_soc_only'` | Zero strain-induced shift | Strain dependent |
| `'combined'` | Strain dependent | Strain dependent |

In `'kinetic_soc_only'` and `'combined'`, the kinetic diagonal is the sum of the neighboring half-bond hoppings. Hopping and Rashba modulation can also be separated. For example, in `'kinetic_soc_only'` set `strain_opts.gamma_alpha = 0` and `strain_opts.beta_alpha2 = 0` to isolate hopping. Set `gamma_t` and `beta_t2` to zero instead to isolate Rashba modulation.

### Scalar coefficient and sign

The site potential is $V_{\varepsilon}=C_{\varepsilon}\varepsilon+C_2\varepsilon^2$. The code calls the linear coefficient **`Ceps1_meV`** and the quadratic coefficient **`Ceps2_meV`**. These are phenomenological energy scales. The reference choice `strain_opts.scalar_response = 'manuscript_reference'` sets $C_{\varepsilon}=2t_0$ and $C_2=0$ along the wire.

For the linear response at positive strain, a positive coefficient raises the band edge and reduces $\mu_{\mathrm{eff}}=\mu-V_{\mathrm{dis}}-V_{\varepsilon}$. A negative coefficient has the opposite effect. The resulting localization depends on the field and the spatial disorder profile.

For a different value or sign, select `'custom'`. Changing `Ceps1_meV` alone leaves the reference value active. The following assignments specify a negative response for the 1D wire.

```matlab
study_mode = 'combined';
strain_opts.scalar_response = 'custom';
strain_opts.Ceps1_meV = -t0;
strain_opts.Ceps2_meV = 0;
```

At 2% strain this gives a local shift of about −1.016 meV at the strained endpoint. For a prescribed linear shift of +0.6 meV at 2%, choose `Ceps1_meV = 0.6/0.02`, or 30 meV. In `'combined'`, setting both scalar coefficients to zero retains the hopping and Rashba responses.

**Strip coefficients.** Use `tx0` and `ty0` for the two hopping scales. The transverse direction inherits the longitudinal settings unless an option with the `_y` suffix overrides it. The two scalar terms add. This example gives them opposite signs.

```matlab
study_mode = 'combined';
epsilon0 = 0.02;
epsilon0_y = 0.005;
strain_opts.scalar_response = 'custom';
strain_opts.Ceps1_meV = -tx0;
strain_opts.Ceps2_meV = 0;
strain_opts.scalar_response_y = 'custom';
strain_opts.Ceps1_meV_y = 0.5*ty0;
strain_opts.Ceps2_meV_y = 0;
```

### Bond coefficients

For bond strain $e$, the hopping and Rashba factors are $1-\gamma_t e+\beta_t e^2$ and $1-\gamma_\alpha e+\beta_\alpha e^2$. The parameter functions supply the unstrained amplitudes.

| Fields in `strain_opts` | Default | Effect |
|---|---:|---|
| `gamma_t`, `gamma_alpha` | 1 each | Linear changes of hopping and Rashba coupling |
| `beta_t2`, `beta_alpha2` | 0 each | Quadratic changes of the bond amplitudes |
| `gamma_t_y`, `gamma_alpha_y`, `beta_t2_y`, `beta_alpha2_y` | Inherited | Independent transverse coefficients for the strip |

## Disorder

Use `disorder_flag = 'clean'` for a uniform background, `'stored'` for a repeatable impurity realization or `'generated'` for a new random sample. Both stored and generated arrays represent chemical-potential variations `dmu_dis`. The plotting scripts convert them to the Hamiltonian potential through `Vdis = -dmu_dis`.

### Stored realizations

| Model | Index | Selection in the main script |
|---|---|---|
| 1D | 1–7, each with 400 sites | Set `disorder_flag = 'stored'` and change `disorder_configuration` **inside `case 'stored'`**. Index 0 returns a clean wire. |
| Quasi-1D | 1–15, each a 5 × 400 array | Set `disorder_flag = 'stored'` and `disorder_configuration` in Section 1. |
| 1D coefficient scans | 1–7 | Set `cfg.disorder_flag = 'stored'` and `cfg.stored_configuration` in the input block. |

For a second 1D sample, set `disorder_flag = 'stored'` and replace the assignment in the stored branch with `disorder_configuration = 2`. For the strip, set `disorder_flag = 'stored'` and `disorder_configuration = 3` in Section 1. The indices belong to separate libraries.

The stored realizations can also differ in disorder strength or density. For a comparison at fixed statistical parameters, check the comments beside each array or use generated disorder and vary only the seed. A stored profile can be inspected before diagonalization by running the corresponding block from its model folder.

```matlab
% In 1D
figure
plot(VIMP_stored(2))
xlabel('Site')
ylabel('Chemical-potential variation (meV)')
```

```matlab
% In Quasi1D
figure
imagesc(disorderconfigquasi1dny5(3))
axis xy
colorbar
xlabel('Longitudinal site')
ylabel('Chain')
```

### Generated realizations

The generators draw normally distributed impurity amplitudes and apply an exponential spatial decay. Set `disorder_flag = 'generated'`. In the ordinary 1D scripts, replace the values inside `case 'generated'`. For the strip, edit Section 1.

| Parameter | 1D example | Strip example | Meaning |
|---|---|---|---|
| Strength | `V0 = 1.5` | `V0 = 1.5` | Amplitude scale in meV |
| Decay length | `lambda_dis = 20` | `lambda_dis = 10` | Length in nm |
| Impurity density | `nd = 15` | `impdens = 0.05` | Impurities **per μm** in 1D and **per site** in the strip |
| Random seed | `seed = 12` | `seed = 12` | Changing the seed selects another sample |

For the default grids these densities give 30 impurities in the wire and 100 in the strip. Hold the seed, geometry and disorder parameters fixed while comparing strain profiles. In the 1D coefficient scans the corresponding fields are `cfg.V0_meV`, `cfg.lambda_dis_nm`, `cfg.nd_per_um` and `cfg.seed`.

## Parameter sweeps

**Strain response at a fixed field.** Run `Wavefunction_plot_all4.m` with a nonzero `epsilon0` to compare the three channels using the same field and disorder. The script stores the results in `comparison_table`. For a strain series, call the functions in the [worked examples](#worked-examples) in a loop over strain amplitudes and keep the disorder array outside the loop.

**Zeeman field.** In `Energy_spectrum_MPOL_plot.m`, `hvals` sets the sample count and `HH` contains the field energies in meV. To sample $0\leq h/\Delta\leq8$ at 81 equally spaced values, replace both assignments in Section 2.

```matlab
hvals = 81;
HH = linspace(0,8*delta,hvals);
```

The first figure shows the splitting, excitation scale and left polarization. The second plots the spectrum, with the lowest particle-hole pair highlighted. The full eigenvalues are stored in `E`. Fixed axis limits can hide values outside the displayed range.

**Scalar coefficient.** The 1D scans repeat the calculation for each coefficient at fixed disorder. They support `'combined'` and `'band_shift_only'` with a linear scalar response. The two scripts use different variable names.

| Input | Densities and $M(x)$ | Field sweeps |
|---|---|---|
| Script | `run_Cseries_Wavefunction_plot_all4.m` | `run_Cseries_Energy_spectrum_MPOL_plot.m` |
| Three example values | `cfg.C_values_meV = t0*[-1 0 1]` | `C_values_meV = t0*[-1 0 1]` |
| Chemical potential | `cfg.mu = 3*Delta` | `cfg.mu_meV = 3*Delta` |
| Field | `cfg.h_over_Delta = 4` | `cfg.hvals = 106` and `cfg.hc_limits = [0.05 4.01]` |
| Strain and channel | `cfg.epsilon0`, `cfg.profile_flag`, `cfg.study_mode` | Same |
| Three-value scan | `cfg.make_overview = false` | `cfg.make_overview = false` |

> **Set `cfg.make_overview = false` for any list other than seven coefficients.** The supplied wavefunction scan selects one coefficient with the seven-panel overview enabled. Set this flag before running it to avoid an assertion error. For the overview, use seven distinct values such as `t0*[-2 -1 -0.5 0 0.5 1 2]` and set `cfg.make_overview = true`.

The field scan uses limits in units of `hc = sqrt(mu^2 + delta^2)`. Each coefficient requires one full diagonalization per field. Seven coefficients and 106 fields require 742 diagonalizations.

## Worked examples

The following blocks call the numerical functions directly. They can be pasted into the MATLAB Command Window from the specified model folder. Each block is independent.

### Compare three band-edge responses in a disordered wire

In `1D`, this example holds stored realization 2, one-sided 2% strain and the field fixed while changing the sign and magnitude of $C_{\varepsilon}$. The middle panel isolates the bond response. Change `'one'` to `'both'` to repeat the comparison under symmetric strain.

```matlab
[~,t0,alpha0,Delta,N] = paramset(0);
Vdis = -VIMP_stored(2);
C = t0*[-1 0 1];
opts = struct('scalar_response','custom','Ceps2_meV',0);
figure
tiledlayout(numel(C),1)
for j = 1:numel(C)
    opts.Ceps1_meV = C(j);
    r = calculate_Cseries_wavefunction_1D(N,t0,alpha0,Delta, ...
        3.3333*Delta,4*Delta,0.02,'one','combined',opts,Vdis);
    nexttile
    plot(r.x,r.mjA,'r',r.x,r.mjB,'b')
    title(sprintf('C/t0 = %g,  splitting/Delta = %.4g',C(j)/t0,r.deltaE/Delta))
    ylabel('Density')
end
xlabel('x/L')
```

The last result remains in `r`. Inspect `r.M_local`, `r.mu_eff` and `r.mass_zero_crossings_x` to relate the densities to the local potential.

### Compare one-sided and symmetric strain in the same strip

In `Quasi1D`, this example uses the same stored disorder, longitudinal and transverse amplitudes, and scalar coefficients for both profiles. Set the second strain argument, `0.005`, to zero to isolate longitudinal strain.

```matlab
[~,tx0,ty0,aSO,Delta,Nx,Ny] = paramsetquasi1D(0);
Vdis = -disorderconfigquasi1dny5(3);
opts = struct('scalar_response','custom','Ceps1_meV',-tx0, ...
              'Ceps2_meV',0,'scalar_response_y','custom','Ceps1_meV_y',0.5*ty0);
for profile = {'one','both'}
    m = build_strain_model_quasi1D(Nx,Ny,tx0,ty0,aSO,aSO, ...
        0.02,0.005,profile{1},'combined',opts,'legacy_center');
    H = matrix_H_quasi_1Dnanowire(Nx,Ny,m.tx_bond,m.ty_bond, ...
        m.alpha_bond,m.alphay_bond,m.kinetic_diag,3*Delta, ...
        Vdis+m.Vstrain,Delta,4*Delta);
    [vec,d] = solve_low_energy_quasi1D(H,Delta,'sparse',24,1e-12);
    r = diagnostics_quasi1D(vec,d,Nx,Ny,Delta,'largest_component');
    fprintf('%s   splitting/Delta = %.6g   xi/Delta = %.6g\n', ...
        profile{1},r.deltaE_pair/Delta,r.xi/Delta)
end
```

For the inputs above, the splitting in units of $\Delta$ is approximately 0.03640 for the one-sided profile and 0.01938 for the symmetric profile.

## Interpreting the results

Let $E_1$ and $E_2$ be the two lowest positive BdG energies. The splitting is $\delta E=2E_1$, the finite-size excitation scale is $\xi=2E_2$, and the level spacing is $E_{\rm sep}=(\xi-\delta E)/2$. A displayed zero may reflect rounding. The finite-size scale alone does not establish a bulk topological transition.

| Output | Interpretation |
|---|---|
| `mjA`, `mjB` | Lowest-state component densities in the 1D plots, red and blue respectively |
| `MPx_L`, `MPx_R` | Signed left and right polarization sums in 1D |
| `Esplit`, `xi`, `level_spacing` | Energy arrays in the 1D field sweep, in meV |
| `results{j}.M_local` | Spatial profile of $M(x)$ in meV² for coefficient index `j` in the 1D wavefunction scan |
| `mjAA + mjBB` | Energy-filtered density on the strip, indexed by chain and longitudinal site |
| `mod_MP_L`, `mod_MP_R`, `results.correlator` | Magnitudes of the normalized regional strip polarizations and the complex product $P_L P_R^*$ |

The 1D coefficient scan evaluates $M(x)=h^2-\Delta^2-[\mu-V_{\rm dis}(x)-V_{\varepsilon}(x)]^2$. Its sign indicates whether the local criterion is satisfied. Compare the zero crossings with the density peaks, especially when disorder produces several nearby sign changes.

Both models use Gaussian weights $\exp[-(E/(\Delta/25))^2]$ at zero energy. A warning about negligible spectral weight means the normalized polarization should be interpreted alongside the energies and density. The two models use different regional normalizations.

**Strip solver.** `solver_flag = 'sparse'` starts with `num_eigs = 24`, checks residuals and particle-hole pairs, and expands the energy window when needed. The `'full'` option is useful for small reference systems. The default `mp_phase_flag = 'largest_component'` fixes the phase of each eigenvector for the coherent polarization sum. The printed lowest-state magnitudes and correlator provide a separate check.

**Coordinates.** The single-chain density scripts plot `i/N` horizontally. The strain and coefficient-scan profiles use `(i-1)/(N-1)`. Use the same coordinate convention when overlaying arrays.

## Saving results

Choose a different output directory for each strain, disorder realization and response channel. Several filenames are reused between runs. In particular, the 1D spectrum export uses fixed filenames and the wavefunction coefficient scan always writes a CSV summary.

| Script | Export setting | Files |
|---|---|---|
| `Wavefunction_plot.m` | `save_figure = true` and `plot_output_dir` | PNG and PDF |
| `Energy_spectrum_MPOL_plot.m` | `save_figures = true` and `plot_output_dir` in Section 6 | `Energy_Polarization` and `Full_BdG_Spectrum` as PNG, PDF and FIG |
| `Wavefunction_plot_all4.m` | `save_figures = true` and `output_dir` | Individual and comparison plots as PNG and PDF |
| `run_Cseries_Wavefunction_plot_all4.m` | `cfg.save_figures`, `cfg.save_data` and `cfg.output_dir` | PNG, PDF, FIG, `Cepsilon_wavefunction_summary.csv` and `all_C_wavefunction_results.mat` |
| `run_Cseries_Energy_spectrum_MPOL_plot.m` | `cfg.save_figures`, `cfg.save_data` and `cfg.output_dir` | Per-coefficient figures and `Energy_Polarization_data.mat` |
| `Quasi1Dwire_Wavefunction.m` | `save_figure = true` and `plot_output_dir` | Density and disorder maps as FIG and PNG |

To retain a numerical field sweep, run the following immediately after `Energy_spectrum_MPOL_plot`, using a unique filename for each run.

```matlab
T = table(HH(:)/delta,Esplit(:)/delta,xi(:)/delta,MPx_L(:),MPx_R(:), ...
    'VariableNames',{'h_over_Delta','split_over_Delta','xi_over_Delta','P_left','P_right'});
writetable(T,'field_sweep.csv')
```

## File reference

The [script table](#choosing-a-script) lists the main entry points. The functions below expose individual steps for custom calculations.

| Task | 1D | Quasi-1D |
|---|---|---|
| Geometry and energy scales | [paramset.m](1D/paramset.m) | [paramsetquasi1D.m](Quasi1D/paramsetquasi1D.m) |
| Strain-dependent coefficients | [build_strain_model_1D.m](1D/build_strain_model_1D.m) | [build_strain_model_quasi1D.m](Quasi1D/build_strain_model_quasi1D.m) calls its local [1D builder](Quasi1D/build_strain_model_1D.m) for each direction |
| Stored chemical-potential variations | [VIMP_stored.m](1D/VIMP_stored.m) | [disorderconfigquasi1dny5.m](Quasi1D/disorderconfigquasi1dny5.m) |
| Random disorder | [VIMP_generate.m](1D/VIMP_generate.m) | [VIMP_generate.m](Quasi1D/VIMP_generate.m) |
| Hamiltonian assembly | [matrix_H_1Dnanowire.m](1D/matrix_H_1Dnanowire.m) | [matrix_H_quasi_1Dnanowire.m](Quasi1D/matrix_H_quasi_1Dnanowire.m) |
| Spectrum and observables | [calculate_Cseries_wavefunction_1D.m](1D/calculate_Cseries_wavefunction_1D.m) evaluates one coefficient | [solve_low_energy_quasi1D.m](Quasi1D/solve_low_energy_quasi1D.m) and [diagnostics_quasi1D.m](Quasi1D/diagnostics_quasi1D.m) |
| Validation | [validate_Cseries_graphics_fix.m](1D/validate_Cseries_graphics_fix.m) checks plotting support | [validate_quasi1D.m](Quasi1D/validate_quasi1D.m) tests the matrix, solvers and polarization on a small lattice |

<details>
<summary>Additional 1D study and plotting files</summary>

| File | Purpose |
|---|---|
| [run_four_modes_energy_MPOL.m](1D/run_four_modes_energy_MPOL.m) | Optional comparison with an additional fixed-diagonal reference. This runner requires four distinct selectors. Use the ordinary spectrum script separately for the three physical channels. |
| [Energy_spectrum_MPOL_plot_one_C.m](1D/Energy_spectrum_MPOL_plot_one_C.m) | Internal field sweep for one coefficient. The parent scan supplies `Cscan_cfg`. |
| [Cseries7_draw_wave.m](1D/Cseries7_draw_wave.m), [Cseries7_draw_mass.m](1D/Cseries7_draw_mass.m) | Draw the component densities and the $M(x)$ profile with zero crossings. |
| [Cseries7_plot_wave_individual.m](1D/Cseries7_plot_wave_individual.m), [Cseries7_plot_wave_overviews.m](1D/Cseries7_plot_wave_overviews.m) | Arrange density and $M(x)$ panels for one or seven coefficients. |
| [Cseries7_plot_energy_individual.m](1D/Cseries7_plot_energy_individual.m), [Cseries7_plot_energy_overview.m](1D/Cseries7_plot_energy_overview.m) | Plot the field dependence of energy and polarization. |
| [Cseries7_label.m](1D/Cseries7_label.m), [Cseries7_export.m](1D/Cseries7_export.m) | Format coefficient labels and export plots in PDF, PNG and FIG formats. |

</details>

## Reproducing the manuscript figures

[1D panels](#figures-4-to-6-and-10-to-12) · [Fig. 7](#figure-7) · [Fig. 13](#figure-13) · [Fig. 18](#figure-18) · [Figs. 19–20](#figures-19-and-20) · [Reference values](#reference-values)

**Strain-controlled crossover between Majorana and Andreev bound states in disordered superconductor-semiconductor heterostructures**  
Shubhanshu Karoliya, Ekta, and Gargee Sharma

The following settings correspond to Figs. 4–7, 10–13 and 18–20 of the version containing the strain-response schematic in Fig. 2. Use parameter set 0, unit linear hopping and Rashba coefficients, and zero quadratic coefficients. The reference scalar response is `'manuscript_reference'` unless a scan specifies the coefficient explicitly. Panel lettering and composite layouts were assembled separately. Device artwork, the dispersion schematic and graphene calculations are outside this package.

| Model | Disorder array | Strength, decay length and density |
|---|---|---|
| 1D disordered wire | `VIMP_stored(4)` | 2 meV, 20 nm, 20 impurities per μm |
| Disordered strip | `disorderconfigquasi1dny5(15)` | 2 meV, 10 nm, 0.05 impurities per site |

Use the stored arrays to reproduce the particular samples. Identical statistical parameters alone do not specify the same spatial profile.

### Figures 4 to 6 and 10 to 12

In `1D`, use **W** for `Wavefunction_plot.m` and **E** for `Energy_spectrum_MPOL_plot.m`. Set `mu = 3.3333*delta` and `study_mode = 'combined'`. Each value in the final column represents a separate run. The specified fixed field applies to **W** only.

| Figure and panels | Script | Disorder | `profile_flag` | Fixed `h/delta` | `epsilon0` in panel order |
|---|---|---|---|---:|---|
| 4(a-i–iii), 4(b-i–iii) | W, E | `'clean'` | `'both'` | 4 | `0, 0.016, 0.029` |
| 5(a-i–iii), 5(b-i–iii) | W, E | `'stored'`, 4 | `'both'` | 3 | `0, 0.0116, 0.0132` |
| 6(a-i–iii) | W | `'stored'`, 4 | `'both'` | 7.33333 | `0, 0.0104, 0.0286` |
| 6(b-i–iii) | W | `'stored'`, 4 | `'both'` | 5.33333 | `0, 0.02, 0.025` |
| 6(c-i–v) | E | `'stored'`, 4 | `'both'` | Sweep | `0, 0.0104, 0.0286, 0.02, 0.025` |
| 10(a-i), 10(b-i) | W, E | `'clean'` | `'both'` | 4.17 | `0` |
| 11(a-i–vi) | W | `'clean'` | `'one'` | 4.17 | `0, 0.004, 0.008, 0.010, 0.024, 0.029` |
| 11(b-i–v) | E | `'clean'` | `'one'` | Sweep | `0, 0.004, 0.008, 0.010, 0.024` |
| 11(b-vi) | E | `'clean'` | `'one'` | Sweep | `0.032` inferred from the plotted curve. See below. |
| 12(a-i–vi), 12(b-i–vi) | W, E | `'clean'` | `'both'` | 4.17 | `0.005, 0.010, 0.015, 0.020, 0.025, 0.030` |

**Fig. 11(vi).** The fixed-field panel uses 2.90% strain. The 3.20% value for the field sweep was inferred by comparing the plotted curve with calculations on the 106-point grid. To compare the spectrum and spatial density at the same strain as panel (a-vi), run the field sweep with `epsilon0 = 0.029`. At $h/\Delta=6.60517$, the two sweeps give $\xi/\Delta=1.18904$ and $0.98887$ for 2.90% and 3.20%, respectively.

**Field grid.** The 106 values are `HH = linspace(0.05*hc,4.01*hc,106)`, with `hc = sqrt(mu^2 + delta^2)`. The plots use `HH/delta`. The fixed-field densities are calculated at the specified field independently of this grid. Several zero-strain sweeps are identical and can be reused.

The manuscript uses slightly different vertical limits for different groups of plots. For the appearance of Figs. 4–6, 10 and 11, the following optional commands adjust the first plot **after** the field sweep. Figs. 12 and 18 use the default limits. Export the adjusted figure separately if required.

```matlab
yyaxis(ax1,'left')
ylim(ax1,[0 2.2])
yticks(ax1,0:0.5:2)
yyaxis(ax1,'right')
ylim(ax1,[-1 0.05])
yticks(ax1,[-1 -0.5 0])
```

#### Figure 6(d)

Plot the stored chemical-potential variation directly from the `1D` folder.

```matlab
[~,~,~,Delta,N] = paramset(0);
s = (0:N-1)/(N-1);
figure
area(s,VIMP_stored(4)/Delta,'FaceColor',[0 0 0.65],'EdgeColor','none')
xlim([0 1])
box on
xlabel('$x/L$','Interpreter','latex')
ylabel('$-V^{\mathrm{dis}}_1/\Delta$','Interpreter','latex')
```

### Figure 7

Run `Wavefunction_plot.m` for the top row and `run_Cseries_Wavefunction_plot_all4.m` for the corresponding $M(x)$ profiles. In both cases use `'both'`, `'combined'`, $\mu/\Delta=3.3333$ and $h/\Delta=4$. Set the following assignments in the coefficient scan.

```matlab
cfg.mu = 3.3333*Delta;
cfg.h_over_Delta = 4;
cfg.profile_flag = 'both';
cfg.study_mode = 'combined';
cfg.C_values_meV = 2*t0;
cfg.stored_configuration = 4;
cfg.make_overview = false;
```

| Panels | `epsilon0` or `cfg.epsilon0` | `disorder_flag` or `cfg.disorder_flag` | Suggested `cfg.output_dir` | Number of zeros of $M(x)$ |
|---|---:|---|---|---:|
| 7(a-i, a-ii, d) | 0 | `'clean'` | `'Fig7a'` | 0 |
| 7(b-i, b-ii, e) | 0.025 | `'clean'` | `'Fig7b'` | 2 |
| 7(c-i, c-ii, f) | 0.025 | `'stored'`, 4 | `'Fig7c'` | 25 |

The scan stores `results{1}.M_local` in meV² and linearly interpolates zero crossings. For the strained clean wire, the two domain walls are near $x/L=0.07443$ and $0.92557$.

<details>
<summary>Reconstruct the sign maps for Fig. 7(d–f)</summary>

Run the following after each single-coefficient calculation. Green and gray indicate positive and negative $M(x)$. The two dots mark the maxima of the calculated densities. In panel (f), the blue and red maxima occur near $x/L=0.1303$ and $0.6366$. A sign change alone does not imply a separate low-energy mode. This block reproduces the sign regions and peak positions. The rounded outlines and panel titles were arranged separately.

```matlab
r = results{1};
edges = unique([0, r.mass_zero_crossings_x, 1]);
figure('Color','w','Position',[100 100 1050 130]);
hold on
for j = 1:numel(edges)-1
    x = edges(j:j+1);
    positive = interp1(r.x,r.M_local,mean(x)) > 0;
    color = [0.87 0.87 0.87];
    if positive, color = [0.69 0.87 0.53]; end
    patch(x([1 2 2 1]),[0 0 1 1],color,'EdgeColor','none');
end
rectangle('Position',[0 0 1 1],'LineWidth',1.5);
[~,iBlue] = max(r.mjB);
[~,iRed] = max(r.mjA);
scatter([r.x(iBlue) r.x(iRed)],[0.5 0.5],150,[0 0 1; 1 0 0],'filled');
axis([-0.02 1.02 -0.6 1.2]); axis off
text(0,-0.3,'0'); text(1,-0.3,'L');
```

</details>

### Figure 13

In `Quasi1D`, run [Quasi1Dwire_Wavefunction.m](Quasi1D/Quasi1Dwire_Wavefunction.m) once for each row entry below. Keep the following settings in Section 1.

```matlab
mu = 3*delta;
mu_reference = 'legacy_center';
alphay0 = alpha0;
epsilon0_y = 0;
profile_flag = 'both';
study_mode = 'combined';
strain_opts.scalar_response = 'manuscript_reference';
disorder_flag = 'stored';
disorder_configuration = 15;
solver_flag = 'sparse';
num_eigs = 24;
mp_phase_flag = 'largest_component';
```

| Panels | `h` | `epsilon0`, from (i) through (v) |
|---|---|---|
| 13(a) | `3*delta` | `0, 0.0018, 0.002, 0.004, 0.006` |
| 13(b) | `5.33333*delta` | `0, 0.010, 0.016, 0.020, 0.040` |
| 13(c) | Either field | The second figure from any run uses the same stored array. |

The first heatmap displays the energy-filtered density `mjAA + mjBB`. The second displays `Vimp/delta = -Vdis/delta`. To add the color scale in panel (c), run `colorbar(fig_dis.CurrentAxes)` after the script and export that figure. Both heatmaps use `pcolor` with interpolated shading.

### Figure 18

The first row is the unstrained wire. The next three rows compare the physical strain responses at **3% maximum symmetric strain**. All rows use a clean wire, `profile_flag = 'both'` and `mu = 3.3333*delta`. Use `h = 4*delta` for the left column.

| Row | `epsilon0` | `study_mode` for the individual scripts | Expected $\xi/\Delta$ at $h=4\Delta$ |
|---|---:|---|---:|
| I | 0 | `'combined'` | 1.088 |
| a | 0.03 | `'band_shift_only'` | 1.555 |
| b | 0.03 | `'kinetic_soc_only'` | 1.086 |
| c | 0.03 | `'combined'` | 1.546 |

- **Left column.** Run `Wavefunction_plot_all4.m` at `epsilon0 = 0` and again at `epsilon0 = 0.03`. Keep the switch on line 47 at its supplied value of `false`. The three zero-strain profiles coincide. Retain one as row I. Save the first run before starting the second. Alternatively, run `Wavefunction_plot.m` for each table row.
- **Right column.** Run `Energy_spectrum_MPOL_plot.m` separately for the four table rows. The full field sweep replaces the fixed field. `run_four_modes_energy_MPOL.m` includes an additional fixed-diagonal comparison and requires four distinct selectors. It does not generate the unstrained reference plus the three strained rows in a single run.

### Figures 19 and 20

Use [run_Cseries_Wavefunction_plot_all4.m](1D/run_Cseries_Wavefunction_plot_all4.m) in `1D`. Replace the active coefficient assignment. A later assignment to the same variable would override the seven values.

```matlab
cfg.epsilon0 = 0.02;
cfg.mu = 3.3333*Delta;
cfg.h_over_Delta = 4;
cfg.profile_flag = 'both';
cfg.study_mode = 'combined';
cfg.C_values_meV = t0*[-2 -1 -0.5 0 0.5 1 2];
cfg.gamma_t = 1;
cfg.gamma_alpha = 1;
cfg.stored_configuration = 4;
cfg.save_figures = true;
cfg.save_data = true;
cfg.make_overview = true;
```

| Figure | `cfg.disorder_flag` | `cfg.output_dir` | Panels (i)–(vii), $C_{\varepsilon}/t_0$ |
|---|---|---|---|
| 19 | `'clean'` | `'Fig19_clean'` | −2, −1, −½, 0, ½, 1, 2 |
| 20 | `'stored'` | `'Fig20_stored4'` | −2, −1, −½, 0, ½, 1, 2 |

Use `Cseries7_Wavefunctions_2x4` for the density panels (a) and `Cseries7_Local_M_2x4` for the $M(x)$ panels (b). The additional `Cseries7_Paired_Wave_M_7x2` presents the same results in paired rows. At $C_{\varepsilon}=0$ the hopping and Rashba responses remain active.

### Reference values

| Panel | $\delta E/\Delta$ | $\xi/\Delta$ | Left polarization | Right polarization |
|---|---:|---:|---:|---:|
| 4(a-i) | 0.001903 | 1.087652 | −0.994173 | 0.994173 |
| 4(a-ii) | 0.001635 | 1.900547 | −0.998705 | 0.998705 |
| 5(a-iii) | 0.000407 | 0.078251 | −0.970097 | 0.970097 |
| 6(a-ii) | 0.008553 | 0.378937 | −0.946892 | 0.946892 |
| 7(c-i) | 0.053251 | 0.320074 | −0.521392 | 0.521392 |
| 13(a-i) | 0.061555 | 0.411024 | 0.559900 | 0.890722 |
| 13(b-v) | 0.013566 | 0.411068 | 0.957475 | 0.992861 |

The 1D entries give signed half-wire sums. The strip entries give the magnitudes of the normalized complex regional polarizations.
