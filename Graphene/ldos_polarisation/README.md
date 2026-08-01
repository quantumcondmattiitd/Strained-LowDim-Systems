# Strain and Disorder Effects on Majorana Modes in Graphene Nanostrips

### Associated manuscript

Shubhanshu Karoliya, Ekta, and Gargee Sharma,
"Strain-controlled crossover between Majorana and Andreev bound states in
disordered superconductor-semiconductor heterostructures",
arXiv:2605.11066v1 (2026).

This repository contains the implementation used to investigate the effects of strain and disorder on Majorana bound states (MBSs) in finite graphene nanostrips with proximity-induced superconductivity. The simulations are performed using the **Kwant** package together with custom modules for system construction, polarization analysis, and local density of states (LDOS) calculations.

---

# Repository Structure

```text
.
├── preview_pol_ldos.ipynb                 # Example workflow
├── function_defining_kwant_syst.py        # Graphene system and BdG Hamiltonian construction
├── functions_for_calculating_pol_ldos.py  # Polarization and LDOS calculations
├── functions_for_plotting.py              # Visualization routines
└── README.md
```

---

# Requirements

The code was developed in **Python 3** and requires the following packages:

- kwant
- numpy
- scipy
- matplotlib
- tinyarray

---

# Workflow

The simulation consists of the following steps:

1. Define the physical and simulation parameters.
2. Construct the strained/disordered graphene nanostrip.
3. Diagonalize the BdG Hamiltonian.
4. Compute the band gap, Majorana mode splitting, polarization, and LDOS.
5. Visualize the results.

---

# 1. Define Physical Parameters

## Fixed Parameters

These parameters define the Hamiltonian and are kept fixed throughout the calculations unless otherwise stated.

| Parameter | Description |
|-----------|-------------|
| `t0` | Nearest-neighbour hopping amplitude |
| `delta` | Superconducting pairing potential |
| `alpha` | Rashba spin-orbit coupling strength |
| `mu` | Chemical potential |
| `beta` | Grüneisen parameter |
| `lambda_decay` | Disorder decay length |
| `V0` | Disorder strength |
| `vmax` | Maximum impurity amplitude |

Example:

```python
t0 = 1.0
delta = 0.2 * t0
alpha = 0.5 * t0
mu = 2.0 * t0
beta = 3.37
V0 = 1.0
lambda_decay = 1.0
vmax = 2.2
```

---

# 2. Choose Simulation Parameters

## Strip Geometry

Select the graphene nanostrip orientation.

```python
strip = "armchair"
```

Available options:

```python
"armchair"
"zigzag"
```

---

## Zeeman Field

The Zeeman field is specified by its Cartesian components

```python
Bx, By, Bz
```

The magnetic field should be applied along the longitudinal direction of the nanostrip.

- **Armchair strip:** extends along the **x-direction**. Set `Bx ≠ 0` and `By = Bz = 0`.
- **Zigzag strip:** extends along the **y-direction**. Set `By ≠ 0` and `Bx = Bz = 0`.

Example:

```python
# Armchair strip
Bx, By, Bz = 0.8 * t0, 0.0, 0.0

# Zigzag strip
Bx, By, Bz = 0.0, 0.8 * t0, 0.0
```

---

## Disorder

```python
Nd = 20
seed_dis = 4
```

where

- `Nd` specifies the number of randomly distributed impurity centers.
- `seed_dis` fixes the random disorder realization.

The default calculations use **20 impurity centers**. Changing `seed_dis` generates a different disorder realization while keeping all other parameters unchanged.

To disable disorder,

```python
Nd = 0
```

---

## Strain

```python
strain = 2.5e-4
flag_str = "yes"
direction = "qx"
```

`flag_str` controls whether strain is included.

```python
"yes"
"no"
```

### Available Strain Profiles

| Direction | Description |
|-----------|-------------|
| `qx` | Linearly increasing uniaxial strain along the x-direction |
| `qy` | Linearly increasing uniaxial strain along the y-direction |
| `both_x` | Symmetric strain profile about the strip centre, increasing towards both x edges |
| `both_y` | Symmetric strain profile about the strip centre, increasing towards both y edges |

---

# 3. Define the Graphene Geometry

The geometry is automatically selected according to the strip orientation.

```python
if strip == "armchair":
    L_size = 513
    W_size = 2.5

if strip == "zigzag":
    L_size = 9
    W_size = 148
```

These dimensions correspond to approximately the same number of lattice sites for both edge terminations.

The simulation boundaries are

```python
x_min, y_min = 1, 0
x_max, y_max = L_size, W_size
```

---

# Running the Simulation

## 1. Construct the System

Build the graphene nanostrip and BdG Hamiltonian using

```python
syst, hamiltonian, d_array = build_system(
    Nd, lambda_decay, V0, seed_dis, flag_str,
    direction, L_size, W_size, x_min, y_min,
    x_max, y_max, mu, Bx, By, Bz, delta, t0, alpha,
    strain, beta
)
```

This function

- constructs the graphene nanostrip,
- applies the selected strain profile,
- generates the disorder potential,
- builds the Bogoliubov–de Gennes (BdG) Hamiltonian,
- returns the Kwant system, BdG Hamiltonian, and disorder profile.

---

## 2. Diagonalize the Hamiltonian

```python
evals, evecs = np.linalg.eigh(hamiltonian)
```

This computes all eigenvalues and eigenvectors of the BdG Hamiltonian.

---

## 3. Compute the Band Gap

The eigenvalues closest to zero energy are used to calculate the bulk band gap and Majorana mode splitting.

```python
i0 = len(evals) // 2

band_gap = evals[i0 + 1] - evals[i0 - 2]
mode_splitting = evals[i0] - evals[i0 - 1]
```

---

## 4. Compute Spatial Polarization

First determine the geometric centre of the nanostrip.

```python
coords = np.array([site.pos for site in syst.sites()])

xs, ys = coords[:, 0], coords[:, 1]

xhalf = (xs.min() + xs.max()) / 2
yhalf = (ys.min() + ys.max()) / 2
```

### Upper–Lower Polarization

```python
up, down = polarization_region(
    evals, evecs, syst,
    xhalf, yhalf,
    delta, omega=0,
    region_type="up_down"
)
```

### Left–Right Polarization

```python
left, right = polarization_region(
    evals, evecs, syst,
    xhalf, yhalf,
    delta, omega=0,
    region_type="left_right"
)
```

Available options

```python
region_type="up_down"
region_type="left_right"
```

---

## 5. Compute the Local Density of States

The LDOS is calculated by summing the contributions of eigenstates within a chosen energy window around zero energy.

```python
xs, ys, density_values = local_density_of_states(
    evals, evecs, syst,
    i0=i0, delta=delta,
    window=100
)
```

| Parameter | Description |
|-----------|-------------|
| `i0` | Index of the zero-energy modes |
| `delta` | Energy broadening parameter |
| `window` | Number of eigenstates included around zero energy |

---

## 6. Visualize the Results

```python
plot_ldos(
    xs, ys, density_values,
    Bx, By, Bz, mu,
    strain, band_gap, mode_splitting,
    direction, up, down, left, right, strip
)
```

This generates the LDOS map together with the relevant physical parameters and calculated quantities.

---

# Simulation Workflow

```text
Choose simulation parameters
            │
            ▼
      build_system()
            │
            ▼
     BdG Hamiltonian
            │
            ▼
     Diagonalization
            │
            ▼
 Eigenvalues & Eigenvectors
      ┌────────┴────────┐
      ▼                 ▼
 Polarization         LDOS
      └────────┬────────┘
               ▼
          plot_ldos()
```

---

# Main Functions

| Function | Purpose |
|----------|---------|
| `build_system()` | Constructs the strained/disordered graphene BdG Hamiltonian |
| `polarization_region()` | Computes Majorana polarization in selected spatial regions |
| `local_density_of_states()` | Calculates the LDOS around zero energy |
| `plot_ldos()` | Generates publication-quality LDOS visualizations |

---

# Reproducibility

The calculations are fully reproducible by fixing the simulation parameters, particularly

```python
seed_dis
strain
strip
```

The disorder realization is uniquely determined by `seed_dis`. Changing only this parameter produces a different impurity configuration while keeping all remaining physical parameters unchanged.

---

# Notes

- Both armchair and zigzag graphene nanostrips are supported.
- Strain can be enabled or disabled using `flag_str`.
- Different strain profiles can be selected through the `direction` parameter.
- The notebook `preview_pol_ldos.ipynb` demonstrates the complete simulation workflow.
- Each Python module contains detailed docstrings and inline comments describing the available functions and their arguments.

## . SUGGESTED CITATION

Please cite the associated preprint when using this code:

Shubhanshu Karoliya, Ekta, and Gargee Sharma,
"Strain-controlled crossover between Majorana and Andreev bound states in
disordered superconductor-semiconductor heterostructures",
arXiv:2605.11066v1 (2026).

BibTeX:

    @article{Karoliya2026Strain,
      title        = {Strain-controlled crossover between Majorana and Andreev
                  bound states in disordered superconductor-semiconductor
                  heterostructures},
      author       = {Karoliya, Shubhanshu and Ekta and Sharma, Gargee},
      year         = {2026},
      eprint       = {2605.11066},
      archivePrefix= {arXiv},
      primaryClass = {cond-mat.mes-hall}
            }
