# Strain and Disorder Effects on Majorana Modes in Graphene Nanostrips

### Associated manuscript

Shubhanshu Karoliya, Ekta, and Gargee Sharma,
"Strain-controlled crossover between Majorana and Andreev bound states in
disordered superconductor-semiconductor heterostructures",
arXiv:2605.11066v1 (2026).

This repository contains the implementation used to investigate the effects of strain and disorder on Majorana bound states (MBSs) in finite graphene nanostrips with proximity-induced superconductivity. The simulations are performed using the **Kwant** package together with custom modules for system construction, polarization analysis, and local density of states (LDOS) calculations.

---

# Repository Structure

The repository consists of one main file that reproduces the results and a set of supporting Python modules.

## Main File

```text
preview_pol_ldos.py
```

- Main python file to run the simulations.
- Calls the respective supporting functions from modules in the branch to define a Kwant system, compute polarization, LDOS and plot the LDOS (as presented in the manuscript)

## Supporting Modules

```text
function_defining_kwant_syst.py
functions_for_calculating_pol_ldos.py
functions_for_plotting.py
```

- **function_defining_kwant_syst.py** – Constructs the graphene lattice using Kwant, builds BdG Hamiltonian for a strip type.
- **functions_for_calculating_pol_ldos.py** – Computes the majorana polarization and local density of states (LDOS).
- **functions_for_plotting.py** – Contains plotting and visualization routines used throughout the notebook.

```text
README.md
```

- Documentation describing installation, repository structure, and usage.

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

1. Define the physical parameters.
2. construct graphene lattice system and hamiltonian 
3. Diagonalize the BdG Hamiltonian.
4. Compute the band gap, Majorana mode splitting, polarization, and LDOS.
5. Visualize the results.

---
# 1. Define the Graphene lattice using Kwant for particular parameters
Before constructing the lattice, the simulation parameters are set. The simulation parameters are specified in the main notebook, 'preview_pol_ldos.ipynb'.

## a). Fixed Parameters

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

# b). Varying Parameters

## i). Strip Geometry

As mentioned in the manuscript, we have chosen two types of strips such that number of lattice points (2*N*L) are same for both kind of strips:

```python
N, L = 171, 3      # Zigzag long edges - zigzag strip
N, L = 3, 171      # Armchair long edges - armchair strip
strip = "armchair" # Select "armchair" or "zigzag" based on the N & L
```
To create strip with any specific number of unit cells, once can arbitrarily choose N & L. Make sure to select strip parameter based on which edge is longer in length. 

## ii). Zeeman Field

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

## iii). Disorder

The disorder potential is controlled through

```python
Nd = 20
seed_dis = 4
```

where `Nd` specifies the number of randomly distributed impurity centers and `seed_dis` specifies the random seed used to generate the disorder realization. The default calculations in this work use **20 impurity centers** (`Nd = 20`).

The code provides two options for constructing the disorder configuration:

```python
disorder_conf = "random"
# or
disorder_conf = "manuscript"
```

If `disorder_conf = "random"`, the disorder is generated using the specified values of `Nd` and `seed_dis`. Changing `seed_dis` produces a different disorder realization while keeping all other simulation parameters unchanged. Users can save any generated realization for future use to ensure reproducibility.

If `disorder_conf = "manuscript"`, the exact disorder configuration used to generate a figure in the manuscript is loaded from the corresponding file

```python
flag_disorder_conf = 6      # e.g. 6, 7, 12, 15, ...
```

which loads the file `disorder_fig6.npz` (or the corresponding figure number). The disorder values are assigned by matching the physical lattice coordinates rather than the site ordering, ensuring that the published results are reproduced exactly irrespective of differences in the ordering of `syst.sites()` across different Python or Kwant environments.

To perform calculations without disorder, simply set

```python
Nd = 0
```

In this case, no disorder configuration is generated or loaded, and the parameter `disorder_conf` is ignored.


## iv). Strain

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

## v). Define the Graphene Geometry

The geometry and physical co-ordinates are selected according to the chosen N and L. A predefined function is used to create the box size based on provided unit cells. Please refer to the function "build_system()" in function_definining_kwant_system to see the selected basis-vectors and the selected unit cells consisting of two sublattice A and B. 

```python
    from function_defining_kwant_system import physical_coordinate(N, L) 
    L_size , W_size = physical_coordinate(N, L)
```

The simulation boundaries are chosen with x_min = 1 to avoid obtaining negative co-ordinate due to point size effects of lattice points. 

```python
x_min, y_min = 1, 0 
x_max, y_max = L_size, W_size
```

---


# 2. Construct the System

The notebook then calls 'build_system()' in module 'function_defining_kwant_syst.py' to construct the tight-binding graphene system for the chosen parameters (which are also passed as arguments in the function). 

Build the graphene nanostrip and BdG Hamiltonian using

```python
syst, hamiltonian, d_array = build_system(
    Nd, lambda_decay, V0, seed_dis, flag_str,
    direction, L_size, W_size, x_min, y_min,
    x_max, y_max, mu, Bx, By, Bz, delta, t0, alpha,
    strain, beta, strip=strip, flag_dis=flag_dis,
    disorder_conf= disorder_conf, fig_no = fig_no 
)
```

This function

- constructs the graphene nanostrip,
- applies the selected strain profile,
- generates the disorder potential,
- builds the Bogoliubov–de Gennes (BdG) Hamiltonian,
- returns the Kwant system, BdG Hamiltonian, and disorder profile.

---

# 3. Diagonalize the Hamiltonian

```python
evals, evecs = np.linalg.eigh(hamiltonian)
```

This computes all eigenvalues and eigenvectors of the BdG Hamiltonian.

---

# 4. Compute the band gap, Majorana mode splitting, polarization, and LDOS.

Once the tight-binding hamiltonian is constructed and known, do: 

## i). The eigenvalues closest to zero energy are used to calculate the bulk band gap and Majorana mode splitting.

```python
i0 = len(evals) // 2

band_gap = evals[i0 + 1] - evals[i0 - 2]
mode_splitting = evals[i0] - evals[i0 - 1]
```

---

## ii). Compute Spatial Majorana Polarization

First determine the geometric centre of the nanostrip.

```python
coords = np.array([site.pos for site in syst.sites()])

xs, ys = coords[:, 0], coords[:, 1]

xhalf = (xs.min() + xs.max()) / 2
yhalf = (ys.min() + ys.max()) / 2
```

### a). Upper–Lower Polarization

```python
up, down = polarization_region(
    evals, evecs, syst,
    xhalf, yhalf,
    delta, omega=0,
    region_type="up_down"
)
```

### b).  Left–Right Polarization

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

## iii). Compute the Local Density of States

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

# 5. Visualize the results.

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

# Supporting Functions 

| Function | Purpose |
|----------|---------|
| `build_system()` | Constructs the strained/disordered graphene BdG Hamiltonian |
| `polarization_region()` | Computes Majorana polarization in selected spatial regions |
| `local_density_of_states()` | Calculates the LDOS around zero energy |
| `plot_ldos()` | Generates publication-quality LDOS visualizations |

---

# Reproducibility

The calculations are fully reproducible by fixing the simulation parameters, in particular

```python
seed_dis
strain
strip
```

For a fixed Python/Kwant environment, the disorder realization is uniquely determined by `seed_dis`. However, the internal ordering of lattice sites generated by Kwant may differ across Python versions, Kwant versions, or computing environments. Consequently, regenerating the disorder using only `seed_dis` may not reproduce the exact physical disorder configuration used in the manuscript.

To ensure exact reproducibility, it is recommended to save the generated disorder configuration (`.npz` file) and reload it in subsequent calculations. The code assigns the disorder by matching the physical lattice coordinates rather than the internal site ordering, ensuring that the same disorder realization is reproduced across different systems and software environments.

---

# Notes

- Both armchair and zigzag graphene nanostrips are supported for any arbitrary number of N and L.
- Strain and disorder can be enabled or disabled using `flag_str` and `flag_dis`.
- Different strain profiles can be selected through the `direction` parameter.
- The notebook `preview_pol_ldos.ipynb` demonstrates the complete simulation workflow.
- Each Python module contains detailed docstrings and inline comments describing the available functions and their arguments.

## SUGGESTED CITATION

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
