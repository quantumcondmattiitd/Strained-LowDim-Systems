# Strain-Dependent Majorana Polarization Calculations

### Associated manuscript

Shubhanshu Karoliya, Ekta, and Gargee Sharma,
"Strain-controlled crossover between Majorana and Andreev bound states in
disordered superconductor-semiconductor heterostructures",
arXiv:2605.11066v1 (2026).

This script computes the evolution of the low-energy spectrum and Majorana polarization as a function of strain for a graphene nanostrip with proximity-induced superconductivity. For each strain value, the Bogoliubov–de Gennes (BdG) Hamiltonian is constructed and exactly diagonalized, and the Majorana polarization is evaluated. Independent strain values are distributed across multiple CPU cores using Python's `multiprocessing` module to reduce computation time. The simulations can also be executed on high-performance computing (HPC) clusters for improved computational efficiency. The results presented in the manuscript were obtained using the IIT Delhi High Performance Computing (HPC) facility, which is acknowledged in the manuscript.

---

# Workflow

1. Define all varying simulation parameters in `parameters.py`.
2. Run `parallel_code_for_strain.py` to obtain (`.npz`) polarization and spectral data for the chosen strain range.
3. Run `plot_vs_strain.py` to obtain the strain dependence figues. 

---

# 1.  Simulation Parameters

All user-defined parameters are contained in `parameters.py`.

| Parameter | Description |
|-----------|-------------|
| `Nd` | Number of impurity centers. Set `Nd = 0` to disable disorder. |
| `disorder_conf` | 'random' or 'manuscript' disorder configuration
| `flag_disorder_conf` | Manuscript figure to reproduce e.g. 6, 7, 12, etc.
| `seed_dis` | Seed defining the disorder realization for `random` configuration|
| `mu` | Chemical potential. |
| `s1`, `s2` | Initial and final strain values. |
| `number` | Number of strain points between `s1` and `s2`. |
| `direction` | Strain profile (`qx`, `qy`, `both_x`, `both_y`). |
| `Bx`, `By`, `Bz` | Zeeman field components. |
| `strip` | Graphene nanostrip geometry (`"armchair"` or `"zigzag"`). |
|`N, L`| Unit cell parameters( Refer to fig 1-II(A) in manuscript)


## Magnetic Field

The magnetic field should be applied along the longitudinal direction of the nanostrip.

- **Armchair strip:** use `Bx ≠ 0` with `By = Bz = 0`.
- **Zigzag strip:** use `By ≠ 0` with `Bx = Bz = 0`.

---

## Available Strain Profiles

| Direction | Description |
|-----------|-------------|
| `qx` | Linearly increasing uniaxial strain along the x-direction. |
| `qy` | Linearly increasing uniaxial strain along the y-direction. |
| `both_x` | Symmetric strain profile about the strip centre, increasing towards both x edges. |
| `both_y` | Symmetric strain profile about the strip centre, increasing towards both y edges. |

---

# 2. Running the Code

After selecting the desired parameters, execute

```bash
python <parallel_code_for_strain>.py
```

The program will

- construct the parameterized graphene nanostrip,
- generate a new random disorder realization(using disorder_conf = "random", seed_dis) or reproduce the manuscript figure by reading the disorder configuration provided (using parameters: disorder_conf = "manuscript", fig_no)
- diagonalize the BdG Hamiltonian for every strain value,
- compute the Majorana polarization,
- save all computed quantities as `.npz` files.
- This could be done either on the local computer or cluster to improve the computation time. 

---

## Output Files

The following files are generated automatically.

| File | Contents |
|------|----------|
| `disorder_<seed>.npz` | Lattice coordinates and onsite disorder potential for the selected disorder realization. |
| `evals_<seed>_<direction>_B<B>_mu<mu>_<strip>.npz` | Low-energy eigenvalues for every strain value together with the strain array. |
| `pol_l_r_u_d_<seed>_<direction>_B<B>_mu<mu>_<strip>.npz` | Left, right, upper, and lower Majorana polarization together with the strain array. |

---
# 3. Plotting the Results

The evolution of the low-energy spectrum and the derived physical quantities, including the **band gap**, **absolute Majorana polarization**, and **Majorana mode splitting**, can be visualized using the script

```text
plot_vs_strain.py
```

The script reads the simulation parameters together with the corresponding stored data (`.npz` files) generated during the calculations and reproduces the figures. Since the computed quantities are stored in these data files, the plots can be regenerated at any time without repeating the computationally expensive diagonalization of the Hamiltonian.

# Parallel Execution

The calculations for different strain values are independent. The script distributes these computations across multiple CPU cores using `multiprocessing.Pool`, while sharing the parameterized Kwant system between worker processes to improve computational efficiency. 

---

# Reproducibility

The calculations are fully reproducible by fixing

```python
seed_dis
disorder_conf
Nd
mu
direction
Bx, By, Bz
strip
s1, s2, number
```

Changing only `seed_dis` generates a different disorder realization while keeping all physical parameters unchanged(for a fixed kernel).

---

# Notes

- The parameterized Kwant system is constructed only once, and strain is introduced dynamically through parameterized hopping functions.
- Sparse shift-invert diagonalization is used to efficiently compute the low-energy spectrum near zero energy.
- The generated `.npz` files can be directly used by `plot_for_strain.py` to visualize the strain dependence of the band gap, Majorana mode splitting, and polarization.
- Large strain sweeps (e.g., `np.linspace(1e-4, 9e-4, 800)`) are computationally demanding in terms of both CPU time and memory. The calculations reported in this work were performed on the **IIT Delhi High Performance Computing (HPC) cluster**. While the code can be executed on a personal computer with sufficient computational resources, an HPC cluster or a high-performance multi-core workstation is recommended for large-scale simulations.
- # Precautions

Before running `plot_vs_strain.py`, ensure that the data files correspond to the same simulation parameters.

- The plotting script expects the `.npz` files generated by the strain simulation script.
- Do not modify the automatically generated filenames.
- The values of `seed_dis`, `mu`, `direction`, `strip`, and the magnetic field (`Bx`, `By`, `Bz`) in `parameters.py` must be identical to those used when generating the data.
- If any of these parameters are changed, rerun the main simulation before plotting.
- The plotting script assumes that the low-energy eigenvalues are stored in ascending order. The band gap and Majorana mode splitting are computed from the eigenvalues nearest zero energy.
- The number of computed eigenstates should remain unchanged; otherwise, the indices used for calculating the band gap and mode splitting must be updated accordingly.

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
