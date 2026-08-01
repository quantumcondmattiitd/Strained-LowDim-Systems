# Strain-Dependent Majorana Polarization Calculations

### Associated manuscript

Shubhanshu Karoliya, Ekta, and Gargee Sharma,
"Strain-controlled crossover between Majorana and Andreev bound states in
disordered superconductor-semiconductor heterostructures",
arXiv:2605.11066v1 (2026).

This script computes the evolution of the low-energy spectrum and Majorana polarization as a function of strain for a graphene nanostrip with proximity-induced superconductivity. For each strain value, the Bogoliubov–de Gennes (BdG) Hamiltonian is constructed, diagonalized using sparse shift-invert methods, and the Majorana polarization is evaluated. Independent strain values are distributed across multiple CPU cores using Python's `multiprocessing` module to reduce computation time. :contentReference[oaicite:0]{index=0}

---

# Workflow

1. Define all simulation parameters in `parameters.py`.
2. Construct a parameterized graphene nanostrip with a single disorder realization.
3. Compute the low-energy eigenvalues for each strain value.
4. Evaluate the left/right and up/down Majorana polarization.
5. Save the eigenvalues, polarization, and disorder profile as NumPy (`.npz`) files.
6. Plot the strain dependence of the calculated quantities using `plot_for_strain.py`. :contentReference[oaicite:1]{index=1}

---

# Simulation Parameters

All user-defined parameters are contained in `parameters.py`.

| Parameter | Description |
|-----------|-------------|
| `Nd` | Number of impurity centers. Set `Nd = 0` to disable disorder. |
| `seed_dis` | Random seed defining the disorder realization. |
| `mu` | Chemical potential. |
| `s1`, `s2` | Initial and final strain values. |
| `number` | Number of strain points between `s1` and `s2`. |
| `direction` | Strain profile (`qx`, `qy`, `both_x`, `both_y`). |
| `Bx`, `By`, `Bz` | Zeeman field components. |
| `strip` | Graphene nanostrip geometry (`"armchair"` or `"zigzag"`). |

---

# Magnetic Field

The magnetic field should be applied along the longitudinal direction of the nanostrip.

- **Armchair strip:** use `Bx ≠ 0` with `By = Bz = 0`.
- **Zigzag strip:** use `By ≠ 0` with `Bx = Bz = 0`.

---

# Available Strain Profiles

| Direction | Description |
|-----------|-------------|
| `qx` | Linearly increasing uniaxial strain along the x-direction. |
| `qy` | Linearly increasing uniaxial strain along the y-direction. |
| `both_x` | Symmetric strain profile about the strip centre, increasing towards both x edges. |
| `both_y` | Symmetric strain profile about the strip centre, increasing towards both y edges. |

---

# Running the Code

After selecting the desired parameters, execute

```bash
python <parallel_code_for_strain>.py
```

The program will

- construct the parameterized graphene nanostrip,
- generate a single disorder realization,
- diagonalize the BdG Hamiltonian for every strain value,
- compute the Majorana polarization,
- save all computed quantities as `.npz` files. :contentReference[oaicite:2]{index=2}

---

# Output Files

The following files are generated automatically.

| File | Contents |
|------|----------|
| `disorder_<seed>.npz` | Lattice coordinates and onsite disorder potential for the selected disorder realization. |
| `evals_<seed>_<direction>_B<B>_mu<mu>_<strip>.npz` | Low-energy eigenvalues for every strain value together with the strain array. |
| `pol_l_r_u_d_<seed>_<direction>_B<B>_mu<mu>_<strip>.npz` | Left, right, upper, and lower Majorana polarization together with the strain array. |

---

# Parallel Execution

The calculations for different strain values are independent. The script distributes these computations across multiple CPU cores using `multiprocessing.Pool`, while sharing the parameterized Kwant system between worker processes to improve computational efficiency. :contentReference[oaicite:3]{index=3}

---

# Reproducibility

The calculations are fully reproducible by fixing

```python
seed_dis
Nd
mu
direction
Bx, By, Bz
strip
s1, s2, number
```

Changing only `seed_dis` generates a different disorder realization while keeping all physical parameters unchanged.

---

# Notes

- The parameterized Kwant system is constructed only once, and strain is introduced dynamically through parameterized hopping functions.
- Sparse shift-invert diagonalization is used to efficiently compute the low-energy spectrum near zero energy.
- The generated `.npz` files can be directly used by `plot_for_strain.py` to visualize the strain dependence of the band gap, Majorana mode splitting, and polarization.
- Large strain sweeps (e.g., `np.linspace(1e-4, 9e-4, 500)`) are computationally demanding in terms of both CPU time and memory. The calculations reported in this work were performed on the **IIT Delhi High Performance Computing (HPC) cluster**. While the code can be executed on a personal computer with sufficient computational resources, an HPC cluster or a high-performance multi-core workstation is recommended for large-scale simulations.
- # Precautions

Before running `plot_for_strain.py`, ensure that the data files correspond to the same simulation parameters.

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
