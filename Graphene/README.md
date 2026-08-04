# Strain and Disorder in Graphene Heterostructures

### Associated manuscript

Shubhanshu Karoliya, Ekta, and Gargee Sharma,
"Strain-controlled crossover between Majorana and Andreev bound states in
disordered superconductor-semiconductor heterostructures",
arXiv:2605.11066v1 (2026).

This repository contains the simulation codes used to study the interplay between strain, disorder, and Majorana bound states in graphene-based superconductor-semiconductor heterostructures within the Bogoliubov–de Gennes formalism using the Kwant package.

The graphene nanostructures are modeled with two different edge terminations:
- Armchair nanostrips
- Zigzag nanostrips

The repository is organized into two independent workflows depending on the physical quantity of interest.

## Repository Structure

### 1. `ldos_polarisation`

This folder contains the codes for computing LDOS for a particular chosen disorder profile and strain parameter.

The workflow allows the user to:
- Compute the local density of states (LDOS).
- Compute the spatial Majorana polarization.
- Visualize the LDOS and Majorana polarization..
- Determine the mode splitting and the bulk energy gap.

Detailed instructions for running the simulations, modifying parameters, and understanding the workflow are provided in the `README.md` inside this folder.

---

### 2. `vs_strain`

This folder contains the codes for studying how the low-energy properties evolve by varying strain.

For a user-defined strain range

```
S1 → S2
```

the simulations compute the evolution of these quantities for the chosen strain range:

- Majorana polarization
- Mode splitting
- Bulk energy gap
- Low-energy eigenvalue spectrum

The corresponding visualization scripts generate plots showing how these quantities evolve as the strain is varied.

Additional implementation details and execution instructions are available in the `README.md` inside this folder.

---

# Installation

It is recommended to run the code inside a Python virtual environment to avoid dependency conflicts. This applies to both local machines and HPC clusters.

## Create a virtual environment

```bash
python -m venv kwant_env
```

## Activate the virtual environment

### Windows

```bash
kwant_env\Scripts\activate
```

### Linux/macOS/HPC cluster

```bash
source kwant_env/bin/activate
```

## Install the required packages

```bash
pip install numpy scipy matplotlib kwant
```

The code also uses the following Python standard library modules, which are included with Python and do not require separate installation:

- `math`
- `os`
- `multiprocessing`

> **Note:** If running the code on an HPC cluster, activate the virtual environment (or create an equivalent environment) and install the above packages before executing the simulation scripts.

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

