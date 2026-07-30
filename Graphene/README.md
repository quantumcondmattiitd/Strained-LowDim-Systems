# Strain and Disorder in Graphene Heterostructures

This repository contains the simulation codes used to study the interplay between strain, disorder, and Majorana bound states in graphene-based superconductor-semiconductor heterostructures within the Bogoliubov–de Gennes formalism using the Kwant package.

The graphene nanostructures are modeled with two different edge terminations:
- Armchair nanostrips
- Zigzag nanostrips

The repository is organized into two independent workflows depending on the physical quantity of interest.

## Repository Structure

### 1. `LDOS_Polarization`

This folder contains the codes for computing the local properties of a graphene nanostrip at a fixed set of physical parameters.

The workflow allows the user to:
- Compute the local density of states (LDOS).
- Compute the spatial Majorana polarization.
- Visualize the LDOS and Majorana polarization.
- Calculate the low-energy spectrum.
- Determine the mode splitting and the bulk energy gap.

Detailed instructions for running the simulations, modifying parameters, and understanding the workflow are provided in the `README.md` inside this folder.

---

### 2. `Versus_Strain`

This folder contains the codes for studying how the low-energy properties evolve under mechanical strain.

For a user-defined strain range

```
S1 → S2
```

the simulations compute the evolution of:

- Left Majorana polarization
- Right Majorana polarization
- Upper Majorana polarization
- Lower Majorana polarization
- Mode splitting
- Bulk energy gap
- Low-energy eigenvalue spectrum

The corresponding visualization scripts generate plots showing how these quantities evolve as the strain is varied.

Additional implementation details and execution instructions are available in the `README.md` inside this folder.

---

## Installation

It is recommended to create a virtual environment and install the required packages:

```bash
pip install numpy scipy matplotlib kwant
```

The code also uses the following Python standard library modules, which are included with Python:

- `math`
- `os`
- `multiprocessing`

Install the required packages before running the simulations.

