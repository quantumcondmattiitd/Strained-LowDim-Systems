# Strain and disorder in low-dimensional superconducting systems

This repository contains MATLAB and Python implementations for investigating the effects of strain and disorder on low-energy states in proximitized semiconductor nanowires and graphene nanoribbons.

The numerical calculations accompany the manuscript

**Strain-controlled crossover between Majorana and Andreev bound states in disordered superconductor-semiconductor heterostructures**

Shubhanshu Karoliya, Ekta, and Gargee Sharma

[arXiv:2605.11066](https://arxiv.org/abs/2605.11066)

## Repository structure

```text
Strained-LowDim-Systems/
│
├── README.md
│
├── Nanowires/
│   ├── README.md
│   ├── 1D/
│   └── Quasi1D/
│
└── Graphene/
    ├── README.md
    ├── ldos_polarisation/
    └── vs_strain/
```

## Code packages

| System | Language | Source code | Documentation |
|---|---|---|---|
| One-dimensional nanowire | MATLAB | [1D](Nanowires/1D/) | [README](Nanowires/README.md) |
| Quasi-one-dimensional nanowire | MATLAB | [Quasi1D](Nanowires/Quasi1D/) | [README](Nanowires/README.md) |
| Graphene nanoribbon | Python | [Graphene](Graphene/) | [README](Graphene/README.md) |

## 1. Semiconductor nanowires

The [Nanowires](Nanowires/) directory contains MATLAB implementations of the Bogoliubov–de Gennes Hamiltonian for one-dimensional and quasi-one-dimensional proximitized semiconductor nanowires with Rashba spin–orbit coupling, Zeeman splitting, and superconducting pairing.

The numerical framework supports the investigation of:

- Low-energy excitation spectra and energy splitting.
- Spatial distributions of low-energy states and Majorana components.
- Majorana polarization.
- Clean and disordered systems with stored or generated disorder configurations.
- Symmetric and asymmetric strain profiles.
- Strain-induced changes in the band edge, hopping, and Rashba spin–orbit coupling.

The one-dimensional and quasi-one-dimensional implementations are organized into separate directories.

- [One-dimensional nanowire](Nanowires/1D/)
- [Quasi-one-dimensional nanowire](Nanowires/Quasi1D/)

Detailed descriptions of the numerical implementations, input parameters, disorder configurations, strain profiles, simulation procedures, and reproduction of manuscript figures are provided in the [Nanowires documentation](Nanowires/README.md).

## 2. Graphene nanoribbons

The [Graphene](Graphene/) directory contains the Python implementations for the proximitized graphene system.

General information is provided in the [Graphene documentation](Graphene/README.md).

The graphene calculations are divided into two parts.

### Polarization-resolved local density of states

The [ldos_polarisation](Graphene/ldos_polarisation/) directory contains the codes for calculating and plotting the polarization-resolved local density of states.

Detailed instructions are provided in the [corresponding README](Graphene/ldos_polarisation/README.md).

### Variation with strain

The [vs_strain](Graphene/vs_strain/) directory contains the codes for calculating and plotting the variation of the relevant quantities with strain.

Detailed instructions are provided in the [corresponding README](Graphene/vs_strain/README.md).

## Getting started

Download or clone the repository and navigate to the directory corresponding to the physical system of interest.

Each package provides its own documentation describing the software requirements, input parameters, and execution procedures.

- [MATLAB simulations for semiconductor nanowires](Nanowires/README.md)
- [Python simulations for graphene nanoribbons](Graphene/README.md)

## Citation

If you use this code in your research, please cite the accompanying manuscript.

S. Karoliya, Ekta, and G. Sharma, *Strain-controlled crossover between Majorana and Andreev bound states in disordered superconductor-semiconductor heterostructures*, [arXiv:2605.11066](https://arxiv.org/abs/2605.11066) (2026).
