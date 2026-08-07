## Repository structure

```text
Strained-LowDim-Systems/
│
├── README.md
│
├── 1DChain/
│   ├── README.md
│   ├── Wavefunction_plot.m
│   ├── Energy_spectrum_MPOL_plot.m
│   ├── matrix_H_1Dnanowire.m
│   ├── paramset.m
│   ├── VIMP_stored.m
│   └── VIMP_generate.m
│
├── Quasi1D/
│   ├── README.md
│   ├── Quasi1Dwire_Wavefunction.m
│   ├── matrix_H_quasi_1Dnanowire.m
│   ├── paramsetquasi1D.m
│   ├── disorderconfigquasi1dny5.m
│   └── VIMP_generate.m
│
└── Graphene/
    ├── README.md
    │
    ├── ldos_polarisation/
    │   ├── README.md
    │   ├── function_defining_kwant_syst.py
    │   ├── functions_for_calculating_pol_ldos.py
    │   ├── functions_for_plotting.py
    │   └── preview_pol_ldos.py
    │
    └── vs_strain/
        ├── README.md
        ├── parallel_code_for_strain.py
        ├── parameters.py
        └── plot_vs_strain.py
        └── phy_cord.py

```
## Code packages

### 1DChain

The [`1DChain`](1DChain/) directory contains the MATLAB implementation for the strictly one-dimensional semiconductor-superconductor nanowire.

Detailed instructions are provided in:

[`1DChain/README.md`](1DChain/README.md)

### Quasi1D

The [`Quasi1D`](Quasi1D/) directory contains the MATLAB implementation for the quasi-one-dimensional nanowire formed from five coupled chains.

Detailed instructions are provided in:

[`Quasi1D/README.md`](Quasi1D/README.md)

### Graphene

The [`Graphene`](Graphene/) directory contains the Python implementations for the proximitized graphene system.

General information is provided in:

[`Graphene/README.md`](Graphene/README.md)

The graphene calculations are divided into two parts.

#### Polarization-resolved local density of states

The [`Graphene/ldos_polarisation`](Graphene/ldos_polarisation/) directory contains the codes for calculating and plotting the polarization-resolved local density of states.

Detailed instructions are provided in:

[`Graphene/ldos_polarisation/README.md`](Graphene/ldos_polarisation/README.md)

#### Variation with strain

The [`Graphene/vs_strain`](Graphene/vs_strain/) directory contains the codes for calculating and plotting the variation of the relevant quantities with strain.

Detailed instructions are provided in:

[`Graphene/vs_strain/README.md`](Graphene/vs_strain/README.md)
