================================================================================
QUASI-1D NANOWIRE MATLAB CODE
Strain-controlled Majorana and Andreev bound states
================================================================================

Associated manuscript
---------------------
Shubhanshu Karoliya, Ekta, and Gargee Sharma,
"Strain-controlled crossover between Majorana and Andreev bound states in
disordered superconductor-semiconductor heterostructures",
BT15630 Karoliya.

This package contains the MATLAB code for the quasi-one-dimensional
semiconductor-superconductor nanowire calculations discussed in Appendix B of
the manuscript. The system is a finite square-lattice strip formed from five
coupled one-dimensional Rashba nanowires.

This README documents only the quasi-1D implementation. The strictly 1D
nanowire and graphene codes should be placed in separate directories with their
own README files.

The code studies the effects of:

    - longitudinal and transverse hopping;
    - longitudinal and transverse Rashba spin-orbit coupling;
    - proximity-induced s-wave superconductivity;
    - an in-plane Zeeman field;
    - spatially nonuniform strain;
    - clean, stored-disorder, and newly generated-disorder configurations.

The principal diagnostics are:

    1. Energy-filtered spatial probability of the Majorana components.
    2. Complex left and right Majorana polarizations.
    3. Magnitudes of the normalized Majorana polarizations.
    4. The nonlocal left-right polarization correlator.
    5. Energy splitting between the two states closest to zero energy.
    6. Excitation gap associated with the next particle-hole pair.
    7. The spatial profile of the disorder potential.


================================================================================
1. RECOMMENDED DIRECTORY AND FILENAMES
================================================================================

Place the quasi-1D files in a dedicated directory, for example:

    quasi1D_nanowire/
        README.txt
        Quasi1Dwire_Wavefunction.m
        paramsetquasi1D.m
        matrix_H_quasi_1Dnanowire.m
        disorderconfigquasi1dny5.m
        VIMP_generate.m


================================================================================
2. CONTENTS OF THE PACKAGE
================================================================================

Main script
-----------

1. Quasi1Dwire_Wavefunction.m

   This is the main MATLAB script. For one selected set of physical parameters,
   strain profile, and disorder configuration, it:

       - constructs the quasi-1D Bogoliubov-de Gennes Hamiltonian;
       - performs exact diagonalization;
       - extracts the particle and hole components of the eigenvectors;
       - constructs the two Majorana components;
       - calculates the generalized complex Majorana polarization;
       - calculates left and right normalized polarizations;
       - evaluates the lowest energy splitting and excitation gap;
       - plots the energy-filtered Majorana probability in the x-y plane;
       - plots the disorder potential in the x-y plane.

Supporting functions
--------------------

2. paramsetquasi1D.m

   Defines the lattice and model parameters. The main script uses:

       [as, tx, ty, alpha, Delta, Nx, Ny] = paramsetquasi1D(0);

   Parameter set 0 is the parameter set used by the supplied quasi-1D script.

3. matrix_H_quasi_1Dnanowire.m

   Constructs the 4*Nx*Ny by 4*Nx*Ny Bogoliubov-de Gennes Hamiltonian for a
   finite strip with open boundaries along both x and y.

   The function includes:

       - onsite chemical-potential, disorder, Zeeman, and pairing terms;
       - nearest-neighbour hopping along x;
       - Rashba spin-orbit coupling along x;
       - hopping between adjacent chains along y;
       - Rashba spin-orbit coupling between adjacent chains along y.

4. disorderconfigquasi1dny5.m

   Contains 15 stored disorder configurations for the five-chain geometry.
   Each stored configuration is a Ny by Nx matrix.

   The main script uses configuration 15 for the manuscript calculation:

       Vimp = disorderconfigquasi1dny5(15);

5. VIMP_generate.m

   Generates a new two-dimensional correlated-disorder configuration using
   user-specified disorder strength, decay length, impurity density, and
   random-number seed.


================================================================================
3. SOFTWARE REQUIREMENTS
================================================================================

Required
--------

- MATLAB.
- All quasi-1D .m files must be in the same Current Folder, or their directory
  must be included in the MATLAB path.

Conditionally required
----------------------

- The Statistics and Machine Learning Toolbox is required when

      disorder_flag = 'generated'

  because VIMP_generate.m uses:

      normrnd(0,1,[1,Nd])

  to generate Gaussian-distributed impurity amplitudes.

- The clean and stored-disorder options do not call normrnd during a run.

Plot appearance
---------------

- The plots use the MATLAB LaTeX interpreter.
- The plotting commands request Times New Roman.
- If this font is unavailable, MATLAB may substitute another font without
  changing the numerical results.


================================================================================
4. DEFAULT QUASI-1D GEOMETRY AND PARAMETERS
================================================================================

The supplied call paramsetquasi1D(0) uses:

    as       = 50 Angstrom = 5 nm
    m*       = 0.03 m_e
    tx       = hbar^2/(2*m*as^2), expressed in meV
    ty       = tx
    alpha    = 250/as, expressed as the lattice Rashba coupling in meV
    Delta    = 0.3 meV
    Nx       = 400 sites along x
    Ny       = 5 coupled chains along y

Numerically, the unstrained parameters are approximately:

    tx = ty  = 50.80 meV
    alpha    = 5.00 meV

The system contains:

    Nsites = Nx*Ny = 2000 lattice sites.

There are four Nambu components per site, so the Hamiltonian dimension is:

    4*Nx*Ny = 8000,

and the full dense Hamiltonian is:

    8000 by 8000.

The longitudinal length is:

    Lx = as*Nx
       = 20000 Angstrom
       = 2 micrometres.

The width contains five lattice sites/chains:

    Ly = as*Ny
       = 250 Angstrom
       = 25 nm.

The main script stores the unstrained longitudinal hopping as:

    norm_tx = tx;

================================================================================
5. PHYSICAL MODEL
================================================================================

The quasi-1D strip is formed by coupling Ny parallel one-dimensional Rashba
nanowires. The longitudinal model contains nearest-neighbour hopping, Rashba
spin-orbit coupling, Zeeman energy, s-wave pairing, chemical potential, and
scalar disorder. Adjacent chains are coupled by transverse hopping and
transverse Rashba spin-orbit coupling.

The Nambu ordering used by the Hamiltonian code is documented as:

    (c_i,up, c_i,down, c_i,down^dagger, -c_i,up^dagger)

at each lattice site.

The main script accesses the corresponding eigenvector entries using the
labels:

    uup, udo, vdo, vup.

The transverse Rashba term generally breaks the effective chiral symmetry of
the strictly 1D model. Consequently, the quasi-1D system is treated using the
general particle-hole-based, complex Majorana polarization rather than only a
single real chiral polarization component.


================================================================================
6. SITE AND MATRIX INDEXING
================================================================================

The site coordinates are:

    nx = 1,...,Nx
    ny = 1,...,Ny.

The four-component block associated with site (nx,ny) begins at:

    k = (nx-1)*4 + 1 + 4*Nx*(ny-1).

Thus, x is the fastest-changing spatial index and y labels the chain.

The eigenvector arrays are stored as:

    uup(energy_index, ny, nx)
    udo(energy_index, ny, nx)
    vdo(energy_index, ny, nx)
    vup(energy_index, ny, nx).

The disorder matrix has dimensions:

    size(Vimp) = [Ny,Nx],

and is indexed as:

    Vimp(ny,nx).


================================================================================
7. HAMILTONIAN CONSTRUCTION
================================================================================

The Hamiltonian is constructed by calling:

    H = matrix_H_quasi_1Dnanowire( ...
            Nx, Ny, tx, ty, alpha, alphay, ...
            mu, Delta, h, Vimp, norm_tx);

Longitudinal couplings
----------------------

For nx < Nx, the Hamiltonian couples site (nx,ny) to (nx+1,ny) using:

    tx(nx)       longitudinal hopping;
    alpha(nx)    longitudinal Rashba coupling.

Transverse couplings
--------------------

For ny < Ny, the Hamiltonian couples site (nx,ny) to (nx,ny+1) using:

    ty(ny)       transverse hopping;
    alphay(ny)   transverse Rashba coupling.

The transverse Rashba matrix elements are explicitly complex and contain
factors of plus or minus i.

Boundary conditions
-------------------

The code adds longitudinal bonds only for nx < Nx and transverse bonds only for
ny < Ny. Therefore, the supplied Hamiltonian uses open boundary conditions in
both directions.

Onsite reference convention
---------------------------

Inside matrix_H_quasi_1Dnanowire.m, the code defines:

    mu_eff_x = mu - 2*norm_tx;
    mu_eff_y = mu - 0*ty;

and constructs the onsite array through the supplied expressions involving
Vimp, mu_eff_x, and mu_eff_y.

The coefficient of ty in mu_eff_y is explicitly zero in the supplied
implementation. This README documents that implementation without modifying
the Hamiltonian formula.


================================================================================
8. INPUT PARAMETERS IN THE MAIN SCRIPT
================================================================================

The principal user-controlled values are in Section 1 of
Quasi1Dwire_Wavefunction.m:

    mu       chemical potential in meV;
    h        Zeeman energy in meV;
    str0_x   coefficient controlling the x-direction strain profile;
    str0_y   coefficient controlling the y-direction strain profile.

The supplied script uses:

    mu = 3*Delta;

It also calculates the clean single-channel reference scale:

    hc = sqrt(mu^2 + Delta^2).

The manuscript calculations use five chains and set:

    str0_y = 0.

This is because transverse strain produces only a weak change in the low-energy
states for such a narrow strip. The principal quasi-1D results use strain along
the longitudinal x direction.


================================================================================
9. STRAIN OPTIONS
================================================================================

The strain profile is selected through:

    strain_flag = 'symmetric';

Accepted options are:

    'one' or 'linear'
        asymmetric/monotonic strain profile;

    'both' or 'symmetric'
        strain applied symmetrically from both ends.

The same strain_flag is used for constructing both x- and y-direction profiles.
The strengths are controlled independently by str0_x and str0_y.

Longitudinal one-sided/linear strain
-----------------------------------

For:

    strain_flag = 'one';

or:

    strain_flag = 'linear';

the code uses:

    str_x = str0_x*linspace(1,Nx,Nx);

and renormalizes:

    tx    = tx*(1-str_x);
    alpha = alpha0*(1-str_x).

Longitudinal symmetric strain
-----------------------------

For:

    strain_flag = 'both';

or:

    strain_flag = 'symmetric';

the code constructs:

    str_left_x  = str0_x*linspace(Nx/2,1,Nx/2);
    str_right_x = str0_x*linspace(2,Nx/2,Nx/2);

and joins these two halves into str_x.

The resulting modulation is strongest near the two longitudinal boundaries and
weakest near the centre. The code then applies:

    tx    = tx*(1-str_x);
    alpha = alpha0*(1-str_x).


Transverse one-sided/linear strain
----------------------------------

For the linear option, the code uses:

    str_y = str0_y*linspace(1,Ny,Ny);

and renormalizes:

    ty     = ty*(1-str_y);
    alphay = alpha0*(1-str_y).

Transverse symmetric strain
---------------------------

For the symmetric option, the code uses floor(Ny/2) sites above and below a
central unstrained chain:

    str_y = [str_up_y; 0; str_down_y].

For the supplied Ny = 5 geometry, the central chain is explicitly assigned zero
transverse strain.

================================================================================
10. DISORDER OPTIONS
================================================================================

The disorder option is selected in Section 3:

    disorder_flag = 'disordered';

Accepted values are:

    'clean'
    'disordered'
    'generated'.

Clean system
------------

Use:

    disorder_flag = 'clean';

The code sets:

    Vimp = zeros(Ny,Nx).

Stored disorder
---------------

Use:

    disorder_flag = 'disordered';

The manuscript configuration is selected by:

    Vimp = disorderconfigquasi1dny5(15);

The stored-disorder function contains configurations 1 through 15. Configuration
15 is a 5 by 400 array and is the configuration called by the supplied main
script for the manuscript result.

New generated disorder
----------------------

Use:

    disorder_flag = 'generated';

and specify:

    V0       	  disorder strength in meV;
    lambda   	  decay length in nm;
    impdens       impurity-density input used by VIMP_generate.m;
    seed          random-number seed.

The supplied example is:

    V0     	= 2.0;
    lambda 	= 10;
    impdens     = 0.05;
    seed   	= 1;

followed by:

    Vimp = VIMP_generate(Nx,Ny,as,V0,lambda,nd,seed);

The generated-disorder function interprets impdens through:

    Nd = floor(impdens*Ny*Nx),

================================================================================
11. GENERATED-DISORDER FORMULA
================================================================================

VIMP_generate.m first initializes the random-number generator:

    rng(seed);

The total number of impurities is calculated from the number of lattice sites:

    Nd = floor(impdens*Ny*Nx).

Here, impdens is the number of impurities per lattice site.

The impurity amplitudes are generated using:

    AA = normrnd(0,1,[1,Nd]);

Therefore, the amplitudes A_i are independent Gaussian random variables with
zero mean and unit standard deviation.

The x and y coordinates of every impurity are initialized as:

    Posimpx = zeros(Nd,1);
    Posimpy = zeros(Nd,1);

and generated using:

    for nd = 1:Nd
        Posimpx(nd) = floor(rand.*Nx)+1;
        Posimpy(nd) = floor(rand.*Ny)+1;
    end

Consequently:

    Posimpx(nd) belongs to {1,2,...,Nx};
    Posimpy(nd) belongs to {1,2,...,Ny}.

Thus, every generated impurity is placed on a valid lattice site. Impurities
are generated independently, so more than one impurity may occupy the same
lattice site.

For each lattice site (nxa,nya), the distance from impurity nd is:

    dist = sqrt((nxa-Posimpx(nd))^2 ...
              + (nya-Posimpy(nd))^2).*as;

Here, dist is initially expressed in Angstroms because as is given in
Angstroms.

The impurity potential is accumulated as:

    Vimp(nya,nxa) = Vimp(nya,nxa) ...
        + AA(nd).*exp(-dist.*0.1/lambda);

The factor 0.1 converts dist from Angstroms to nanometres, so that it is
consistent with lambda, which is specified in nanometres.

After summing the contributions from all impurities, the complete disorder
profile is multiplied by the overall disorder strength:

    Vimp = Vimp.*V0;

Equivalently, the generated potential at lattice site (nxa,nya) is:

    Vimp(nya,nxa)
        = V0*sum_{i=1}^{Nd} [
            A_i*exp(
                -as*0.1
                *sqrt((nxa-Posimpx(i))^2
                     +(nya-Posimpy(i))^2)
                /lambda
            )
          ].

The output is an Ny by Nx matrix:

    size(Vimp) = [Ny,Nx].

Reproducibility
---------------

The same values of:

    Nx, Ny, as, V0, lambda, nd, and seed

reproduce the same generated configuration in the same MATLAB random-number
environment.

Changing seed generates a different realization.

The generated Vimp array is not automatically saved. To preserve a realization,
save Vimp and record all generation parameters.


================================================================================
12. HOW TO RUN THE CODE
================================================================================

1. Rename the downloaded files to the recommended MATLAB filenames listed in
   Section 1.

2. Place the five .m files and this README in one directory.

3. Open MATLAB.

4. Change the MATLAB Current Folder to the quasi-1D directory.

5. Open Quasi1Dwire_Wavefunction.m.

6. Edit Sections 1-3:

       Section 1   mu, h, str0_x, and str0_y;
       Section 2   strain_flag;
       Section 3   disorder_flag and disorder parameters.

7. Run the script from the MATLAB Editor or enter:

       Quasi1Dwire_Wavefunction

   in the Command Window.

The script begins with:

    clc
    clear

so it clears the Command Window and existing workspace variables before the
calculation starts.


================================================================================
13. DIAGONALIZATION AND ENERGY FILTER
================================================================================

The code constructs the full dense Hamiltonian and performs:

    [vec,val] = eig(H);
    d = diag(val);

The Gaussian energy width is:

    gw = Delta/25,

and the calculation is evaluated at:

    omega = 0.

The Dirac delta function is represented numerically by:

    gauss(i) = exp(-(omega-d(i))^2/gw^2).

The Gaussian weights are used both for the spatial Majorana probability and the
frequency-resolved Majorana polarization.


================================================================================
14. EXTRACTION OF MAJORANA COMPONENTS
================================================================================

The code considers:

    numstates = 100

positive-energy eigenstates beginning immediately above the particle-hole
centre:

    index = length(d)/2 + nm,
    nm = 1,...,100.

For each selected eigenstate, it constructs two Majorana components, labelled
A and B, from the particle and hole amplitudes.

Their site-resolved probabilities are stored in:

    mjA(nm,ny,nx)
    mjB(nm,ny,nx).

The energy-filtered sums are:

    mjAA(ny,nx)
    mjBB(ny,nx).

The script also sums over the transverse y direction to obtain:

    MjAA(nx)
    MjBB(nx).

Default active Majorana plot
----------------------------

The active plotting command is:

    pcolor(mjAA+mjBB);

Therefore, the default figure displays the combined energy-filtered probability
of the A and B Majorana components in the x-y plane.

The active plot does not display A and B separately.

Optional separate A/B plot
--------------------------

Near the end of the script, a commented section plots:

    MjAA
    MjBB

as separate area plots after summing over y. Uncomment that section to display
the longitudinal profiles of the A and B components separately.


================================================================================
15. GENERALIZED COMPLEX MAJORANA POLARIZATION
================================================================================

Because transverse Rashba coupling breaks the effective chiral symmetry, the
quasi-1D code evaluates both real and imaginary components of the
particle-hole-based Majorana polarization.

The local arrays are:

    PMX(ny,nx)    real component;
    PMY(ny,nx)    imaginary component;
    norm(ny,nx)   local spectral normalization.

All eigenstates are included with the Gaussian weight centred at zero energy.

The system is divided into longitudinal halves:

    left half:
        nx = 1,...,Nx/2

    right half:
        nx = Nx/2+1,...,Nx.

The unnormalized integrated quantities are:

    MPX_L, MPY_L, Norm_L
    MPX_R, MPY_R, Norm_R.

The normalized components are:

    norm_MPX_L = MPX_L/Norm_L
    norm_MPY_L = MPY_L/Norm_L

    norm_MPX_R = MPX_R/Norm_R
    norm_MPY_R = MPY_R/Norm_R.

The complex polarizations are:

    norm_MP_L = norm_MPX_L + i*norm_MPY_L
    norm_MP_R = norm_MPX_R + i*norm_MPY_R.

Their magnitudes are:

    mod_MP_L = abs(norm_MP_L)
    mod_MP_R = abs(norm_MP_R).

The figure title displays:

    |P^l|
    |P^r|
    Re[P^l*(P^r)^*].

For well-separated Majorana modes, the left and right polarization magnitudes
should be large and the relative complex phase should be consistent with the
nonlocal particle-hole structure. The manuscript uses the combined behaviour
of polarization, energy, gap, and spatial localization rather than any single
quantity alone.

Optional polarization plots
---------------------------

Commented sections near the end of the script can display:

    pcolor(PMX)
    pcolor(PMY).

Uncomment them to inspect the real and imaginary polarization densities in the
x-y plane.


================================================================================
16. ENERGY SPLITTING AND EXCITATION GAP
================================================================================

Let:

    N = Nx*Ny.

Using the eigenvalue indexing in the supplied script, the displayed energy
splitting is:

    deltaE = d(2*N+1) - d(2*N).

The displayed excitation gap is:

    xi = d(2*N+2) - d(2*N-1).

Both are normalized by Delta in the figure title.

This indexing assumes that the eigenvalues in d are ordered from negative to
positive energy. Verify this ordering in the MATLAB version and numerical
environment used for the calculation.

If explicit sorting is introduced, the eigenvector columns must be reordered
using the same sorting indices before calculating wavefunctions and
polarizations.


================================================================================
17. OUTPUT FIGURES
================================================================================

The active script produces two figures.

Figure 1: energy-filtered Majorana probability
----------------------------------------------

The code plots:

    pcolor(mjAA+mjBB)

with a hot colormap and interpolated shading.

The title reports:

    mu/Delta;
    h/Delta;
    str0_x;
    deltaE/Delta;
    xi/Delta;
    |P^l|;
    |P^r|;
    Re[P^l*(P^r)^*].

The x and y tick marks are hidden in the default plot.

Figure 2: disorder profile
--------------------------

The code plots:

    pcolor(Vimp/Delta)

with a hot colormap and interpolated shading.

This figure shows the two-dimensional disorder landscape across the five-chain
strip.

Optional figures
----------------

The script contains commented plotting sections for:

    - separate A and B Majorana profiles after summing over y;
    - the real Majorana-polarization density PMX;
    - the imaginary Majorana-polarization density PMY.

The code does not automatically save any figure or numerical array.


================================================================================
18. REPRODUCING THE QUASI-1D MANUSCRIPT RESULTS
================================================================================

The quasi-1D results are discussed in Appendix B of the manuscript and are
presented in Fig. 11.

The manuscript geometry consists of five coupled chains:

    Nx = 400
    Ny = 5.

The representative stored disorder configuration is:

    disorderconfigquasi1dny5(15).

To use it, set:

    disorder_flag = 'disordered';

The manuscript studies symmetric strain along the longitudinal x direction.
Use:

    strain_flag = 'symmetric';
    str0_y      = 0;

and set str0_x, mu, and h to the values associated with the desired panel.

A complete multi-panel manuscript figure requires multiple runs at different
parameter values. The supplied script produces one parameter point per run.

The 'generated' option is intended for exploring additional disorder
realizations. It does not automatically reproduce stored configuration 15,
even when similar disorder-strength and decay-length parameters are entered.
For exact manuscript reproduction, use the stored matrix.

================================================================================
19. NUMERICAL COST AND MEMORY
================================================================================

The default Hamiltonian has dimension 8000 by 8000 and is stored as a dense
matrix. The transverse Rashba terms make it complex.

A single dense complex 8000 by 8000 array requires approximately 1 GB of memory.
The calculation additionally stores eigenvectors and several large
energy-by-position arrays, including uup, udo, vdo, and vup. The total memory
requirement can therefore be several gigabytes.

The full eig calculation scales cubically with the matrix dimension and may
take substantial time.

For a preliminary functionality test:

    - use a machine with sufficient RAM;
    - temporarily reduce Nx;
    - temporarily reduce numstates if only the plotting stage is being tested.

Restore the manuscript values for the final calculation.

No sparse eigensolver is used in the supplied implementation.


================================================================================
21. IMPORTANT IMPLEMENTATION NOTES
================================================================================

1. Parameter set used

   The supplied main script calls paramsetquasi1D(0). This is the complete
   parameter set for the five-chain calculation.

   The alternative branch paramsetquasi1D(1) does not assign Ny in the supplied
   file. It should not be used without defining all returned variables.

2. Number of stored configurations

   disorderconfigquasi1dny5.m contains configurations 1 through 15.
   Configuration 15 is called for the manuscript calculation.

3. Nx

   The symmetric longitudinal strain profile and the left/right partition use
   Nx/2.

4. Odd Ny for the supplied symmetric y-profile

   The symmetric transverse profile inserts one explicit central zero-strain
   chain. It is written for an odd-width strip such as Ny = 5.

5. Generated-disorder units

   VIMP_generate.m uses impdens as the number of impurities per lattice site
   and calculates Nd = floor(impdens*Ny*Nx). This is the convention used by
   the revised generated-disorder function.

6. Eigenvalue ordering

   Low-energy states are selected through midpoint indices. Confirm that d is
   ordered before interpreting these indices.

7. Default plot is combined

   The active pcolor plot uses mjAA+mjBB. Separate A and B longitudinal plots
   are present but commented out.

8. Timing commands

   The script starts tic before Hamiltonian construction and calls toc at
   multiple stages. These calls report cumulative elapsed time since the same
   tic command.

9. No automatic output files

   Figures and data remain in the MATLAB session unless explicitly saved.

================================================================================
22. TROUBLESHOOTING
================================================================================

MATLAB cannot find a function
-----------------------------

Confirm that all files are in the Current Folder or on the MATLAB path. Confirm
that the filenames match the internal function names and do not contain
download suffixes such as "(1)" or "(2)".

"Unrecognized function or variable 'normrnd'"
---------------------------------------------

The generated-disorder option requires the Statistics and Machine Learning
Toolbox. Use the clean or stored-disorder option if the toolbox is unavailable.

Dimension mismatch in Vimp
--------------------------

For the supplied geometry:

    size(Vimp) must be [5,400].

Use Nx = 400 and Ny = 5 with the stored configurations.

The calculation uses excessive memory
--------------------------------------

The default dense 8000 by 8000 diagonalization is computationally demanding.
Use a machine with sufficient memory and reduce Nx only for preliminary tests.

The displayed states do not appear closest to zero energy
---------------------------------------------------------

Inspect d and verify its ordering. If necessary, sort eigenvalues and reorder
the eigenvector columns consistently.

The manuscript disorder is not reproduced
------------------------------------------

Select:

    disorder_flag = 'disordered';

The generated option creates a different realization unless the exact original
random sequence and all generation conventions are reproduced.

The default figure does not show chi_A and chi_B separately
-----------------------------------------------------------

The active figure plots mjAA+mjBB. Uncomment the area-plot section near the end
of the script to display MjAA and MjBB separately after summing over y.

The error message lists only two disorder options
-------------------------------------------------

The switch statement supports clean, disordered, and generated. Use one of
these exact strings even though the current otherwise-message mentions only
clean and disordered.

================================================================================
23. SCOPE OF THIS README
================================================================================

This README documents only the quasi-one-dimensional square-lattice nanowire
code supplied in this directory.

The strictly 1D nanowire and graphene implementations differ in geometry,
Hamiltonian dimension, symmetry class, disorder arrays, strain construction,
Majorana-polarization definition, and outputs. They should therefore be
distributed with separate README files.
================================================================================
