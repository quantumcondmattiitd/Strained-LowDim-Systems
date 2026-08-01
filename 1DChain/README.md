# 1D NANOWIRE MATLAB CODE

## Strain-controlled Majorana and Andreev bound states


### Associated manuscript

Shubhanshu Karoliya, Ekta, and Gargee Sharma,
"Strain-controlled crossover between Majorana and Andreev bound states in
disordered superconductor-semiconductor heterostructures",
arXiv:2605.11066v1 (2026).

This package contains the MATLAB code for the strictly one-dimensional (1D)
semiconductor-superconductor nanowire calculations discussed in the manuscript.

The code studies the effects of spatially nonuniform strain and scalar disorder
on low-energy Bogoliubov-de Gennes states. The principal diagnostics are:

    1. Spatial profiles of the two Majorana components, chi_A and chi_B.
    2. Left and right Majorana polarizations, P^l and P^r.
    3. Energy splitting between the lowest particle-hole pair, deltaE.
    4. Excitation gap associated with the next particle-hole pair, xi.
    5. Evolution of the complete energy spectrum with Zeeman field.

The implementation corresponds to the 1D model and diagnostics described in
Eqs. (1), (8), (9), (32), and (33) of the manuscript. The principal 1D results
are presented in Figs. 3-5, 9 and 10 of the manuscript.


## 1. CONTENTS OF THE PACKAGE


### Main scripts


1. Wavefunction_plot.m

   Calculates and plots the spatial profiles of the two Majorana components
   for one chosen set of chemical potential, Zeeman field, strain profile, and
   disorder configuration.

   It also calculates and displays:

       - left Majorana polarization, P^l;
       - right Majorana polarization, P^r;
       - energy splitting, deltaE;
       - excitation gap, xi;
       - chemical potential, Zeeman field, and strain amplitude.

2. Energy_spectrum_MPOL_plot.m

   Performs a Zeeman-field sweep and calculates:

       - the complete Bogoliubov-de Gennes energy spectrum;
       - left and right Majorana polarizations;
       - the energy splitting deltaE;
       - the excitation gap xi.

   The script produces:

       - a dual-axis plot of deltaE/Delta, xi/Delta, and P^l as functions
         of h/Delta;
       - a plot of the complete energy spectrum E/Delta as a function of
         h/Delta.

### Supporting functions


3. paramset.m

   Defines the fixed 1D nanowire parameters used in the manuscript:

       as       lattice spacing in Angstroms;
       t0       unstrained nearest-neighbour hopping in meV;
       alpha0   unstrained lattice Rashba coupling in meV;
       Delta    induced superconducting gap in meV;
       N        number of lattice sites.

   The supplied parameter set is selected by calling:

       [as, t0, alpha0, Delta, N] = paramset(0);

4. matrix_H_1Dnanowire.m

   Constructs the 4N x 4N Bogoliubov-de Gennes Hamiltonian for the finite
   1D nanowire with open boundary conditions.

   The code uses four Nambu components per lattice site. The eigenvector
   components are handled in the main scripts using the ordering

       (u_up, u_down, v_down, v_up),

   with the sign convention of the fourth Nambu component encoded in
   matrix_H_1Dnanowire.m.

   The Hamiltonian includes:

       - position-dependent nearest-neighbour hopping;
       - position-dependent Rashba spin-orbit coupling;
       - chemical potential and scalar disorder;
       - Zeeman energy;
       - induced s-wave superconducting pairing.

   Inside this function, the chemical potential is shifted by 2*t0 to set the
   tight-binding band-bottom convention used in the simulations.

5. VIMP_stored.m

   Contains:

       VIMP_stored(0)   clean system, Vimp = 0;
       VIMP_stored(1)   stored disorder configuration 1;
       ...
       VIMP_stored(7)   stored disorder configuration 7.

   Disorder configuration 4 is the configuration used for the principal
   disordered 1D results in the manuscript.

6. VIMP_generate.m

   Generates a new random correlated-disorder profile from user-specified
   values of:

       V0       overall disorder strength in meV;
       lambda   decay length in nanometres;
       nd       impurity density per micrometre;
       seed     random-number seed.

   The random-number seed makes a generated realization reproducible.


## 2. SOFTWARE REQUIREMENTS


### Required


- MATLAB.
- All six .m files must be in the same directory, or their directory must be
  added to the MATLAB path.

### Conditionally required


- The Statistics and Machine Learning Toolbox is required only when
  disorder_flag = 'generated', because VIMP_generate.m uses normrnd.

  The clean and stored-disorder options do not generate Gaussian random
  amplitudes during a run.

### Plot appearance


- The plotting commands use the MATLAB LaTeX interpreter.
- The plotting commands request the Times New Roman font. If this font is not
  installed, MATLAB may substitute another font without affecting the numerical
  results.


## 3. DEFAULT MODEL PARAMETERS


The supplied call paramset(0) uses:

    as       = 50 Angstrom = 5 nm
    m*       = 0.03 m_e
    t0       = hbar^2/(2 m* as^2), expressed in meV
    alpha0   = 250/as, expressed as the lattice Rashba coupling in meV
    Delta    = 0.3 meV
    N        = 400 sites
    L        = as*N = 20000 Angstrom = 2 micrometres

The Hamiltonian dimension is therefore:

    4N x 4N = 1600 x 1600.

The clean, unstrained reference value of the critical Zeeman energy is evaluated
in the main scripts as:

    hc = sqrt(mu^2 + Delta^2).

This expression is the clean-system reference criterion. Disorder and
position-dependent strain modify the effective local parameters and can shift
the transition observed in the finite system.


## 4. PHYSICAL MODEL IMPLEMENTED BY THE CODE


The code describes a finite proximitized Rashba nanowire with open boundaries.
The model contains nearest-neighbour hopping, Rashba spin-orbit coupling, an
onsite chemical potential, scalar disorder, Zeeman energy, and s-wave pairing.

The onsite chemical-potential array passed to the Hamiltonian is:

    mu_local = mu + Vimp.

Strain renormalizes the hopping and Rashba terms according to:

    t(i)     = t0     * [1 - str(i)]
    alpha(i) = alpha0 * [1 - str(i)].

The supplied code treats str0 as the coefficient used to construct the
site-dependent array str. It is therefore important to distinguish str0 from
the largest local value of str.

### Asymmetric/linear profile


For

    flag = 'one'

or

    flag = 'linear',

the code uses:

    str = str0 * linspace(1,N,N).

Thus, in the current implementation,

    str(i) = str0*i,    i = 1,...,N.

The local modulation increases monotonically from one end to the other.

### Symmetric profile


For

    flag = 'both'

or

    flag = 'symmetric',

the code uses:

    str_left  = str0 * linspace(N/2,1,N/2);
    str_right = str0 * linspace(2,N/2,N/2);
    str       = [str_left, str_right].

The modulation is strongest near the two boundaries and weaker near the centre.

## 5. DISORDER MODEL


The disorder potential is a sum of exponentially decaying impurity potentials:

    Vimp(j) = V0 * sum_i [
                  A_i * exp(-abs(XD_i-j)*as*0.1/lambda)
              ].

Here:

    A_i      is drawn from a Gaussian distribution with mean 0 and
             standard deviation 1 using normrnd(0,1,[1,Nd]);

    XD_i     is generated using floor(sort(N*rand(1,Nd)));

    as*0.1   converts the lattice spacing from Angstroms to nanometres;

    lambda   is the decay length in nanometres;

    V0       sets the overall disorder-energy scale in meV.

The number of impurities is:

    Nd = floor(nd*L/10000),

where L is in Angstroms, 10000 Angstrom = 1 micrometre, and nd is the impurity
density per micrometre.

### Stored disorder


Use:

    disorder_flag = 'stored';
    disorder_configuration = 4;

to use the disorder realization employed for the principal disordered 1D
results in the manuscript.

The manuscript identifies the corresponding 1D disorder parameters as:

    V0     = 2 meV
    nd     = 20 per micrometre
    lambda = 20 nm.

The stored numerical array is used directly, so no random-number generation is
performed and the result is exactly reproducible.

### New disorder


Use:

    disorder_flag = 'generated';

and specify V0, lambda, nd, and seed in Section 3 of the selected main script.

For example:

    V0     = 2.0;
    lambda = 10;
    nd     = 20;
    seed   = 1;

The command

    rng(seed)

is called before the random amplitudes and positions are generated. Reusing the
same parameter values and seed reproduces the same generated profile in the
same MATLAB environment. Changing seed produces another realization.

The generated profile is not automatically saved to disk. Record the values of
V0, lambda, nd, and seed, or save Vimp manually, if the realization is needed
later.


## 6. HOW TO RUN THE CODE


1. Place the following files in one directory:

       README.txt
       Wavefunction_plot.m
       Energy_spectrum_MPOL_plot.m
       paramset.m
       matrix_H_1Dnanowire.m
       VIMP_stored.m
       VIMP_generate.m

2. Start MATLAB and change the Current Folder to this directory.

3. Open one of the main scripts.

4. Edit Sections 1-3 of that script:

       Section 1   physical parameters;
       Section 2   strain profile;
       Section 3   disorder option.

5. Run the script from the MATLAB Editor, or enter its name in the Command
   Window:

       Wavefunction_plot

   or

       Energy_spectrum_MPOL_plot

Both scripts begin with clc and clear. Running either script clears the Command
Window and removes existing variables from the MATLAB workspace.

## Exact input parameters used for the manuscript figures

The values of the chemical potential `mu` and Zeeman energy `h` displayed in the manuscript figures are rounded for readability. Therefore, using only the rounded values shown in the figure labels may lead to small differences in the calculated Majorana polarization, excitation gap `xi`, and energy splitting `deltaE` between the two eigenstates closest to zero energy.

For reproduction of the manuscript results, the input parameters are listed below both in meV and in units of the induced superconducting gap `Delta`. These are two equivalent representations of the same physical parameters.

The superconducting gap used in the calculations is:

```matlab
Delta = 0.3;   % meV
```

The chemical potential is kept fixed throughout the 1D and quasi-1D nanowire calculations. It may be entered as:

```matlab
mu = 1.0;   % meV
```

or in units of `Delta` as:

```matlab
mu = 3.3333*Delta;
```

For example, to reproduce Fig. 3(a-i)–(a-iii), the parameters may be entered in meV as:

```matlab
mu = 1.0;   % meV
h  = 1.2;   % meV
```

or in units of `Delta` as:

```matlab
mu = 3.3333*Delta;
h  = 4*Delta;
```

Both forms correspond to the same physical parameter values for `Delta = 0.3 meV`.

The output figures generated by the supplied MATLAB codes display the chemical potential and Zeeman energy in normalized form, namely `mu/Delta` and `h/Delta`. Therefore, even when `mu` and `h` are entered directly in meV, the corresponding values displayed in the output plots will appear in units of `Delta`.

The strain values `epsilon_0` reported in the manuscript figures are the actual values used in the calculations and can be entered directly as shown in the corresponding figure panels.

### Input parameters for individual manuscript figures

| System | Manuscript figure panel(s) | `mu` in meV | `mu/Delta` | `h` in meV | `h/Delta` |
|---|---|---:|---:|---:|---:|
| 1D nanowire | Fig. 3(a-i)–(a-iii) | 1.0 | 3.3333 | 1.20 | 4 |
| 1D nanowire | Fig. 4(a-i)–(a-iii) | 1.0 | 3.3333 | 0.90 | 3 |
| 1D nanowire | Fig. 5(a-i)–(a-iii) | 1.0 | 3.3333 | 2.20 | 7.3333 |
| 1D nanowire | Fig. 5(b-i)–(b-ii) | 1.0 | 3.3333 | 1.60 | 5.3333 |
| 1D nanowire | Fig. 5(b-iii) | 1.0 | 3.3333 | 2.45 | 8.1667 |
| 1D nanowire | Fig. 8(a-i) | 1.0 | 3.3333 | 1.25 | 4.1667 |
| 1D nanowire | Fig. 9(a-i)–(a-vi) | 1.0 | 3.3333 | 1.25 | 4.1667 |
| 1D nanowire | Fig. 10(a-i)–(a-vi) | 1.0 | 3.3333 | 1.25 | 4.1667 |
| Quasi-1D nanowire | Fig. 11(a-i)–(a-v) | 1.0 | 3.3333 | 1.20 | 4 |
| Quasi-1D nanowire | Fig. 11(b-i)–(b-v) | 1.0 | 3.3333 | 1.60 | 5.3333 |


## 7. USING Wavefunction_plot.m


### Purpose


This script diagonalizes the Hamiltonian at one chosen parameter point and
plots the spatial weights of the two Majorana components.

### Parameters to edit in Section 1


    mu      chemical potential in meV;
    h       Zeeman energy in meV;
    str0    coefficient controlling the strain profile.

The script also calculates:

    hc = sqrt(mu^2 + Delta^2).

The value hc is included as a useful clean-system reference but does not
automatically determine h.

### Select the strain profile in Section 2


Examples:

    flag = 'one';

or

    flag = 'both';

The equivalent aliases 'linear' and 'symmetric' are also accepted.

### Select the disorder option in Section 3


Clean system:

    disorder_flag = 'clean';

Stored configuration:

    disorder_flag = 'stored';
    disorder_configuration = 4;

New generated configuration:

    disorder_flag = 'generated';

and then specify V0, lambda, nd, and seed.

### Calculation performed


The script constructs H, performs full exact diagonalization,

    [vec,val] = eig(H),

and uses the two eigenstates nearest the particle-hole centre according to the
indexing around 2N.

It constructs two Majorana-component spatial densities:

    mjA(n)   density of component chi_A at site n;
    mjB(n)   density of component chi_B at site n.

It also calculates the zero-energy Majorana-polarization density using a
Gaussian representation of the Dirac delta function with width Delta/25.

The left and right integrated polarizations are:

    P^l = sum of the local polarization over sites 1,...,N/2;
    P^r = sum over sites N/2+1,...,N.

### Energy diagnostics


With the eigenvalues denoted by d and indexed as in the script:

    deltaE = d(2N+1) - d(2N)

    xi     = d(2N+2) - d(2N-1).

These are the particle-hole energy separations used in the manuscript plots.

### Output


The script creates one spatial-profile figure with:

    horizontal axis       x/L;
    vertical axis         Majorana-component density in arbitrary units;
    filled distributions  chi_A and chi_B;
    annotations           mu/Delta, h/Delta, P^l, P^r,
                          deltaE/Delta, xi/Delta, and str0.

The current plotting commands assign red to mjA and blue to mjB.

## 8. USING Energy_spectrum_MPOL_plot.m


### Purpose


This script studies the evolution of the system over a range of Zeeman fields.

### Parameters to edit in Section 1


    mu      chemical potential in meV;
    str0    coefficient controlling the strain profile.

The supplied Zeeman-field grid is:

    hvals = 106;
    HH    = linspace(0.05*hc, 4.01*hc, hvals).

Change hvals to alter the number of field points. Change the endpoints in HH to
alter the field interval.

### Select strain and disorder


Use the same strain and disorder flags described above.

### Calculation performed at each field


For every h in HH, the script:

    1. constructs the 4N x 4N BdG Hamiltonian;
    2. performs full exact diagonalization;
    3. stores all 4N eigenvalues;
    4. calculates deltaE and xi;
    5. calculates the zero-energy Majorana-polarization density;
    6. integrates it over the left and right halves.

### Main workspace variables


    HH        Zeeman-field array;
    E         complete eigenvalue spectrum;
    Esplit    deltaE at each field;
    gap       xi at each field;
    MPx_L     left Majorana polarization;
    MPx_R     right Majorana polarization;
    PMX       site-resolved real Majorana polarization.

### Output figures


Figure 1:

    left axis, blue solid       deltaE/Delta;
    left axis, blue dash-dot    xi/Delta;
    right axis, red solid       P^l;
    horizontal axis             h/Delta.

The line for P^r is present in the script but commented out. Uncomment it to
plot both P^l and P^r. When both are plotted, adjust the right-axis limits from
[-1,0] to [-1,1], as indicated in the code.

Figure 2:

    complete spectrum E/Delta as a function of h/Delta,
    with the displayed vertical range restricted to [-2,2].


## 9. REPRODUCING THE MANUSCRIPT FIGURES


The 1D figures in the manuscript are composite figures assembled from multiple
runs at different values of mu, h, str0, strain profile, and disorder choice.
The present scripts generate one spatial-profile panel or one Zeeman-field sweep
per run.

For an exact stored-disorder calculation, select:

    disorder_flag = 'stored';
    disorder_configuration = 4;

For a clean calculation, select:

    disorder_flag = 'clean';

Then set mu, h, str0, and the strain flag to the values printed in the relevant
figure panel or stated in the manuscript.

### Important distinction


The 'generated' option is provided for exploring additional disorder
realizations. It does not reproduce stored configuration 4 merely by choosing
similar V0, lambda, and nd values, unless the original random-number sequence is
also reproduced. Use the stored configuration for the manuscript result.


## 10. NUMERICAL AND IMPLEMENTATION NOTES


1. Dense diagonalization

   The code constructs a dense 4N x 4N matrix and calls eig. For N = 400, the
   matrix dimension is 1600. Energy_spectrum_MPOL_plot.m repeats this operation
   for every Zeeman-field point and can therefore require appreciable runtime
   and memory.

   For a quick test, reduce hvals before running the full sweep.

2. Stored-disorder size

   The stored disorder arrays are supplied for N = 400. The clean vector
   returned by VIMP_stored(0) is also explicitly of length 400.

   If N is changed in paramset.m, the stored arrays must be replaced by arrays
   of the same new length. A newly generated disorder vector is constructed
   using the input value of N.

3. Eigenvalue ordering

   The scripts select low-energy states using indices around 2N and therefore
   assume that the eigenvalues in d are ordered from negative to positive
   energy.

   Verify this ordering in the MATLAB environment used for the calculation. If
   the eigenvalues are not ordered, sort d and reorder the columns of vec
   consistently before evaluating the indexed states and energy differences.

4. Open boundary conditions

   matrix_H_1Dnanowire.m couples only neighbouring sites i and i+1 for i < N.
   The supplied model therefore uses open boundaries.

5. Full spectrum versus selected low-energy states

   Energy_spectrum_MPOL_plot.m stores all 4N eigenvalues, although the plotted
   vertical window displays only the low-energy range [-2Delta,2Delta].

6. No automatic file output

   The scripts produce MATLAB figures and workspace variables but do not
   automatically save figures or numerical arrays. Use save, savefig, exportgraphics,
   or other MATLAB output commands when permanent files are required.

7. Filename case

   On case-sensitive systems, use the exact filenames supplied in this package.


## 12. TROUBLESHOOTING


### "Undefined function or variable"


Confirm that all supporting .m files are in the Current Folder or on the MATLAB
path.

### "Unrecognized function or variable 'normrnd'"


The generated-disorder option requires the Statistics and Machine Learning
Toolbox. Use disorder_flag = 'clean' or 'stored' when that toolbox is not
available.

### Dimension mismatch involving Vimp or mu


Confirm that N = 400 when using VIMP_stored.m. The stored vectors are defined
for the supplied 400-site system.


### The Zeeman sweep is slow


Reduce hvals for testing. Restore the desired resolution for the final
calculation.

### The plotted low-energy states are not the states closest to zero


Check whether d is ordered. Sort the eigenvalues and apply the same ordering to
the eigenvectors before using indices 2N, 2N+1, and neighbouring indices.

### Plot text or font appears different


Confirm that the LaTeX interpreter is supported and Times New Roman is
installed. Font substitution does not change the calculated data.

## 13. SUGGESTED CITATION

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


## 14. SCOPE OF THIS README


This README documents only the strictly 1D nanowire code contained in this
package. Separate README files should accompany the quasi-1D and graphene
implementations because their Hamiltonian dimensions, symmetry classes,
Majorana-polarization definitions, geometries, strain profiles, and output
quantities are different.
