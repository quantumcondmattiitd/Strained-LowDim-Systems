import numpy as np
import kwant
from function_defining_kwant_syst import build_system, physical_coordinate
from function_for_calculating_pol_ldos import polarization_region, local_density_of_states
from function_for_plotting import plot_disorder, plot_ldos
from scipy.stats import truncnorm




'''
The fixed parameteres are as follows:
    t0  : Hopping between nearest neighbour
    delta : Superconducting order 
    alpha : Spin-orbit coupling 
    mu : Chemical potential
    beta : Grüneisen parameter
    lambda_decay : decay length of disorder
    V0 : Amplifying order for overall disorder
    vmax : disorder ampltidude chosen with the gaussian centered around vmax
'''
t0 = 1.0
delta = 0.2*t0
alpha = 0.5*t0
mu = 2.0*t0
beta = 3.37
V0 = 1.00
lambda_decay = 1.0
vmax = 2.2 

'''
Varying parameters 
    strip : choses the type of strip - armchair or zigzag
    Bx, By, Bz : Zeeman field in x, y, z direction
    Nd : Number of random disorder points
    seed_dis : seed for reproducible disorder
    strain : Amplitude of strain
    flag_str : 'yes' or 'no' if strain has to be considered
    direction : strain direction
    disorder_conf : 'random' for any random configuration & 
                    'manuscript' for reproducing manuscript figure 
    fig_no : provide figure no if 'manuscript' is chosen
                    

strain profiles   
    'qx'/ 'qy' : Uniaxial strain varying linearly from one end in x/y direction
    'both_x'/ 'both_y': Uniaxial strain varying linearly centred around the centre of the strip

'''
strip = "armchair" # armchair or zigzag
Bx, By, Bz = 0.0*t0, 0.4*t0, 0.00*t0
flag_dis = "yes" # yes or no
flag_str = 'yes' # yes or no
Nd = 20
seed_dis = 4
strain = 2.5e-4
disorder_conf = "manuscript" # random or manuscript 
fig_no = 7
direction = "both_x"  


'''
  The physical co-ordinates( L_size, W_size) are calculated 
    based on the chosen basis vectors and lattice constant.  
  Number of lattice points in strip : 2NL sites.
  For armchair : N = 3 and L = 171 
  For zigzag : N = 173 and L = 3 
  (Refer to Fig. 1 schematic in the manuscript) 
'''
N, L =  3, 171

L_size, W_size = physical_coordinate(N, L) 
x_min, y_min = 1, 0 #seed for developing kwant syst is chosen x=1 for not going into negative co-ordinates due to finite point effects
x_max, y_max = L_size, W_size
length = L_size - x_min
width = W_size - y_min




'''
We use the predefined functions to build the graphene lattice with the provided strip type. 
'''
syst, hamiltonian, d_array = build_system(Nd, lambda_decay, V0, seed_dis, flag_str,
                                           direction, L_size, W_size, x_min, y_min,
                                           x_max, y_max,mu, Bx, By, Bz, delta, t0, 
                                           alpha, strain, beta, strip=strip, flag_dis=flag_dis, 
                                           disorder_conf= disorder_conf, fig_no = fig_no )
no_of_sites = len(syst.sites) #It should be equal to 2*N*L
print("Number of lattice points : " , no_of_sites ," (2*N*L)")
evals, evecs = np.linalg.eigh(hamiltonian)

kwant.plot(syst)



'''
band gap : difference between eigenvalues next to the nearest modes
mode_splitting :  E_pos eigenmode - E_neg eigenmode (nearest to zero)
'''
i0 = len(evals)//2
band_gap = evals[i0+1] - evals[i0-2] 
mode_splitting = evals[i0] - evals[i0-1] 
print(evals[i0-2], evals[i0+1])
print(band_gap)



'''
Spatially resolved polarization and LDOS analysis: 
    To calculate the polarization within a specific region of the graphene strip
    (left, right, upper, or lower half), provide the corresponding spatial
    boundaries to the polarization function. The calculation then includes only
    the eigenstate amplitudes associated with lattice sites lying within the
    specified region.

    The local density of states (LDOS) can be computed using the
    `local_density_of_states` function and visualized using the `plot_ldos`
    function.

'''

coords = np.array([site.pos for site in syst.sites])
xs, ys = coords[:, 0], coords[:, 1]

xhalf = (xs.min() + xs.max()) / 2
yhalf = (ys.min() + ys.max()) / 2

up, down = polarization_region(
    evals, evecs, syst,
    xhalf, yhalf,
    delta, omega=0,
    region_type="up_down"
)
left, right = polarization_region(
    evals, evecs, syst,
    xhalf, yhalf,
    delta, omega=0,
    region_type="left_right"
)

xs, ys, density_values = local_density_of_states(
    evals, evecs, syst,
    i0=i0,
    delta=delta,
    window=100
)

#Plot the LDOS
plot_ldos(xs, ys, density_values, Bx, By, Bz, mu, strain, band_gap, mode_splitting,direction, up, down, left, right, strip)
