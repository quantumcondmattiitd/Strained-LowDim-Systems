"""
Workflow
--------
1. `build_system_parameterized()` constructs the graphene nanostrip using
   Kwant, applies the onsite Hamiltonian, generates a single disorder
   realization, and binds parameterized hopping functions.

2. `displacement()` defines the strain-induced lattice displacement field for
   the selected strain profile.

3. `hopping_strained()` computes the strained bond lengths, while
   `hop_matrix()` updates the hopping and Rashba spin-orbit coupling according
   to the local strain.

4. `compute_for_strain()` constructs the Hamiltonian for a given strain value,
   computes the low-energy eigenstates using sparse shift-invert
   diagonalization, and evaluates the Majorana polarization.

5. `compute_polarizations_vectorized()` calculates the left/right and
   up/down Majorana polarization using fully vectorized operations.

6. Independent strain values are distributed across multiple CPU cores using
   `multiprocessing.Pool`, and the resulting eigenvalues, polarization, and
   disorder configuration are saved as NumPy (.npz) files.

===========================================================================
Steps to Run the Code
===========================================================================

1. Set all simulation parameters in `parameters.py`
   (magnetic field, chemical potential, strain range, disorder seed, etc.).

2. Ensure all required Python packages are installed
   (Kwant, NumPy, SciPy, Matplotlib).

3. Execute this script & the program will:
   - Build the parameterized graphene nanostrip.
   - Generate and save the disorder configuration.
   - Compute the low-energy eigenvalues for each strain value.
   - Evaluate the left/right and up/down Majorana polarization.
   - Save all computed data as `.npz` files.

5. Output files:
   - disorder_<seed>.npz
   - evals_<seed>_<direction>_bx<Bx>_mu<mu>.npz
   - pol_l_r_u_d_<seed>_<direction>_bx<Bx>_mu<mu>.npz

6. To plot band_gap, mode_splitting, polarisation vs strain, 'plot_for_strain.py' could be used.

Parallel workeres are used to fasten the process as strain values are independent using workers with shared memory
===========================================================================
"""
import kwant # type: ignore
import numpy as np # type: ignore
from matplotlib import pyplot as plt # type: ignore
import math
from scipy.stats import truncnorm # type: ignore
import scipy.sparse.linalg as sla # type: ignore
from multiprocessing import Pool, cpu_count
import os

os.environ["OMP_NUM_THREADS"] = "1"

#=================================================
# Variables
#=================================================
from phy_cord import physical_coordinate
from parameters import Nd, seed_dis, s1, s2, number, direction, Bx, By, Bz , mu, strip, b, flag_dis, disorder_conf, fig_no, N, L
strain_array = np.linspace(s1, s2, number)
flag_str = 'yes'

#=================================================
# Constants
#=================================================
t0 = 1.0
delta = 0.2*t0
alpha = 0.5*t0
beta = 3.37
V0 = 1.0
lambda_decay = 1.0
vmax = 2.2

L_size, W_size = physical_coordinate(N, L)
x_min, y_min = 1, 0 # x_min is chosen 1 for avoiding negative co-ordinates due to finite point effects
x_max, y_max = L_size, W_size
length = L_size - x_min
width = W_size - y_min

#=================================================
# Multiprocessing Globals
#=================================================
global_syst = None
global_idx_up = None
global_idx_down = None
global_idx_left = None
global_idx_right = None

def init_worker(syst, i_y1, i_y2, i_x1, i_x2):
    """Initializes globals for every spawned worker process."""
    global global_syst, global_idx_up, global_idx_down, global_idx_left, global_idx_right
    global_syst = syst
    global_idx_up = i_y1
    global_idx_down = i_y2
    global_idx_left = i_x1
    global_idx_right = i_x2

#=================================================
# Useful definitions
#=================================================
sin_30 = math.sin(math.radians(30))
cos_30 = math.cos(math.radians(30))

graphene = kwant.lattice.general(
    [(3/2, -math.sqrt(3)/2), (3/2, math.sqrt(3)/2)],
    [(0,0),(1,0)],
    norbs=4
)
A, B = graphene.sublattices 

tau_z = np.array([
    [-1,0,0,0],
    [0,-1,0,0],
    [0,0,1,0],
    [0,0,0,1]
])
ax, ay = -1, 0
dx, dy = sin_30, -cos_30
cx, cy = sin_30, cos_30

#=================================================
# Disorder
#=================================================
def exponential_impurity_disorder(syst, Nd, lambda_decay, V0, seed=None):
    if seed is not None:
        np.random.seed(seed)

    sites = list(syst.sites())
    L = len(sites)
    positions = np.array([site.pos for site in sites])
    impurity_sites = np.random.choice(L, size=Nd, replace=False)

    # truncated gaussian amplitudes
    a_trunc, b_trunc = -2.2, 2.2
    Amp = truncnorm.rvs(a_trunc, b_trunc, loc=0, scale=1, size=Nd)

    disorder = np.zeros(L)
    for i, imp in enumerate(impurity_sites):
        r_imp = positions[imp]
        dist = np.linalg.norm(positions - r_imp, axis=1)
        disorder += Amp[i] * np.exp(-dist/lambda_decay)

    disorder *= V0
    return np.column_stack((positions, disorder))


#=================================================
# Interactions & Matrices
#=================================================
def onsite_matrix():
    H1 = np.array([[-mu + Bz, Bx -1J*By],[Bx +1J*By, -mu - Bz]])   
    H2 = np.array([[-delta , 0],[0, -delta]])
    H3 = np.array([[-delta , 0],[0, -delta]])
    H4 = np.array([[mu + Bz,Bx -1J*By],[Bx +1J*By, mu - Bz]])
   
    return np.block([[H1, H2], [H3, H4]])

def displacement(pos, disp_type, strain):
    x, y = pos
    xr, yr = x, y

    # Linearly varying strain from one end 
    if disp_type == 'qx':
        mat = np.array([[strain*x, 0],[0, 0]])
    elif disp_type == 'qy':
        mat = np.array([[0, 0],[0, strain*y]])

    # Linearly varying strain from the centre towards the end of strip
    elif disp_type == 'both_y':
        yc = (y_max + y_min)/2
        yr = y - yc
        return np.array([0, strain * yr*abs(yr)])
    elif disp_type == 'both_x':
        xc = (x_max + x_min)/2
        xr = y - xc
        return np.array([strain * xr*abs(xr), 0])
    else:
        raise ValueError("Unknown strain type")

    disp_x = mat[0,0]*x + mat[0,1]*y
    disp_y = mat[1,0]*x + mat[1,1]*y
    return np.array([disp_x, disp_y])

def hopping_strained(site1, site2, direction, strain):
    p1, p2 = site1.pos, site2.pos
    d0 = np.linalg.norm(p1 - p2)

    p1_strained = p1 + displacement(p1, disp_type=direction, strain=strain)
    p2_strained = p2 + displacement(p2, disp_type=direction, strain=strain)
    ds = np.linalg.norm(p1_strained - p2_strained) 
    
    return np.exp(-beta * (ds / d0 - 1))

def hop_matrix(site1, site2, dvec, direction, flag, strain):
    d_x, d_y = dvec
    if flag == "yes":
        strained_amount = hopping_strained(site1, site2, direction, strain=strain)
        t_loc = t0*strained_amount
        alpha_loc = alpha*strained_amount
    elif flag == "no":
        t_loc = t0
        alpha_loc = alpha

    H1 = np.array([[-t_loc, alpha_loc*(d_x - 1j*d_y)],
                   [-alpha_loc*(d_x + 1j*d_y), -t_loc]])
    H2 = np.zeros((2,2))
    H3 = np.zeros((2,2))
    H4 = np.array([[t_loc, -alpha_loc*(d_x - 1j*d_y)],
                   [alpha_loc*(d_x + 1j*d_y), t_loc]])

    return np.block([[H1, H2], [H3, H4]])

# Parameterized Kwant value functions
def hop_00(s1, s2, strain): return hop_matrix(s1, s2, (ax, ay), direction, flag_str, strain)
def hop_10(s1, s2, strain): return hop_matrix(s1, s2, (dx, dy), direction, flag_str, strain)
def hop_01(s1, s2, strain): return hop_matrix(s1, s2, (cx, cy), direction, flag_str, strain)

#=================================================
# Build the system (Parameterized)
#=================================================
def rec_shape(pos):
    x, y = pos       
    return (x_min <= x <= L_size) and (y_min <= y <= W_size)

def build_system_parameterized():
    syst = kwant.Builder()
    seed = (1,1)
    
    H_onsite_base = onsite_matrix()
    syst[A.shape(rec_shape, seed)] = H_onsite_base
    syst[B.shape(rec_shape, seed)] = H_onsite_base
    if flag_dis == "yes":
        if disorder_conf == "random":

            d_array = exponential_impurity_disorder(
                        syst,
                        Nd,
                        lambda_decay,
                        V0,
                        seed=seed_dis
                    )
            for k, site in enumerate(syst.sites()):
                        disorder = d_array[k, 2]
                        syst[site] = syst[site] + disorder * tau_z  
        if disorder_conf == "manuscript":

            data = np.load(f"disorder_fig{fig_no}.npz")
            if strip == "armchair":
                    array_name = "arr_0"
            if strip == "zigzag":
                    array_name = "disorder"
            
            d_array = data[array_name]      # columns: x, y, disorder

            # Create lookup table: (x,y) -> disorder
            disorder_dict = {
                (round(x, 12), round(y, 12)): V
                for x, y, V in d_array
            }
            assigned = 0
            
            for site in syst.sites():
    
                key = (
                    round(site.pos[0], 12),
                    round(site.pos[1], 12)
                )
    
                if key not in disorder_dict:
                    raise RuntimeError(
                        f"Site at {site.pos} not found in disorder file."
                    )
    
                syst[site] = syst[site] + disorder_dict[key] * tau_z
                assigned += 1
    
            if assigned != len(d_array):
                raise RuntimeError(
                    f"Assigned {assigned} sites but disorder file contains {len(d_array)} points."
                )
    
            print(f"Successfully assigned disorder to {assigned} sites.")

    if flag_dis == "no":
        no_of_sites = len(syst.sites())
        d_array = np.zeros((no_of_sites, 3))
    # Bind param functions so system dynamically adjusts to strain values
    syst[kwant.builder.HoppingKind((0,0), A, B)] = hop_00
    syst[kwant.builder.HoppingKind((1,0), A, B)] = hop_10
    syst[kwant.builder.HoppingKind((0,1), A, B)] = hop_01
    
    return syst.finalized(), d_array


#=================================================
# Vectorized Polarisation
#=================================================
def compute_polarizations_vectorized(evals, evecs, idx1, idx2, delta_val, omega=1e-6):
    total_sites = evecs.shape[0] // 4
    k_states = evals.shape[0]
    
    # Fully vectorized reshape across all sites and eigenstates
    vecs = evecs.reshape((total_sites, 4, k_states))
    
    # Region 1 calculations
    reg1 = vecs[idx1]
    norm1 = np.sum(np.abs(reg1)**2, axis=(0, 1))
    pol1 = np.sum(np.abs(-2 * (reg1[:, 1, :] * reg1[:, 2, :] + reg1[:, 0, :] * reg1[:, 3, :])), axis=0)
    
    # Region 2 calculations
    reg2 = vecs[idx2]
    norm2 = np.sum(np.abs(reg2)**2, axis=(0, 1))
    pol2 = np.sum(np.abs(-2 * (reg2[:, 1, :] * reg2[:, 2, :] + reg2[:, 0, :] * reg2[:, 3, :])), axis=0)
    
    # Gaussian weights
    gauss = np.exp(-((omega - evals)**2) / ((delta_val / 25.0)**2))
    
    # Aggregate Valid states
    valid1 = norm1 > 1e-12
    p_one = np.sum(gauss[valid1] * (pol1[valid1] / norm1[valid1]))
    
    valid2 = norm2 > 1e-12
    p_two = np.sum(gauss[valid2] * (pol2[valid2] / norm2[valid2]))
    
    return p_one, p_two


#=================================================
# Strain Execution Loop
#=================================================
def compute_for_strain(strain_val):
    # Fetch sparse matrix instead of dense
    Ham_sparse = global_syst.hamiltonian_submatrix(params=dict(strain=strain_val), sparse=True).tocsc()

    # Sparse Shift-Invert diagonalization near zero: O(N) scaling for small k
    num_states = min(100, Ham_sparse.shape[0] - 2)
    evals, evecs = sla.eigsh(
    Ham_sparse,
    k=num_states,
    sigma=1e-9,
    which='LM'
)

    # Ensure chronological order
    idx = np.argsort(evals)
    evals = evals[idx]
    evecs = evecs[:, idx]

    up, down = compute_polarizations_vectorized(evals, evecs, global_idx_up, global_idx_down, delta, omega=0)
    left, right = compute_polarizations_vectorized(evals, evecs, global_idx_left, global_idx_right, delta, omega=0)

    return evals, left, right, up, down


# ===============================
# Main execution
# ===============================
if __name__ == "__main__":
    
    print("Building parameterized Kwant system globally...")
    syst, disorder_array = build_system_parameterized()
    no_of_sites = len(syst.sites)
    print("Number of lattice points : " , no_of_sites)
    
    # Pre-compute fixed spatial indices once!
    coords = np.array([site.pos for site in syst.sites])
    xs, ys = coords[:, 0], coords[:, 1]

    xhalf = (xs.min() + xs.max()) / 2
    yhalf = (ys.min() + ys.max()) / 2
    
    idx_left = np.where(xs <= xhalf)[0]
    idx_right = np.where(xs > xhalf)[0]
    idx_up = np.where(ys <= yhalf)[0]
    idx_down = np.where(ys > yhalf)[0]

    n_workers = min(cpu_count(), 16)
    print(f"Running with {n_workers} workers")
    
    # Initialize pool with shared memory structure
    init_args = (syst, idx_up, idx_down, idx_left, idx_right)
    with Pool(n_workers, initializer=init_worker, initargs=init_args) as pool:
        results = list(pool.imap(compute_for_strain, strain_array))

    # ===============================
    # unpack results
    # ===============================
    e_vals = []
    poll, polr, polu, pold = [], [], [], []

    for near_zero, left, right, up, down in results:
        e_vals.append(near_zero)
        poll.append(left)
        polr.append(right)
        polu.append(up)
        pold.append(down)

    e_vals = np.array(e_vals)
    poll = np.array(poll)
    polr = np.array(polr)
    polu = np.array(polu)
    pold = np.array(pold)

    # ===============================
    # save results
    # ===============================
    np.savez(
        f"evals_{seed_dis}_{direction}_b{b}_mu{mu}_{strip}.npz",
        evals=e_vals,
        strain=strain_array
    )

    np.savez(
        f"pol_l_r_u_d_{seed_dis}_{direction}_b{b}_mu{mu}_{strip}.npz",
        pol_left=poll,
        pol_right=polr,
        pol_up=polu,
        pol_down=pold,
        strain=strain_array
    )
    np.savez(f"disorder_{seed_dis}_{direction}_b{b}_mu{mu}_{strip}.npz", disorder=disorder_array)

    print(f"Finished and saved results for {seed_dis}_{B}_{direction}.")
