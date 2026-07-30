'''
This module calculates the polarisation in the given spatial region and local density of states within a window. 
'''

import numpy as np 

def arange_sitewise(e_vector, total_sites):
    # Reshape a flattened BdG eigenvector of size 4*N into a site-resolved form.
    return e_vector.reshape((total_sites, 4))

def polarization_region(evals, evecs, syst,
                        xhalf, yhalf,
                        delta, omega,
                        region_type):

    '''
        Compute the superconducting polarization in two spatial regions
        of the graphene strip.

        The strip is divided either
            |  left/right  |
                   or
            |  upper/lower |

        and the polarization is evaluated independently in both halves.

        The contribution from each eigenstate is weighted by a Gaussian window 
        centered at the target energy ω. 

        Returns: Summed & normalised polarisation over the chosen region    
    '''
    total_sites = len(syst.sites)
    pol_one, pol_two = 0.0, 0.0

    # Extract lattice coordinates once to avoid repeated access
    # inside the eigenstate loop.
    coords = np.array([site.pos for site in syst.sites])
    xs, ys = coords[:, 0], coords[:, 1]

    # Choose whether the strip is divided horizontally or vertically.
    if region_type == "up_down":
        vals = ys
        half = yhalf
    elif region_type == "left_right":
        vals = xs
        half = xhalf
    else:
        raise ValueError("region_type must be 'up_down' or 'left_right'")

    # Split indices (extra automatically goes to lower/left)
    idx1 = np.where(vals <= half)[0]
    idx2 = np.where(vals >  half)[0]

    # Loop over all BdG eigenstates
    for i in range(len(evals)):

        energy = evals[i]
        gauss = np.exp(-((omega - energy)**2)/((delta/25)**2))

        vector = arange_sitewise(evecs[:, i], total_sites)

        region_one = vector[idx1]
        region_two = vector[idx2]

        # ---- Region 1 ----
        '''
        The calculation uses the definition as mentiond in equation (32) in manuscript
        The nambus basis are [u_up, u_down, v_down, -v_up]
        '''
        norm1 = np.sum(np.abs(region_one)**2)
        pol1 = np.sum(np.abs(-2*(region_one[:,1]*region_one[:,2] +
                                 region_one[:,0]*region_one[:,3])))

        # ---- Region 2 ----
        norm2 = np.sum(np.abs(region_two)**2)
        pol2 = np.sum(np.abs(-2*(region_two[:,1]*region_two[:,2] +
                                 region_two[:,0]*region_two[:,3])))

        if norm1 > 1e-12:
            pol_one += gauss * (pol1 / norm1)

        if norm2 > 1e-12:
            pol_two += gauss * (pol2 / norm2)

    return pol_one, pol_two


def local_density_of_states(evals, evecs, syst, i0, delta, window):
    '''
        Compute the local density of states (LDOS) by summing the probability density
        of low-energy eigenstates within a finite energy window. The contribution of
        each state is weighted by a Gaussian function, giving greater emphasis to
        states closer to zero energy.

        Returns: xs, ys, ldos - ndarrays( co-ordinates & ldos )
    '''
    
    no_sites = len(syst.sites)
    w = window // 2
    start, end = max(0, i0 - w), min(len(evals), i0 + w)

    evals_win = evals[start:end]
    evecs_win = evecs[:, start:end]
    num_states = len(evals_win)

    # Extract lattice coordinates once to avoid repeated access
    # inside the eigenstate loop.
    coords = np.array([site.pos for site in syst.sites])
    xs, ys = coords[:, 0], coords[:, 1]

    ldos = np.zeros(no_sites)

    for k in range(num_states // 2):

        pair_idx = num_states - 1 - k
        E = evals_win[pair_idx]

        psi_minus = evecs_win[:, k]
        psi_plus  = evecs_win[:, pair_idx]

        psi_A = (psi_plus + psi_minus) / np.sqrt(2)
        psi_B = 1j * (psi_plus - psi_minus) / np.sqrt(2)

        weight = np.exp(-(E**2) / (delta/25)**2)

        psi_A = psi_A.reshape(no_sites, 4)
        psi_B = psi_B.reshape(no_sites, 4)

        prob = np.sum(np.abs(psi_A)**2, axis=1) + np.sum(np.abs(psi_B)**2, axis=1)
        ldos += prob * weight

    return xs, ys, ldos

