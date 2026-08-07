'''
This module contains all the varying parameters one can put to obtain the variation of quantities i.e., polarisation, band gap, mode splittng, vs strain.
    Nd : no of disorder points
    seed_dis : random seed chosen for reproducibility
    s1, s2 : range of strain 
    number : no of points chosen in between the strain 
    direction : strain type
    Bx, By, Bz : magnetic field 
    strip : chose armchair or zigzag 
    flag_dis : Put "yes" to consider disorder & "no" to disable disorder 
    disorder_conf : Choose "random" for any new random disorder or "manuscript" to generate manuscript figures
    fig_no : Choose "fig_no" if disorder_conf is chosen as "manuscript" to reproduce the manuscript figure
    For armchair : N = 3 and L = 171 (Longer edge is armchair)
    For zigzag : N = 173 and L = 3 (Longer edge is zigzag)
 Running this returns files of type:

    1. disorder_'seed_dis'.npz : ndarray of 3D which contains the co-ordinates of the respective lattice sites and the disorder 'V' at those points
    2. evals_'seed_dis'_'direction'_bx'value'_mu'value'.npz : contains eigenvalues for the specific chosen parameters
    3. pol_l_r_u_d_'seed_dis'_bx'value'_mu'value'.npz : contains polarisation values of region left, right, up, down 
'''


Nd = 0
seed_dis =  0
mu = 2.0
s1, s2, number =  1e-5, 9e-4, 800
direction = "qy"
Bx, By, Bz  = 0.00, 0.6, 0.0 
N, L =171, 3
strip = 'zigzag' #armchair or zigzag
if strip == 'zigzag' : b = By  
else : b = Bx
flag_dis = "no" # yes or no
disorder_conf = "manuscript" #random or manuscript
fig_no = 12
''' 
    Strain profiles
    Linearly varying from one end(x/y) : qx/qy
    Linearly varying from centre of strip towards end : both_x/both_y
'''
