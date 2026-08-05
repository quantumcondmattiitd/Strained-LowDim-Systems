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
    disorder_conf : Choose "random" for any any random disorder or "manuscript" to generate manuscript figures
    fig_no : Choose "fig_no" if disorder_conf is chosen as "manuscript" to reproduce the manuscript figure
    
Running this returns files of type:

    1. disorder_'seed_dis'.npz : ndarray of 3D which contains the co-ordinates of the respective lattice sites and the disorder 'V' at those points
    2. evals_'seed_dis'_'direction'_bx'value'_mu'value'.npz : contains eigenvalues for the specific chosen parameters
    3. pol_l_r_u_d_'seed_dis'_bx'value'_mu'value'.npz : contains polarisation values of region left, right, up, down 
'''


Nd = 20
seed_dis =  4
mu = 2.0
s1, s2, number =  1e-5, 4e-5, 4
direction = "qx"
Bx, By, Bz  = 0.60, 0.0, 0.0  
strip = 'zigzag' #armchair or zigzag
if strip == 'zigzag' : B = By  
else : B = Bx
flag_dis = "yes" # yes or no
disorder_conf = "random" #random or manuscript
fig_no = 7
''' 
    Strain profiles
    Linearly varying from one end(x/y) : qx/qy
    Linearly varying from centre of strip towards end : both_x/both_y
'''

