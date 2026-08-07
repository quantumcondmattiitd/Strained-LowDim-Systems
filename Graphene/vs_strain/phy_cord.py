import numpy as np

def physical_coordinate(N, L):
    '''Provides the physical co-ordinates for chosen N & L in which 
    kwant generates the lattice : Refer to Fig1(II - A) in manuscript
    for the description about unit cells as well as how N & L are defined.'''
    
    x_min, y_min = 1, 0
    if L == 2:
        x = 5
    if L > 2:
        L_prime = L- 2
        x = L_prime* 3 + 5 
    if N == 2:
        y = np.sqrt(3)/2
    if N> 2:
        y = (N-1)*np.sqrt(3)/2
    x += x_min +0.2
    y += y_min + 0.2
    return x, y 
