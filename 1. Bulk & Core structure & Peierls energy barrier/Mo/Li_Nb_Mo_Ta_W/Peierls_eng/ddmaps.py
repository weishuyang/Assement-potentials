import numpy as np
import atomman as am
import atomman.unitconvert as uc
import matplotlib.pyplot as plt

a=3.1666864027306
alat = uc.set_in_units(a, 'angstrom')
burgers = np.array([alat*np.sqrt(3)/2, 0.0, 0.0])
base=am.load('atom_data',f'base_f.lmp')
dislocation=am.load('atom_data',f'image_15.lmp')
# base=am.load('atom_dump',f'base.dump')
# dislocation=am.load('atom_dump',f'screw.dump')
# Compute neighbors and dd
neighbors = dislocation.neighborlist(cutoff = 0.9*alat)
dd = am.defect.DifferentialDisplacement(base, dislocation, neighbors=neighbors, reference=0)
ddmax = np.linalg.norm(burgers) / 2   # a/2<111> bcc dislocations useb|/2
# Set dict of keyword parameter values (just to make settings same for all plots below)
params = {}
params['plotxaxis'] = 'y'
params['plotyaxis'] = 'z'
params['xlim'] = (-10, 10)
params['ylim'] = (-10, 10)
params['zlim'] = (alat*3**0.5 / 2 - 0.01, 2 * alat*3**0.5 / 2 + 0.01) # Should be one periodic width (plus a small cushion)
params['figsize'] = 20         # Only one value as the other is chosen to make plots "regular"
params['arrowwidth'] = 1/75    # Made bigger to make arrows easier to see
params['arrowscale'] = 2.5    # Typically chosen to make arrows of length ddmax touch the corresponding atom circles
dd.plot('x', ddmax, **params)
plt.title('x component')
plt.savefig('ddmaps_f.png', format='png')
print("Plot saved as ddmaps_i.png")

