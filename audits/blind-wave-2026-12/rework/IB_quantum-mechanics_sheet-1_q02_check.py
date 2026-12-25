import math
h,c=6.62607015e-34,2.99792458e8
E=h*c/5e-7; flux=1e-10/E
print('photon energy',E,'J =',E/1.602176634e-19,'eV; photon flux',flux,'/m^2/s')
for d in (2,5,6,7,8): print('pupil diameter',d,'mm: area',math.pi*(d/2e3)**2,'m^2, photons/s',flux*math.pi*(d/2e3)**2)
N=flux*math.pi*9e-6; assert 5e3<N<1e4
print('OK')
