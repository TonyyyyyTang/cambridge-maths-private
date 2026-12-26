import numpy as np
rng=np.random.default_rng(1)
z=rng.uniform(0,4,400000)+1j*rng.uniform(-2,2,400000)
z=z[(abs(z-1)>1)&(abs(z-2)<2)]
w1=(z-1)/z; w2=(w1-.5)*1j
assert (w1.real>.5).all() and (w1.real<.75).all()
assert (w2.imag>0).all() and (w2.imag<.25).all()
ok=abs(w2.real)<50; w3=np.exp(2*np.pi*w2[ok])
assert (w3.real>0).all() and (w3.imag>0).all()
print('D -> strips -> first quadrant on',len(z),'samples: ok')
inv=lambda q:2*np.pi/(np.pi+1j*np.log(q))
print('max error inverse(f(z))-z:',abs(inv(w3)-z[ok]).max()); assert abs(inv(w3)-z[ok]).max()<1e-8
# onto: arbitrary quadrant points pull back into D and map forward again
q=np.exp(rng.uniform(-8,8,100000)+1j*rng.uniform(1e-3,np.pi/2-1e-3,100000)); p=inv(q)
assert (abs(p-1)>1).all() and (abs(p-2)<2).all()
assert (abs(np.exp(2*np.pi*1j*((p-1)/p-.5))/q-1)<1e-8).all()
print('quadrant -> D and back: ok')
r=np.exp(rng.uniform(-5,5,1000))
print('real axis -> |z-1|=1:',np.allclose(abs(inv(r+0j)-1),1),'; imaginary axis -> |z-2|=2:',np.allclose(abs(inv(1j*r)-2),2))
assert np.allclose(abs(inv(r+0j)-1),1) and np.allclose(abs(inv(1j*r)-2),2)
# another branch fails
p2=2*np.pi/(np.pi+1j*(np.log(q)+2j*np.pi)); print('branch arg+2pi lands in D:',((abs(p2-1)>1)&(abs(p2-2)<2)).any())
