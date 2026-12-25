import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
g,a,rho,L,R0=1.3,.2,.9,2.,1.5
K=g*a*a/(2*rho*L)
# full tube model: state (R,u): rho L du/dt = 2 gamma/R, 4 pi R^2 Rdot = -pi a^2 u
rhs=lambda t,y:[-a*a*y[1]/(4*y[0]**2),2*g/(rho*L*y[0])]
ev=lambda t,y:y[0]-1e-2*R0
ev.terminal=True
s=solve_ivp(rhs,(0,1e4),[R0,0],rtol=1e-11,atol=1e-13,events=ev,dense_output=True)
th=np.arcsin(np.clip(s.y[0]/R0,-1,1)); T=R0**2/np.sqrt(K)*(np.pi/4-th/2+np.sin(2*th)/4)
print('max |t_formula - t_ODE|',abs(T-s.t).max()); assert abs(T-s.t).max()<1e-5
Tc=np.pi*R0**2/(4*a)*np.sqrt(2*rho*L/g); print('collapse formula',Tc,' ODE time at R=0.01R0',s.t[-1]); assert abs(Tc-s.t[-1])<1e-4*Tc
# (dagger) residual symbolically along the solution, parametrised by theta
q,k,r=sp.symbols('theta K R0',positive=True)
R=r*sp.sin(q); t=r**2/sp.sqrt(k)*(sp.pi/4-q/2+sp.sin(2*q)/4)
R1=sp.simplify(sp.diff(R,q)/sp.diff(t,q)); R2=sp.simplify(sp.diff(R1,q)/sp.diff(t,q))
res=sp.simplify(R**3*R2+2*R**2*R1**2+k); print('dagger residual',res,' Rdot at start',sp.limit(R1,q,sp.pi/2)); assert res==0
print('PASS')
