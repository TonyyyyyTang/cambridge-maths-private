"""Integrate rho L u' + s*rho u^2/2 = k V, V' = -A u from rest; compare with the closed forms (s=0)."""
import numpy as np
from scipy.integrate import solve_ivp
def run(V0, rho, L, a, k, s):
    A = np.pi*a*a
    ev = lambda t, z: z[0]; ev.terminal = True; ev.direction = -1
    r = solve_ivp(lambda t, z: [-A*z[1], (k*z[0]/rho - s*z[1]**2/2)/L], [0, 1e5], [V0, 0],
                  events=ev, rtol=1e-10, atol=1e-14, max_step=np.inf)
    return r.t[-1], r.y[1].max(), r.y[1][-1]
rng = np.random.default_rng(1)
for _ in range(4):
    rho, L, a, k = rng.uniform(.5, 3, 4)
    T = np.sqrt(np.pi*rho*L/k)/(2*a)
    for V0 in (.01, 1, 50):
        t, u, _ = run(V0, rho, L, a, k, 0)
        U = V0/a*np.sqrt(k/(np.pi*rho*L))
        assert abs(t/T-1) < 1e-6 and abs(u/U-1) < 1e-6, (t, T, u, U)
print("no entry head: emptying time independent of V0, T and u_max formulae agree")
rho = L = a = k = 1.; T = np.sqrt(np.pi)/2
for V0 in (.001, .1, 1, 10):
    t, u, uend = run(V0, rho, L, a, k, 1)
    A = np.pi
    # exact solution w=u^2 of w' - w/(AL) = -2kV/(rho A L), w(V0)=0, evaluated at V=0
    w0 = 2*k/rho*(A*L - (V0+A*L)*np.exp(-V0/(A*L)))
    assert abs(uend**2/w0-1) < 1e-5
    print(f"with entry head rho u^2/2: V0/(AL)={V0/A:.4f}  time/T={t/T:.4f}  umax/U={u/(V0/np.sqrt(np.pi)):.4f}")
