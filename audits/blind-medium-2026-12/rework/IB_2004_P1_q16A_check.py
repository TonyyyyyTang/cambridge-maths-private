import mpmath as mp
mp.mp.dps=20
def test(p,al):
    m=len(al)
    P=lambda z:mp.polyval(p,z)
    q=lambda z:mp.fprod(z-a for a in al)
    dq=lambda i:mp.fprod(al[i]-al[j] for j in range(m) if j!=i)
    F=lambda x:P(x)/q(x)
    # direct real-line integration (oscillatory, both half-lines separately)
    I=0
    for s in (1,-1):
        for w,t in ((mp.cos,1),(mp.sin,1j*s)):
            for part,u in ((mp.re,1),(mp.im,1j)):
                G=lambda x:part(F(s*x))*w(x)
                I+=t*u*mp.quadosc(G,[0,mp.inf],omega=1)
    R=2j*mp.pi*sum(P(al[i])*mp.exp(1j*al[i])/dq(i) for i in range(m) if mp.im(al[i])>0)
    print(mp.nstr(I,12),mp.nstr(R,12)); assert abs(I-R)<1e-9
test([1,2-1j],[1+2j,-1-1j])              # deg p = m-1, conditionally convergent
test([2,0,1j],[1j,-2j,0.5+1j])           # deg p = m-1
test([1],[1-1j])                          # no upper poles: 0
test([1],[0.3+1j])                        # m=1
print("OK")
