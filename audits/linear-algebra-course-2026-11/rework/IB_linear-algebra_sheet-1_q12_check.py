import sympy as sp
import random
random.seed(2)
def rk(m,n,k):
    if k==0: return sp.zeros(m,n)
    while True:
        M=sp.Matrix(m,k,lambda i,j:random.randint(-2,2))*sp.Matrix(k,n,lambda i,j:random.randint(-2,2))
        if M.rank()==k: return M
cnt=0
for dT,dU,dV,dW in [(3,2,3,2),(2,3,2,3),(2,2,3,3),(1,3,2,1),(3,3,2,2)]:
    for r in range(min(dT,dU)+1):
        for s in range(min(dV,dW)+1):
            a=rk(dU,dT,r); b=rk(dW,dV,s); cols=[]
            for i in range(dV):
                for j in range(dU):
                    th=sp.zeros(dV,dU); th[i,j]=1
                    cols.append(sp.Matrix(list(b*th*a)))
            assert sp.Matrix.hstack(*cols).rank()==r*s; cnt+=1
print(cnt,"cases, including r=0 and s=0")
print("PASS: rank(Phi) = r*s in all cases")
