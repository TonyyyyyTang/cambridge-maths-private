import sympy as sp, itertools
def E(n,i,j): return sp.Matrix(n,n,lambda a,b:int((a,b)==(i,j)))
for n in range(1,5):
    B=[E(n,i,j) for i in range(n) for j in range(n)]
    C=sp.Matrix([list(X*Y-Y*X) for X in B for Y in B])     # rows span W (bilinearity)
    assert C.rank()==n*n-1
    ns=C.nullspace()                                       # functionals killing all commutators
    assert len(ns)==1
    tr=sp.Matrix(list(sp.eye(n))); assert sp.Matrix.hstack(ns[0],tr).rank()==1
    print("n =",n,": dim W =",C.rank(),"= dim ker Tr; functionals vanishing on commutators = multiples of Tr")
