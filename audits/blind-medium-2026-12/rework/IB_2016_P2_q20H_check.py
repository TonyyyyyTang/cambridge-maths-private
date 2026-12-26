from sympy import *
P=Matrix([[Rational(1,3),0,Rational(1,3),Rational(1,3)],[0,Rational(1,4),0,Rational(3,4)],
          [Rational(1,2),Rational(1,2),0,0],[0,Rational(2,3),0,Rational(1,3)]])
assert all(sum(P.row(i))==1 for i in range(4))
# (i) formula against exact matrix powers
M=eye(4)
for n in range(12):
    assert M[3,1]==Rational(8,17)*(1-Rational(-5,12)**n), n
    M=M*P
# (ii) exact: first-passage sum f^(n) by taboo powers, summed as (I-Q)^{-1} r with state c removed
keep=[0]  # c is reachable only from a, and a only from a,c: from b,d hitting prob is 0
assert P[1,2]==P[3,2]==0 and P[1,0]==P[3,0]==0
Q=Matrix(3,3,lambda i,j:P[[0,1,3][i],[0,1,3][j]])
row=Matrix([[1,0,0]]); r=Matrix([P[0,2],P[1,2],P[3,2]]); tot=0
for n in range(60): tot+=(row*r)[0]; row=row*Q
assert abs(tot-Rational(1,2))<Rational(1,10**20)
# (iii) limit
L=Matrix([[0,Rational(8,17),0,Rational(9,17)]]*4)
assert max(abs(x) for x in (P**80-L))<Rational(1,10**12)
print("eigenvalues",P.eigenvals()); print("PASS: (i) n=0..11 exact, (ii) 1/2, (iii) limit rows (0,8/17,0,9/17)")
