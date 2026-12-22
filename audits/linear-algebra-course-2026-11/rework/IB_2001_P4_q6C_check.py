from sympy import Matrix, symbols, eye, zeros, factor, expand
x = symbols('x')
M = Matrix([[1,0,1,0],[0,1,0,0],[0,-1,2,0],[0,0,0,2]])
I = eye(4)
assert expand((x*I-M).det() - (x-1)**2*(x-2)**2) == 0
assert (M-I).rank() == 3 and (M-2*I).rank() == 2
assert (M-I)*(M-2*I) != zeros(4) and (M-I)**2 != zeros(4)
assert (M-I)*(M-2*I)**2 != zeros(4)
assert (M-I)**2*(M-2*I) == zeros(4)
J = Matrix([[1,1,0,0],[0,1,0,0],[0,0,2,0],[0,0,0,2]])
P = Matrix([[1,0,1,0],[0,1,0,0],[0,1,1,0],[0,0,0,1]])
Pi = Matrix([[1,1,-1,0],[0,1,0,0],[0,-1,1,0],[0,0,0,1]])
assert P.det() == 1 and P*Pi == I and Pi*M*P == J
print("PASS: char poly, min poly, J and P verified exactly")
