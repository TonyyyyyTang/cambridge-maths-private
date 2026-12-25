# finite description: f takes value c0 at 1 and value c1 at every n>=2, so f^{-1}(U) is
# determined by which of {1}, {n>=2} it contains; open in tau iff empty or contains the tail.
from fractions import Fraction as F
f={'one':0,'tail':1}
def is_open(s): return s==set() or 'tail' in s
xs=[F(k,4) for k in range(-12,13)]
for x in xs: assert is_open({k for k,v in f.items() if v>x})
# the same map is not continuous into the usual topology: (-1/2,1/2) pulls back to {1}
assert not is_open({k for k,v in f.items() if F(-1,2)<v<F(1,2)})
# the reversed map (1 at n=1, 0 on the tail) fails for rho, so the order of the values matters
assert not is_open({k for k,v in {'one':1,'tail':0}.items() if v>F(1,2)})
# second example f(n)=n: complement of f^{-1}((x,oo)) is {n<=x}, finite
for x in xs: assert [n for n in range(1,1000) if not n>x]==list(range(1,max(0,x.__floor__())+1))
print("PASS q4E")
