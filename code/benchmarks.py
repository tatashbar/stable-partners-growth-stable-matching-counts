"""Enclose the XOR rate and the finite upper bounds with integers only."""
from ast import literal_eval
from math import isqrt, factorial
from fractions import Fraction as F
from pathlib import Path

# r(2m)=3-2/r(m)^2 and 2<=r<=3. Scaled directed bounds.
scale = 10**32
def ceil_div(a,b):
    return -(-a//b)

lo = hi = 2*scale
ratios = []
for j in range(40):
    ratios.append((lo,hi))
    lo = 3*scale-ceil_div(2*scale**3,lo**2)
    hi = 3*scale-(2*scale**3)//hi**2
    assert 2*scale<=lo<=hi<=3*scale
# The remaining nested radical starts between 2 and 3.
lo,hi=2*scale,3*scale
for a,b in reversed(ratios):
    lo=isqrt(a*lo)
    hi=isqrt(b*hi-1)+1
assert 2280142072*scale < lo*10**9 < hi*10**9 < 2280142073*scale
print('XOR lower and upper in units of 10^-32',lo,hi)

nums=literal_eval(Path(__file__).with_name("weights.py").read_text().split("numbers = ")[1].split("assert len")[0])
w=[F(z,10**12) for z in nums[:-1]]
def exp_interval(x):
    # Taylor at x/64 followed by six squarings.
    y=x/64
    assert 0<=y<=1
    a=sum(y**j/factorial(j) for j in range(48))
    b=a+y**48/factorial(48)/(1-y/49)
    return a**64,b**64
def bound(x):
    a,b=exp_interval(x)
    assert int(a)==int(b)
    return int(b)
S=sum(w)+F(nums[-1],10**12*80)
assert S==F(3173263541407,3200000000000)
a,b=exp_interval(S)
assert F(2695664810,10**9)<a<b<F(2695664811,10**9)
print("base of the unrestricted upper bound in (2.695664810, 2.695664811)")
print("n, XOR, deletion, unrestricted cap, missing cap from weights")
m,j,prev,loss=1,1,1,1
for step in range(1,7):
    loss*=j
    m*=2
    j,prev=(2 if m==2 else 3*j**2-2*prev**4),j
    cap=m*sum(w[:m-1])
    print(m,j,j-loss,bound(cap),bound(cap-w[m-2]))

