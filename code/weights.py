"""Exact arithmetic for the bidirectional two-swap upper bound. Standard Python 3."""
from fractions import Fraction as F
from functools import cache
from math import prod, factorial

N, M = 80, 512
DELTA = F(61,1000)
# First N weights followed by the tail constant, scaled by 10^12.
numbers = [346573763567, 147976477225, 93848585808, 61834754689, 46918273217, 34444496561, 27199135830, 21917554906, 18075513672, 15132377349, 12898086432, 11098162871, 9730119919, 8652963697, 7704002280, 6895709103, 6233181285, 5640659320, 5117537793, 4686705829, 4295364718, 3944962517, 3649013981, 3377650161, 3131021836, 2917223950, 2722360405, 2543281583, 2378683757, 2234063239, 2100612253, 1976966456, 1866849344, 1764823095, 1669658849, 1580887834, 1498017177, 1420599151, 1348990715, 1283970159, 1222716344, 1165167172, 1111048946, 1060126510, 1012180608, 967008542, 925737997, 887753252, 852116395, 818273544, 786151864, 756626222, 728465427, 701648907, 676098426, 651744812, 628522617, 606370328, 585230059, 565620002, 547280930, 529772737, 513197102, 497509616, 482423861, 467929371, 453998111, 440604633, 427724649, 420683441, 420683441, 420683441, 420683441, 420683441, 420683441, 420683441, 420683441, 420683441, 420683441, 420683441, 2053218185735]
assert len(numbers)==N+1
C = F(numbers[-1],10**12)
h = [F(0)] + [F(z,10**12) for z in numbers[:-1]]
S = sum(h)+C/N
h += [C/d/(d-1) for d in range(N+1,M+1)]
a,b,c = h[1:4]
bonus = [F(0)]*(M+1)
bonus[4]=DELTA
for r in range(5,80):
    bonus[r]=(h[r-1]-bonus[r-1])/2
    assert 0<bonus[r]<h[r]
    s=r+1
    need = 2*bonus[r]
    assert F(198,1000)>=need
    assert b-F(146,1000)+b>=need
    assert b-F(154,1000)+F(52,100)*b>=need
    assert c>=need
    for t in range(4,r):
        assert (r-t)*h[t]-bonus[t]>=need
T = [F(0)]
for d in range(1,M+1):
    T.append(T[-1] + (d+1)*h[d] + bonus[d])
a,b,c = h[1:4]

# Lower enclosure of exp(x) by the first 81 Taylor terms,
# rounded down after each operation, for positive x.
U = 10**26
@cache
def ex(x):
    assert x>0
    t = w = U
    y = (x.numerator*U)//x.denominator
    for k in range(1,81):
        t = t*y//(U*k)
        w += t
        if not t:break
    return w
# Upper enclosure for 0 <= x < 2 by geometric series on the tail.
def upper(x):
    assert 0<=x<2
    return (sum(x**k/factorial(k) for k in range(31))+
            x**31/factorial(31)/(1-x/32))
def check(r,*values):
    # sum of lambda(values) < r via exp(r) prod(1-exp(-v)) > 1
    z = [ex(v) for v in values]
    assert ex(r)*prod(w-U for w in z)>U*prod(z)
assert all(h[i]>=h[i+1]>0 for i in range(1,M))
assert C>=2+F(4,N*(N+3))
assert 34657<=10**5*a<=34658 and ex(2*a)>2*U
assert F(147,1000)<=b<=F(149,1000)
assert c>=F(93,1000) and h[4]>DELTA
assert upper(S)<F(2696,1000)
assert upper(F(7,20))<F(3,2)
assert upper(F(15,100))<F(19,15)
assert 10*h[2]>1
check(T[1],2*a)
D=F(146,1000)
for d in range(2,N+2):
    check(T[d]+b+min(D,F(154,1000)-F(52,100)*h[d]),2*h[d])
check(T[81]-F(4,100),2*h[81])
check(T[512]-F(16,100),2*h[512])
print('sum',S,'base below 2.696',flush=True)
# Transfer to a first movement from the other direction.
def transfer(m,l,d):
    value=max(0,d-m-max(l,3))*h[l]
    if l==1:return F(0)
    if l>=4 and value:
        value-=max(0,2*max(bonus[d+1-m:80],default=F(0))-(h[l]-bonus[l]))
    assert value>=0
    return value
# For any reverse support s>=6 with a nonzero transfer,
# e = d+2-m is a lower bound on s. The actual reserve
# available increases with s, so it suffices to check each
# support s using e=s, the maximal transfer.
for l in range(4,79):
    for s in range(l+2,81):
        assert (s-1-l)*h[l]-bonus[l]-transfer(2,l,s)>=2*bonus[s-1]
# Elementary Jensen payment for an exceptional swap.
for i in range(680):
    v=F(i+1,1000)
    assert ex(F(7125,10000)*((1-v)/(1+v))**2)*(2+F(i,1000))>=F(268,100)*U
n=0
for d in range(2,M+1):
    for l in range(1,min(d,80)+1):
        if l==1 and d>3: continue
        t=0 if d==M else h[d-1]+h[d]
        bonus_l=b if l>=2 else 0
        reverse=transfer(3,l,d)
        try:check(2*a+T[l]+bonus_l+reverse-D,h[l]+t)
        except AssertionError: print('ordinary',l,d);raise
    for l in range(1,(80 if d==M else d)+1):
        if l==1 and d>2:continue
        t=0 if d==M else h[d-1]+F(168,100)*h[d]
        bonus_l=b if l>=2 else 0
        reverse=transfer(2,l,d)
        try:check(a+T[l]+T[d]+bonus_l+reverse,h[l]+t,2*h[d])
        except AssertionError:print('exceptional',l,d);raise
        n+=1
print('exceptional inequalities checked',n)
