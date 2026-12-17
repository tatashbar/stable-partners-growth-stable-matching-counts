"""Rational subdivision for the two-swap charge.

Every vertex test is sufficient on an entire closed box. Decisions use
only fractions. Intersecting boxes share the boundary, so no rounding,
strict inequality, or limiting argument discards interior positive points.
"""
from fractions import Fraction as F
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
A = F(34657,100000)
B = F(149,1000)
C = F(347,1000)
S = F(52,100)
F0 = F(154,1000)
K = F(2375,10000)
L = F(475,10000)


@lru_cache(None)
def exponential(z):
    """For 0 <= z <= 1, bound exp(z) by a polynomial and geometric tail."""
    assert 0 <= z <= 1
    acc = term = F(1)
    for i in range(1, 10):
        term *= z/i
        acc += term
    return acc, acc + (term*z/10)/(1-z/11)


def ratio_min(x, r):
    """Lower bound for ((x-r)/(x+r))**2 when x+r > 0."""
    if x[0] > r[1]:
        return ((x[0] - r[1])/(x[0] + r[1]))**2
    if r[0] > x[1]:
        return ((r[0] - x[1])/(r[0] + x[1]))**2
    return F(0)


def boundary(x, y, r, t):
    # Need max{a-x, log(1+(1-exp(-p))(1-exp(y-a))/(exp(q)-1))}
    # >= f(x)+f(y)-K*(D1^2+D2^2). Both candidates increase with a.
    need = 2*F0 - S*(x[0]+y[0]) - K*(ratio_min(x,r)+ratio_min(y,t))
    if A-x[1] >= need:
        return True
    p = x[0]+r[0]
    q = y[1]+t[1]
    assert q > 0
    num = (1-1/exponential(p)[0])*(1-1/exponential(A-y[1])[0])
    den = exponential(q)[1]-1
    return num >= (exponential(need)[1]-1)*den


def crossing(u,v):
    # The required ratio is 1+(exp(A-u)-1)/(exp(A+v)+1),
    # nonincreasing in each coordinate.
    need = F0-S*u[0]-L*ratio_min(u,v)
    if need <= 0:
        return True
    num = exponential(A-u[1])[0]-1
    den = exponential(A+v[1])[1]+1
    return num >= (exponential(need)[1]-1)*den


def certify(test, bounds):
    """Bisect the widest coordinate of every box not yet certified."""
    stack = [(tuple((F(0),a) for a in bounds), 0)]
    leaves = depth = 0
    while stack:
        box, level = stack.pop()
        if test(*box):
            leaves += 1
            depth = max(depth,level)
            continue
        assert level < 100, box
        j = max(range(len(box)), key=lambda i: box[i][1]-box[i][0])
        a,b = box[j]
        mid = (a+b)/2
        for interval in ((a,mid),(mid,b)):
            stack.append((box[:j]+(interval,)+box[j+1:],level+1))
    print(test.__name__, "verified,", leaves, "closed boxes, depth", depth)


if __name__ == '__main__':
    certify(boundary, (B,B,C,C))
    certify(crossing, (B,C))

