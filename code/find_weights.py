"""Optional search for the 80 prefix weights and the tail parameter.

Use OPENBLAS_NUM_THREADS=1 python3 -I find_weights.py with NumPy and SciPy.
This is a numerical heuristic. BLAS or solver versions can change the
last digits. The exact certificate is checked separately in weights.py. Neither the optimization nor optimality of the
weights is needed by the proof.
"""
from math import ceil, log
import numpy as np
from scipy.optimize import linprog


coef = [0, 0, 0.076832, 0.10486, 0.12072, 0.12904, 0.13528, 0.1384, 0.141, 0.1436, 0.14568, 0.144]
def search(n=80, m=512, reduce=1):
    # Heuristic relaxation only. This preserves the exploratory order
    # of the cuts to reproduce weights. It relaxes the transfer (B3),
    # truncates the search for critical child degrees, and uses rough
    # starting budgets for (B1). The complete certificate is checked
    # in growth_weights12.py without these relaxations.
    # An affine expression is stored as coefficients on
    # x = (h_1,...,h_n,C) plus an optional constant offset.
    rows = np.eye(n+1)
    h = np.zeros((m+1,n+1))
    h[1:n+1] = rows[:-1]
    for d in range(n+1,m+1):
        h[d] = rows[-1]/d/(d-1)
    objective = h[:n+1].sum(axis=0) + rows[-1]/n
    offsets = np.zeros(m+1)
    offsets[4] = 0.061
    bonus = np.zeros_like(h)
    for r in range(5,80):
        offsets[r] = -offsets[r-1]/2
        bonus[r] = (h[r-1]-bonus[r-1])/2
    # T_d and A_j have the same offset at each index.
    T = np.cumsum(h*np.arange(1,m+2)[:,None],axis=0)
    T += np.cumsum(bonus,axis=0)
    A = T + h[1] + h[2]
    A[1] = 4*h[1]
    offset = np.cumsum(offsets)

    matrix, rhs = [], []
    def at_least(row, value=0):
        matrix.append(row)
        rhs.append(value)
    at_least(h[4],0.061001)
    at_least(h[2],.12)
    at_least(h[3],.07)
    at_least(h[1],log(2)/2)
    at_least(h[1]-2*h[2])
    at_least(1.6*h[3]-h[2])
    at_least(-h[3],-.1)
    at_least(rows[-1],2+4/n/(n+3))
    for d in range(1,n+1):
        at_least(h[d]-h[d+1])

    def lam(t):
        return -np.log(-np.expm1(-t))
    def derivative(t):
        return -1/np.expm1(t)
    def tangent(row, constant, *terms):
        # Require row @ x + constant to dominate the tangent
        # at the current x of the sum of lambda(z @ x).
        bound = 0
        for z in terms:
            value = z @ x
            row = row - derivative(value)*z
            bound += lam(value)-value*derivative(value)
        at_least(row,bound-constant)

    x = np.array([2.15/(d*d+2*d+3) for d in range(1,n+1)]+[2.3])
    for _ in range(25):
        tangent(T[n+1],offset[n+1]-.04,2*h[n+1])
        tangent(T[m],offset[m]-.16,2*h[m])
        for d in range(2,n+2):
            tangent(T[d]+h[2],offset[d]+coef[min(11,d)],2*h[d])
        for d in range(3,m+1):
            t = 1.68*h[d]+h[d-1] if d<m else h[0]
            # Take the largest residual over child degrees.
            length=min(d,m-1)
            cost=np.maximum(0,d-2-np.where(np.arange(1,length+1)==2,3,np.arange(1,length+1))) * reduce if d<m else np.r_[np.full(n,2e6), np.zeros(length-n)]
            scores = lam((t+h[1:length+1])@x)-(A[1:length+1]@x+offset[1:length+1])-cost*(h[1:length+1]@x)
            j = scores.argmax()+1
            violation = (lam((t+h[j])@x)+lam(2*h[d]@x)
                         -(T[d]+A[j])@x-offset[d]-offset[j])
            if n+2<d<m and violation < -1e-5:
                continue
            tangent(T[d]+A[j]+h[j]*cost[j-1],offset[d]+offset[j],2*h[d],t+h[j])
        result = linprog(objective,-np.array(matrix),-np.array(rhs),
                         bounds=(1e-6,None))
        if not result.success:
            raise RuntimeError(result.message)
        if np.max(np.abs(x-result.x))<1e-8:
            break
        x = result.x
    return [ceil(q*1e12*1.0000005) for q in x]


if __name__ == "__main__":
    print(search(80,512,1))
