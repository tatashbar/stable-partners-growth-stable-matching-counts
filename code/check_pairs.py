#!/usr/bin/env python3
"""Rational checks for (P), the exceptional logarithm and the weight tail.

Run with Python 3, no third-party packages or input files. The algebra and the
reduction to these checks are in Appendix A of the supplement. This program
does not import weights.py or pair_boxes.py.
"""
from fractions import Fraction as F
from math import factorial


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def polynomial(coeff, x):
    return sum(F(value) * x**i for i, value in enumerate(coeff))


def positive_quadratic(c, b, a):
    """Certify c + b*x + a*x*x > 0 throughout the real line."""
    return a > 0 and 4*a*c > b*b


a0, a1, b1 = F('.34657'), F('.34658'), F('.149')
curvature = F('.95')
allowance = curvature / 4


def check_reduction():
    # sinh(z)/z <= 1/(1-z^2/6) by comparison of successive terms.
    check(max(2*a1, a1+b1) <= F('.7'), 'arguments of midpoint inequality')
    check((1-F('.35')**2/6)**2 > curvature, 'midpoint curvature')
    rho = F('.72')
    check((a0+b1)/(2*a0) < rho, 'p/(a+r) and q/(a+t)')
    # (a+r)/(a+t) and its inverse sum to at most 5/2.
    cost = F('.1425')
    rhs_ratio = rho**2 * (F('4.5')/curvature + F('2.5')/cost)
    check(rhs_ratio < 16, 'weighted Cauchy inequality')
    check((allowance-cost)/2 == F('.0475'), 'retained midpoint saving')
    print('PASS midpoint and Cauchy constants, coefficient bound', rhs_ratio, '< 16')


def check_boundary():
    # In the only remaining case x > .08 and
    # D1^2 + D2^2 < [.149(.48 - .52t) - .03857]/.2375, with t=y/x.
    constant = a0 - F('.308')
    check(constant == F('.03857') and constant > F('.48')*F('.08'), 'x bound')
    check(allowance == F('.2375'), 'boundary saving')
    check((b1*F('.48')-constant)/allowance < F('.14'), 'affine intercept')
    check(b1*F('.52')/allowance > F('.32'), 'affine slope')
    tmax = F('.14')/F('.32')
    check(tmax == F(7, 16) and 1+4*tmax**2 < 2, 'Cauchy multiplier')
    # Positivity of (1-2t)^2 - 2(.14-.32t).
    check(positive_quadratic(1-2*F('.14'), -4+2*F('.32'), 4), 'p >= 2q')
    ymax = F('.066')
    check(b1*tmax < ymax and F('.14') < F('.375')**2, 'y and |D2| bounds')
    check(2*ymax/(1-F('.375')) < F('.22'), 'q bound')
    check(2-3*F('.22') == F('1.34'), 'exp(-q)+exp(-2q)')
    check(a0-ymax > F('.28') and F('.28')-F('.28')**2/2 > F('.24'), 'exp(y-a)')
    check(F('1.34')*F('.24') > F('.32'), 'argument of the logarithm')
    gap = F('.64')/F('2.32') - (F('.308')-F('.52')*F('.08'))
    check(gap > 0, 'log(1+.32) lower bound')
    print('PASS boundary vertex and its reflection, second-case margin >', gap)


def check_central():
    # Polynomial identities are certified at degree+1 different integers.
    # These are identity tests, not samples of an inequality.
    V = F('.347')
    A = a0/2-a0**2/8-F('.154')
    B = lambda t: F('.02')*t-a0/4
    C = lambda t: (t*t+2*t)/8
    penalty = F('.0475')
    check(b1 < a0 and a1 < V, 'central domain')
    cutoff, center = F('.38'), F('.36')
    check(B(cutoff)+2*C(cutoff)*V == -F('.0005858'), 'endpoint derivative')
    Q = tuple(map(F, ('.0000204821548', '-.000824534514', '.1950616466875',
                      '.08881812', '.015051125')))
    R = tuple(map(F, ('.000036756571291471', '.0038958925469318',
                      '-.026689802753335', '.0499460861095', '.02548557719375')))
    for i in range(5):
        t = F(i)
        constant = A*(1+t)**2+penalty*(1-t)**2
        q = constant+(B(t)*V+C(t)*V**2)*(1+t)**2
        r = 4*C(t)*constant-B(t)**2*(1+t)**2
        check(q == polynomial(Q, t-center), ('endpoint quartic identity', t))
        check(r == polynomial(R, t-cutoff), ('discriminant identity', t))
    check(Q[0] > F('.00002') and abs(Q[1]) < F('.000825'), 'endpoint low terms')
    check(Q[4] > 0 and Q[3] > 0 and Q[2]-center*Q[3] > F('.16'), 'endpoint high terms')
    check(positive_quadratic(F('.00002'), -F('.000825'), F('.16')), 'endpoint sign')
    check(R[0] > 0 and R[4] > 0 and R[1] > F('.00389') and
          R[2] > -F('.0267') and R[3] > F('.0499'), 'discriminant coefficients')
    check(positive_quadratic(F('.00389'), -F('.0267'), F('.0499')), 'discriminant sign')
    print('PASS central vertex, two quartic identities and two positive quadratics')


def check_exceptional():
    coeff = tuple(map(F, ('.0403125', '.106875', '3.88875', '1.7125')))
    check(F('.75')*curvature == F('.7125'), 'exceptional multiplier')
    for i in range(4):
        t = F(i)
        value = F('.7125')*(1-t)**2*(2+t)-(F('.68')-t)*(1+t)**2
        check(value == polynomial(coeff, t-F('.5')), ('exceptional cubic identity', t))
    check(coeff[0] > F('.04') and abs(coeff[1]) < F('.107') and
          coeff[3] > 0 and coeff[2]-coeff[3]/2 > 3, 'exceptional coefficients')
    check(positive_quadratic(F('.04'), -F('.107'), 3), 'exceptional cubic sign')
    print('PASS exceptional logarithm, cubic identity and positive quadratic')


# Only the 80 prescribed weights and C are copied from the input data.
HEAD = (
    346573763567, 147976477225, 93848585808, 61834754689, 46918273217,
    34444496561, 27199135830, 21917554906, 18075513672, 15132377349,
    12898086432, 11098162871, 9730119919, 8652963697, 7704002280,
    6895709103, 6233181285, 5640659320, 5117537793, 4686705829,
    4295364718, 3944962517, 3649013981, 3377650161, 3131021836,
    2917223950, 2722360405, 2543281583, 2378683757, 2234063239,
    2100612253, 1976966456, 1866849344, 1764823095, 1669658849,
    1580887834, 1498017177, 1420599151, 1348990715, 1283970159,
    1222716344, 1165167172, 1111048946, 1060126510, 1012180608,
    967008542, 925737997, 887753252, 852116395, 818273544,
    786151864, 756626222, 728465427, 701648907, 676098426,
    651744812, 628522617, 606370328, 585230059, 565620002,
    547280930, 529772737, 513197102, 497509616, 482423861,
    467929371, 453998111, 440604633, 427724649, 420683441,
    420683441, 420683441, 420683441, 420683441, 420683441,
    420683441, 420683441, 420683441, 420683441, 420683441,
)
C = F(2053218185735, 10**12)


def exp_bounds(x):
    """Enclose exp(x) by degree-18 Taylor on [0,1], then square four times.

    Rounding x/16 outwards to multiples of 10^-20 is only for speed.
    Successive terms of the omitted tail have ratio at most z/20.
    """
    check(0 <= x <= 16, 'argument of exp')
    unit = 10**20
    floor_arg = F((x*unit)//16, unit)
    ceil_arg = F(-((-x*unit)//16), unit)
    check(0 <= floor_arg <= x/16 <= ceil_arg <= 1, 'rational enclosure')
    def partial(z):
        return sum(z**k/factorial(k) for k in range(19))
    lower = partial(floor_arg)
    upper = partial(ceil_arg)+ceil_arg**19/factorial(19)/(1-ceil_arg/20)
    return lower**16, upper**16


def check_tail():
    check(len(HEAD) == 80 and C >= 2+F(4, 80*83), 'tail constant')
    h = [F(0)]+[F(j, 10**12) for j in HEAD]
    h += [C/(d*(d-1)) for d in range(81, 513)]
    check(all(h[i] >= h[i+1] > 0 for i in range(1, 512)), 'monotone positive weights')
    a,b,c = h[1:4]
    D0 = F('.146')
    check(a0 <= a <= a1 and F('.147') <= b <= b1 and c >= F('.093'), 'head bounds')
    check(exp_bounds(2*a)[0] > 2, '2a > log 2')
    check(exp_bounds(a)[1] < F(3,2) and exp_bounds(F('.15'))[1] < F(19,15), '3h saving')
    delta = [F(0)]*513
    delta[4] = F('.061')
    for i in range(5, 80):
        delta[i] = (h[i-1]-delta[i-1])/2
    check(all(0 <= delta[j] < h[j] for j in range(1, 513)), 'increment range')
    T = [F(0)]
    for d in range(1, 513):
        T.append(T[-1]+(d+1)*h[d]+delta[d])

    def sigma_above(d, threshold):
        # sigma_d > threshold iff e^(T_d-threshold) (1-e^(-2h_d)) > 1.
        lower, _ = exp_bounds(T[d]-threshold)
        e, _ = exp_bounds(2*h[d])
        check(lower*(e-1) > e, ('sigma lower endpoint', d, threshold))

    def sigma_below(d, threshold):
        _, upper = exp_bounds(T[d]-threshold)
        _, e = exp_bounds(2*h[d])
        check(upper*(e-1) < e, ('sigma upper endpoint', d, threshold))

    sigma_above(1, F(0))
    for d in range(2, 82):
        sigma_above(d, -b-min(D0, F('.154')-F('.52')*h[d]))
    print('PASS B1 through degree 81, including the head-to-tail transition')
    for d, lo, hi in [(81, '.04000418356', '.04000418357'),
                      (512, '.16000609267', '.16000609268')]:
        sigma_above(d, F(lo))
        sigma_below(d, F(hi))
        print('PASS', lo, '< sigma_'+str(d), '<', hi)
    check(a+F('.15')-b-2*D0 > 0, 'l > d comparison')
    check(b+F('.04') > D0, 'ordinary long tail')
    check(exp_bounds(a+b+F('.04')+F('.16'))[0] > 2, 'exceptional long tail')
    S = sum(h[:81])+C/80
    check(S == F(3173263541407, 3200000000000), 'sum of weights')
    check(exp_bounds(S)[1] < F('2.696'), 'base')
    print('PASS tail comparison constants, W(infinity) =', S, 'and exp(W(infinity)) < 2.696')


if __name__ == '__main__':
    check_reduction()
    check_boundary()
    check_central()
    check_exceptional()
    check_tail()
