#!/usr/bin/env python3
"""Second one-sided rational check of the degree-weight estimates.

Run with Python 3. No imports from the other programs or external data files.
The only shared inputs are the proposed 80 numerators and the tail numerator.
In particular, the checker bounds lambda directly, without exponentiating
sums of lambdas. Failure raises an exception even under python -O.
"""
from fractions import Fraction as Q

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
C = Q(2053218185735, 10**12)


def require(condition, *details):
    if not condition:
        raise ArithmeticError(*details)


def floor_text(value, places=18):
    """Truncation downwards, used only for printing certified lower bounds."""
    require(value >= 0, value)
    digits = str(value.numerator * 10**places // value.denominator).zfill(places + 1)
    return digits[:-places] + '.' + digits[-places:]


def ceiling(n, d):
    return (n + d - 1) // d


# log(v) = 2 atanh(z), z=(v-1)/(v+1). For 1 <= v <= 2, z <= 1/3.
# Beyond z^(2N-1)/(2N-1) the sum for atanh is at most
# z^(2N+1) * 9/(8*(2N+1)). Evaluate the polynomial with positive
# coefficients using upper integer enclosures throughout.
UNIT = 1 << 112
N = 23
COEFF = tuple(ceiling(UNIT, i) for i in range(2*N - 1, 0, -2))
TAIL = ceiling(9*UNIT, 8*(2*N + 1))


def log_unit_upper(p, q):
    """Upper bound on UNIT * log(p/q), for 1 <= p/q <= 2."""
    require(q <= p <= 2*q and q > 0, 'log range', p, q)
    z = ceiling((p - q)*UNIT, p + q)
    zz = ceiling(z*z, UNIT)
    value = TAIL
    for coeff in COEFF:
        value = coeff + ceiling(zz*value, UNIT)
    return ceiling(2*z*value, UNIT)


LOG_TWO = log_unit_upper(2, 1)


def log_upper(p, q):
    """Upper bound on log(p/q) for positive integers p >= q."""
    require(p >= q > 0, 'log arguments', p, q)
    k = (p // q).bit_length() - 1
    return Q(k*LOG_TWO + log_unit_upper(p, q << k), UNIT)


def log_lower(x):
    """Lower bound from the positive series, no range reduction needed."""
    require(x >= 1, x)
    z = (x - 1) / (x + 1)
    return 2 * sum(z**i / i for i in range(1, 65, 2))


def cost_upper(t):
    """Upper bound on lambda(t) = log(1/(1-exp(-t))) for 0 < t <= 1.

    Horner evaluation of the degree-20 alternating Taylor polynomial in
    integers gives num/den >= exp(-t). The sign of the next term is negative.
    """
    require(0 < t <= 1, 'lambda range', t)
    a, b = t.numerator, t.denominator
    num = den = 1
    for j in range(20, 0, -1):
        den *= j*b
        num = den - a*num
    return log_upper(den, den - num)


def logarithm_lemma():
    # The exceptional logarithm is at most (.68 - t)/(2 + t) by log x <= x-1.
    # After clearing 400(2+t)(1+t)^2, the remaining slack is the cubic P.
    # Equality of polynomials of degree <= 3 can be verified at four points.
    for t in map(Q, range(4)):
        diff = Q('.7125')*(1-t)**2/(1+t)**2 - (Q('.68')-t)/(2+t)
        P = 400*(2+t)*(1+t)**2*diff
        y = 2*t - 1
        require(P == 685*t**3+528*t**2-999*t+298, 'cubic', t)
        require(8*P == 685*y**3+3111*y**2+171*y+129, 'shift', t)
    # For y >= -1, 685*y^3 >= -685*y^2.
    require(171**2 < 4*(3111-685)*129, 'positive quadratic')
    require(Q('.7125') == Q('.75')*Q('.95'), 'Jensen coefficient')
    print('Exceptional logarithm on [0, .68] verified by a positive quadratic.')


def check():
    require(len(HEAD) == 80, 'head length')
    h = [Q(0)] + [Q(k, 10**12) for k in HEAD]
    h.extend(C/(i*(i-1)) for i in range(81, 513))
    a, b, c = h[1:4]
    D = Q('.146')
    log2 = Q(LOG_TWO, UNIT)
    require(all(h[i] >= h[i+1] > 0 for i in range(1, 512)), 'monotonicity')
    require(C >= 2+Q(4, 80*83), 'tail constant')
    require(Q('.34657') <= a <= Q('.34658') and Q('.147') <= b <= Q('.149')
            and c >= Q('.093') and 2*a > log2, 'head constants')
    total = sum(h[1:81]) + C/80
    require(total == Q(3173263541407, 3200000000000), 'weight sum')
    low, high = 269566481001101, 269566481001102
    require(log_upper(low, 10**14) < total < log_lower(Q(high, 10**14)), 'base')
    require(Q(high, 10**14) < Q('2.695665') < Q('2.696'), 'rounded base')
    print('W(infinity) =', total)
    print('2.69566481001101 < exp(W(infinity)) < 2.69566481001102')

    delta = [Q(0)] * 513
    delta[4] = Q('.061')
    for i in range(5, 80):
        delta[i] = (h[i-1] - delta[i-1])/2
    require(all(0 <= delta[i] < h[i] for i in range(1, 513)), 'increments')
    T = [Q(0)]
    sigma = [Q(0)]   # Certified lower bounds.
    for i in range(1, 513):
        T.append(T[-1] + (i+1)*h[i] + delta[i])
        sigma.append(T[i] - cost_upper(2*h[i]))
    require(sigma[1] > 0, 'sigma_1')
    margin, where = min((sigma[i] + b + min(D, Q('.154')-Q('.52')*h[i]), i)
                        for i in range(2, 513))
    require(margin > 0, 'B1', where, margin)
    print('sigma_1 >=', floor_text(sigma[1]))
    print('B1 for degrees 2..512, least certified slack >=', floor_text(margin), 'at', where)
    require(sigma[81] > Q('.04') and sigma[512] > Q('.16'), 'tail thresholds')
    print('sigma_81 >=', floor_text(sigma[81]), 'and sigma_512 >=', floor_text(sigma[512]))

    # For d >= 81, C >= 2+4/(80*83) >= 2+4/((d-1)(d+2)).
    # Thus (d+2)h[d+1] >= 2/(d-1) > log(h[d]/h[d+1]), proving
    # sigma increases throughout the tail by |lambda'(x)| <= 1/x.
    require(a < log_lower(Q(3, 2)) and log_lower(Q(19, 15)) > Q('.15'),
            'saving from 2h to 3h')
    require(a + Q('.15') - b - 2*D > 0 and 2*a + Q('.15') - 2*D > 0,
            'l > d shortcuts')
    require(Q('.04') + b > D and Q('.04') + Q('.16') + a + b > log2,
            'large l shortcuts')
    require(a-D >= Q('.198') and a+Q('.15')-b-D >= Q('.198')
            and 2*(2*a-D) >= 2*D and b >= D, 'ordinary reserves')
    logarithm_lemma()

    # At ranks 1, 2, 3 on supports of size >= 6. Include the initial
    # rank-two case with an outgoing transfer, hence degree exactly two.
    require(2*b+sigma[2] >= b-Q('.154')+Q('.52')*b, 'outgoing rank 2')
    minimum = min(Q('.198'), b, 2*b-D, b-Q('.154')+Q('.52')*b, c)
    require(minimum >= 2*max(delta[5:]), 'small rank reserves')
    funding = [((r-l)*h[l]-delta[l]-2*delta[r], l, r)
               for r in range(5, 80) for l in range(4, r)]
    require(min(funding)[0] >= 0, 'without transfer', min(funding))
    equalities = [(l, r) for value, l, r in funding if value == 0]
    require(equalities == [(l, l+1) for l in range(4, 79)], 'tight increments')
    print('Rank funding without transfers,', len(funding), 'tests with',
          len(equalities), 'equalities at r=l+1.')

    # q=d+1-m is the smallest possible value of r=s-1 on the paying side.
    # A positive raw transfer has q >= max(3,l)+2.
    suffix = [Q(0)]*514
    for i in range(79, 0, -1):
        suffix[i] = max(suffix[i+1], delta[i])

    def transfer(m, l, d):
        q = d + 1 - m
        if l == 1 or q < max(3, l)+2:
            return Q(0)
        raw = (q - 1 - max(3, l))*h[l]
        cut = max(0, 2*suffix[q] - h[l] + delta[l]) if l >= 4 else 0
        return raw - cut

    # For q>=80 or l>=80 no cut is needed. At fixed q, r>=q only
    # increases the available surplus and 2*delta[r] <= 2*suffix[q].
    outgoing = []
    for l in range(4, 80):
        previous = Q(0)
        for q in range(l+2, max(80, l+2)+1):
            payment = transfer(2, l, q+1)
            require(payment > previous, 'transfer monotonicity', l, q)
            previous = payment
            outgoing.append(((q-l)*h[l]-delta[l]-payment-2*suffix[q], l, q))
    require(min(outgoing)[0] >= 0, 'outgoing', min(outgoing))
    print('Rank funding with positive transfers,', len(outgoing),
          'tests through the start of the linear tail.')

    # The degree d of an old person is >=2. For l=1 the partnership
    # is terminal, so check every d=2,...,m. For l>d use the savings
    # tested above. For d>=512 and 2<=l<=80 use the payment at 512,
    # omit old weights and substitute .16 for sigma_d when m=2.
    for m in (3, 2):
        tag = 'B4' if m == 3 else 'B5'
        count = 0
        worst = (Q(10000),)
        for d in range(2, 513):
            if d == 512:
                old, extra = 0, (-D if m == 3 else Q('.16'))
            else:
                old = h[d-1] + (1 if m == 3 else Q('1.68'))*h[d]
                extra = -D if m == 3 else sigma[d]
            first = 1 if d <= m else 2
            last = min(d, 80) if d == 512 or m == 3 else d
            for l in range(first, last+1):
                base = (m-1)*a + T[l] + (b if l >= 2 else 0)
                slack = base + transfer(m, l, d) + extra - cost_upper(h[l]+old)
                require(slack > 0, tag, l, d, slack)
                count += 1
                worst = min(worst, (slack, l, d))
        require(count == (37290 if m == 3 else 130385), 'count', tag, count)
        print(tag, count, 'tests, least certified slack >=', floor_text(worst[0]),
              'at (l,d) =', worst[1:])
    print('PASS')


if __name__ == '__main__':
    check()
