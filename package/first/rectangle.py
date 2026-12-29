"""Thresholds of the additional Fourier modes of the rectangular cell, and the
elementary numerical inequalities used in the text."""
from itertools import product
import sys
import flint
from flint import arb as F, arb_mat, ctx

ctx.threads = 1
ctx.prec = 256
pi2 = F.pi()**2
shells = (1, 3, 7, 9)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def rejected(label, trial):
    try:
        trial()
    except ArithmeticError as err:
        if err.args != (label,):
            raise
        print("REJECTED", label)
        return
    raise ArithmeticError("accepted negative control " + label)


def enumerate_modes(nmax=12):
    odd = {}
    even = {}
    for m, n in product(range(-nmax, nmax+1), repeat=2):
        N = m*m + 3*n*n
        if 0 < N <= nmax:
            d = odd if (m+n) % 2 else even
            d[N] = d.get(N, 0)+1
    return odd, even


def shell_test(claim):
    odd, even = enumerate_modes()
    require(odd == claim and even == {4: 6, 12: 6}, 'shell list')
    require(tuple(sorted(odd)) == shells, 'low odd shells')
    print("squared lengths in units k*^2/4 and multiplicities up to 12", odd, even)


def wall(k, R, tau):
    # z derivatives, state W, W', W'', W''', Y, Y', theta, theta'.
    # W''' = k^2 W' - k*tau*Y + k^2*p. Eliminate p before exponentiation.
    s = k*k
    M = arb_mat(8, 8)
    for i in (0, 1, 2, 4, 6):
        M[i, i+1] = 1
    M[3, 0], M[3, 2], M[3, 5], M[3, 6] = -s*s, 2*s, -k*tau, R*s
    M[5, 4], M[5, 1] = s, tau/k
    M[7, 6], M[7, 0] = s, -1
    E = (M/2).exp()
    # Row W' in lieu of X and column W'' in lieu of X' cancel exactly.
    return arb_mat([[E[i, j] for j in (0, 6, 2, 5)] for i in (1, 4, 0, 6)]).det()


def bracket(k, t, lo, hi, label):
    require(0 <= lo and lo < hi and hi <= 10000, 'bracket domain')
    left, right = wall(k, lo, t), wall(k, hi, t)
    require(left > 0 and right < 0, label)
    return left, right


def rounding(value, reported, unit):
    require(abs(value - F(reported)) < F(unit)/2, "rounded determinant")


def rigid():
    print("rigid k*=5, tau=100, columns N, D(4750), D(9000)")
    tab = {1: ('2.962', '.001', '-1.315', '.001'),
           3: ('.3127', '.0001', '-33.52', '.01'),
           7: ('133.44', '.01', '-372.89', '.01'),
           9: ('942.84', '.01', '-652.83', '.01')}
    k = {N: F(5)*F(N).sqrt()/2 for N in (*shells, 4)}
    for N in shells:
        a, b, c, d = tab[N]
        u, v = bracket(k[N], 100, 4750, 9000, "signs at 4750 and 9000")
        rounding(u, a, b)
        rounding(v, c, d)
        print(N, u.str(15), v.str(15))
    bracket(k[4], 100, 4728, 4729, 'central threshold')
    # Simultaneous separation on 100 closed strips by monotonicity in tau.
    # Integer upper bracket for the primary at the right endpoint, and
    # strictly higher lower bracket for EVERY odd shell at the left endpoint.
    bounds = {1: 2100, 3: 14, 7: 950, 9: 2100}
    for j in range(100):
        left, right = F(950+j)/10, F(951+j)/10
        lo, hi = 4512, 4945
        bracket(k[4], right, lo, hi, "strip primary")
        while hi-lo > 1:
            mid = (lo+hi)//2
            v = wall(k[4], mid, right)
            if v < 0:
                hi = mid
            elif v > 0:
                lo = mid
            else:
                raise ArithmeticError("indeterminate primary sign")
        bracket(k[4], right, lo, hi, "strip upper")
        for N in shells:
            bracket(k[N], left, hi+bounds[N], 9000, "strip odd lower")
        if j in (0, 49, 99):
            print("sample strip", j, "primary at right between", lo, hi)
    print("PASS all 100 rigid strips, strict lower bounds on R_N - R_4", bounds)
    # The local minimum found by minimum.py lies in this ball.
    K = F('4.78484688082847288608238572317140726575821541489517809147759744',
          '2e-56')
    for N, lo in zip(shells, (8100, 4860, 5500, 6600), strict=True):
        a, b = bracket(K*F(N).sqrt()/2, 100, lo, 9000, "minimum shell")
        print("minimum", N, (lo, 9000), a.str(9), b.str(9))
    bracket(K, 100, 4712, 4713, "minimum first")


def slip(N, t):
    s = F(25)*N/4
    return ((s+pi2)**3 + t*t*pi2)/s


def gap(N, t):
    return slip(N, t) - slip(4, t)


def slip_checks():
    for N, lo in ((1, 9600), (3, 740), (9, 1020)):
        require(all(gap(N, t) > lo for t in (95, 105)), "slip affines")
        print("slip", N, "gap >", lo)
    s = F(175)/4
    tie = ((25*(s+pi2)**3-s*(25+pi2)**3)/((s-25)*pi2)).sqrt()
    require(F("103.93612930") < tie and tie < F("103.93612931"), 'tie')
    require(gap(7, F('103.5')) > 15 and gap(7, 104) < -2, "change of order")
    require(gap(7, 105) < -37 and gap(7, 105) > -38, 'slip 105')
    print("slip 7, tie", tie.str(20))
    for t in ('95', '100', '103.5', '104', '105'):
        print("slip 7", t, gap(7, F(t)).str(14))


def oscillation(max_x):
    require(6061*max_x/8 < (27*pi2*pi2/4)/4, 'quarter margin')


def auxiliary():
    require(27*(4*pi2)**2/4 > 10500, "second root")
    require(27*pi2*pi2/4 > 657, "universal minimum")
    oscillation(F(1)/5)
    require((F('8.2')**2+pi2)**2 > 4950, 'rigid tail')
    require((F('8.6')**2+pi2)**2 > 6072, 'slip tail')
    require((F('62.5')+pi2)**2 > 4950, 'rigid 5 tail at N=10')
    require(F('.755') - F('1.5')*F('.48') - 13*F('1e-12') > F('.034'),
            'residence margin')
    require(F('.95')*F('2.85') - F('2.5')*F('1.05') - 13*F('1e-12') > F('.082'),
            'slip residence margin')
    require((F('.08')*F('.00030')-2*F('1e-9'))/5 > F('4e-6')*F('1.1'),
            'absolute width')
    require((F('.08')-F('7e-6'))/(5*(F('1.05')+F('4e-6'))) > F('.0152'),
            'relative width')
    require(5*(F('.08')*F('.00030')-2*F('1e-9'))/19 > F('6.3e-6'),
            'rectangle absolute')
    require(5*(F('.08')-F('7e-6'))/(19*(F('1.05')+F('4e-6'))) > F('.0200'),
            'rectangle relative')
    # Decay estimate and largest integration constant at eta=1 after
    # multiplying by eta^2. Smaller eta only reduces the bound.
    require((2000+F(1)/5)/9 < 223 and F(1)/446 > F('.002'), 'decay')
    rank = F(10)**6
    margin = F('.002')-7*F('1e-4')
    require(rank/F('1e-4')+F(10)**16*(1/margin+(F.pi()/margin).sqrt()) <
            F(10)**20, 'history integrals')
    require(F('1e420')*F('1e-600') + F('1e115')*(F('1e-300')+F('1e-600')) <
            F('1e-12'), 'reduced error')
    require(F('1e430')*F('1e-600') + F('1e125')*(F('1e-300')+F('1e-600')) <
            F('1e-9'), 'heat error')
    print("rectangle lower bounds on width/mu and relative width",
          (5*(F('.08')*F('.00030')-2*F('1e-9'))/19).str(10),
          (5*(F('.08')-F('7e-6'))/(19*(F('1.05')+F('4e-6')))).str(10))
    print("universal minimum", (27*pi2*pi2/4).str(15), "max Rx/8", (F(6061)/40).str(10))
    print("PASS auxiliary bounds")


def controls():
    rejected('shell list', lambda: shell_test({1: 2, 3: 2, 9: 2}))
    k = F(5)*F(3).sqrt()/2
    rejected("rounded determinant", lambda: rounding(wall(k, 4750, 100), '.3128', '.0001'))
    rejected("odd above 4800", lambda: bracket(k, 100, 4800, 9000, "odd above 4800"))
    rejected("odd gap 20 at 95", lambda: bracket(k, 95, 4519+20, 9000, "odd gap 20 at 95"))
    rejected("quarter margin", lambda: oscillation(F(1)/4))
    rejected('slip covers 105', lambda: require(gap(7, 105) > 0, 'slip covers 105'))


if __name__ == '__main__':
    print("Python, python-flint, bits, threads", sys.version.split()[0], flint.__version__, ctx.prec, ctx.threads)
    shell_test({1: 2, 3: 2, 7: 4, 9: 2})
    auxiliary()
    rigid()
    slip_checks()
    controls()
    print("PASS rectangle")
