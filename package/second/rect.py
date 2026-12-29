"""Second program: inequalities for the additional modes of rectangular cells.
Rigid thresholds: characteristic-root determinant of exact.py, interval Newton
and Taylor/Lagrange pieces in tau. Slip: exact formula. Tie: primitive
equations in vertical Fourier exponentials, one 5x5 solve per harmonic.
Usage: rect.py [all|controls]"""
import sys, time, resource
from exact import *
from certify import Q, strictly, real, tau_guess, BOUNDS
from flint import acb_mat, arb_mat

def gt(a, b, name):
    a = arb(a)
    need(a.is_finite() and bool(a > b), "%s: %s > %s not proved" % (name, a.str(9), arb(b).str(9)))

SH = (1, 3, 7, 9)

def displayed_det(N, R, tau=100, k0=5):
    """determinant of (W,theta,W'',Y')(1/2) -> (W',Y,W,theta)(1), z units."""
    k = arb(k0)*arb(N).sqrt()/2
    ctx.cap = 1
    sig = arb(R).sqrt()
    H = hom_modes(S(arb(tau)), S(k), S(arb(R)), S(sig))
    c = lambda s: cf(s, 0)
    A, B = [], []
    for m, X, Y, W, h in H:
        C, s = c(ch(m)), c(sh(m)); m, X, Y, W, h = map(c, (m, X, Y, W, h)); th = h/sig
        A.append([W, th, m*m*W, m*Y])
        B.append([m*W*s, Y*s, W*C, th*C])
    return real((acb_mat(B).det()/acb_mat(A).det()))

def scan_guess(N, tau, k0=5.0, lo=1000, hi=10000):
    """floating bisection for a start value; proves nothing."""
    f = lambda R: float(displayed_det(N, R, tau, k0).mid())
    grid = [lo+(hi-lo)*i/90 for i in range(91)]
    v = [f(r) for r in grid]
    for i in range(90):
        if v[i]*v[i+1] < 0:
            a, b, fa = grid[i], grid[i+1], v[i]
            for _ in range(30):
                m = (a+b)/2; fm = f(m)
                if fm*fa > 0: a = m
                else: b = m
            return (a+b)/2
    raise Fail("no sign change N=%d" % N)

def thr(N, tau, k0, guess, order, rad):
    """range of R_N over |tau'-tau|<=rad."""
    kn = k0*arb(N).sqrt()/2 if N != 4 else k0
    ctx.cap = order
    p = R_series(S([tau, 1]), S(kn), guess)
    ctx.cap = order+1
    b = R_series(S([tau+arb(0, 1)*rad, 1]), S(kn), guess)
    h = arb(0, 1)*rad; v = real(cf(p, 0)); q = arb(1)
    for j in range(1, order+1):
        q = q*h; v = v+real(cf(p if j < order else b, j))*q
    gt(arb(10000), v, "first-root bound")       # below 10500 a root is the first one
    return v

def gap(N, t, rad, g, h, depth=0):
    """list of (range of R_N-R_4, range of R_N) covering |tau-t|<=rad."""
    try:
        r4 = thr(4, t, arb(5), tau_guess(t), 2, rad)
        r = thr(N, t, arb(5), g[N], 2, rad)
        gt(r-r4, h, "R_%d-R_4 at tau=%s" % (N, t.str(8)))
        g[N] = float(r.mid())
        return [(r-r4, r)]
    except (Fail, ValueError, ZeroDivisionError) as e:
        if depth >= 6: raise Fail(str(e))
    return gap(N, t-rad/2, rad/2, g, h, depth+1)+gap(N, t+rad/2, rad/2, g, h, depth+1)

def rigid_strip(hs=None, pieces=1000, lo=95, hi=105):
    hs = hs or {1: 2100, 3: 14, 7: 950, 9: 2100}
    setup(160, 2)
    rad = Q(hi-lo, 2*pieces)
    g = {N: scan_guess(N, lo) for N in SH}
    setup(160, 2)
    low, rg = {}, {}
    for N in SH:
        n = 0
        for i in range(pieces):
            for d, r in gap(N, arb(lo)+(2*i+1)*rad, rad, g, hs[N]):
                n += 1
                low[N] = d.lower() if N not in low or bool(d.lower() < low[N]) else low[N]
                rg[N] = r if N not in rg else rg[N].union(r)
        rigid_strip.leaves[N] = n
    return low, rg
rigid_strip.leaves = {}

def rigid_minimum(bd=None):
    bd = bd or {1: 8100, 3: 4860, 7: 5500, 9: 6600}
    setup(300, 2)
    I = Q(478484, 100000).union(Q(478485, 100000)); out = {}
    for N in SH:
        gs = scan_guess(N, 100, 4.784847)
        setup(300, 2)
        R = find_R(acb(100), acb(I*arb(N).sqrt()/2), gs).real
        gt(R, bd[N], "minimum shell"); gt(arb(9000), R, "minimum shell upper"); out[N] = R
    return out

pi2 = lambda: arb.pi()**2
def F(s, t): return ((s+pi2())**3+t*t*pi2())/s
def dF(s, t): return 3*(s+pi2())**2/s-F(s, t)/s
def tau_cross():
    s = Q(175, 4)
    return ((25*(s+pi2())**3-s*(25+pi2())**3)/((s-25)*pi2())).sqrt()

def slip():
    setup(200, 2)
    out = {}
    for N, m in ((1, 9600), (3, 740), (9, 1020)):       # affine in tau^2: test both ends
        d = [F(Q(25*N, 4), arb(t))-F(arb(25), arb(t)) for t in (95, 105)]
        for v in d: gt(v, m, "slip shell %d" % N)
        out[N] = d
    s = Q(175, 4); G = lambda t: F(s, t)-F(arb(25), t)
    gt(1/arb(25), 1/s, "G decreasing in tau^2")
    tx = tau_cross()
    strictly(tx, Q(10393612930, 10**8), Q(10393612931, 10**8), "tau_x")
    gt(G(Q(207, 2)), 15, "G(103.5)"); gt(-2, G(arb(104)), "G(104)"); strictly(G(arb(105)), -38, -37, "G(105)")
    strictly(F(s, tx)-F(arb(25), tx), Q(-1, 10**40), Q(1, 10**40), "tie")
    r = dF(s, tx)/dF(arb(25), tx)
    strictly(r, Q(-66, 100), 0, "U7/U4")
    gt(1+r*Q(2, 100), Q(9868, 10000), "d_Z")
    gt(1+r*Q(2, 100)-Q(93, 100)*Q(105, 100), Q(1, 100), "growth bracket")
    return out, tx, r, [G(Q(207, 2)), G(arb(104)), G(arb(105))]

# ---- slip cubic coefficients from primitive equations ------------------
class Tri:
    """horizontal wave q (pair of arb), fields[f][n] coefficient of exp(i pi n z),
    f=0..3 for u,v,w,theta (unscaled)."""
    def __init__(self, q, f): self.q, self.f = q, f
    def conj(self): return Tri((-self.q[0], -self.q[1]), [{-n: c.conjugate() for n, c in g.items()} for g in self.f])

def linmat(q, n, tau, R):
    i = acb(0, 1); d = i*arb.pi()*n; L = d*d-q[0]*q[0]-q[1]*q[1]
    return acb_mat([[L, tau, 0, 0, -i*q[0]], [-tau, L, 0, 0, -i*q[1]], [0, 0, L, R, -d],
                    [0, 0, 1, L, 0], [i*q[0], i*q[1], d, 0, 0]])

def prim(q, tau, R):
    """neutral mode with w=sin(pi z)."""
    A = linmat(q, 1, tau, R)
    # solve rows u,v,continuity for (u,v,p) with the n=1 coefficient of sin
    w = acb(0, Q(-1, 2)); L = A[3, 3]
    x = acb_mat([[A[0, 0], A[0, 1], A[0, 4]], [A[1, 0], A[1, 1], A[1, 4]], [A[4, 0], A[4, 1], 0]]).solve(
        acb_mat([[0], [0], [-A[4, 2]*w]]))
    th = -w/L
    res = A[2, 2]*w+R*th+A[2, 4]*x[2, 0]
    need(res.contains(0) and res.abs_upper() < Q(1, 10**30), "not neutral")
    u, v = x[0, 0], x[1, 0]                               # even extension; w,theta odd
    return Tri(q, [{1: u, -1: u}, {1: v, -1: v}, {1: w, -1: -w}, {1: th, -1: -th}])

def advect(a, b):
    """-(a.grad) b, split fields, no mass."""
    out = [{} for _ in range(4)]; i = acb(0, 1); pi = arb.pi()
    for f in range(4):
        for na in (set(a.f[0]) | set(a.f[1]) | set(a.f[2])):
            z = acb(0); ua, va, wa = (a.f[j].get(na, z) for j in range(3))
            for nb, cb in b.f[f].items():
                v = -(i*(ua*b.q[0]+va*b.q[1])+wa*i*pi*nb)*cb
                out[f][na+nb] = out[f].get(na+nb, z)+v
    return out

def respond(q, F4, tau, R, zero):
    """two responses: to thermal forcing and to velocity forcing."""
    r = []
    for part in (0, 1):
        f = [{} for _ in range(4)]
        for n in set().union(*[set(g) for g in F4]):
            z = acb(0)
            b = [F4[j].get(n, z) if (j < 3) == bool(part) else z for j in range(4)]
            if zero:
                # horizontal forcing cancels, vertical forcing is pressure
                if part:
                    need(b[0].contains(0) and b[1].contains(0), "mean momentum"); continue
                if n == 0:
                    need(b[3].contains(0), "mean heat constant"); continue
                f[3][n] = b[3]/(arb.pi()*n)**2; continue
            A = linmat(q, n, tau, R)
            x = A.solve(acb_mat([[-b[0]], [-b[1]], [-b[2]], [-b[3]], [0]]))
            for j in range(4): f[j][n] = x[j, 0]
        r.append(Tri(q, f))
    return r

def pairc(T, F4, R, vel):
    """integral over the layer; the integrand is even in z so it is the n=0 mode."""
    t = acb(0)
    for j in ((0, 1, 2) if vel else (3,)):
        for n, c in F4[j].items():
            t += T.f[j].get(n, acb(0)).conjugate()*c*(1 if vel else R)
    return t

def cubic_slip(tests, a, tau, R):
    """coefficients in x of the inhibition of wave a: tests=[(p,q,j)] unordered pairs."""
    # left null vector: reversed rotation
    T = prim(a.q, -tau, R)
    tot = [acb(0)]*3
    for p, q, j in tests:
        s = (p.q[0]+q.q[0], p.q[1]+q.q[1])
        same = p is q
        f = advect(p, q)
        if not same:
            g = advect(q, p)
            f = [{n: f[c].get(n, acb(0))+g[c].get(n, acb(0)) for n in set(f[c]) | set(g[c])} for c in range(4)]
        zero = s[0].contains(0) and s[1].contains(0)
        for part, V in enumerate(respond(s, f, tau, R, zero)):
            o1, o2 = advect(V, j), advect(j, V)
            for o in (o1, o2):
                tot[part] -= pairc(T, o, R, False); tot[part+1] -= pairc(T, o, R, True)
    m0, m1 = pairc(T, a.f, R, False), pairc(T, a.f, R, True)
    return [real(v) for v in tot], real(m0), real(m1)

def bern(c, a, b):
    """controls on [a,b] of c0+c1 x+c2 x^2."""
    return [c[0]+c[1]*a+c[2]*a*a, c[0]+c[1]*(a+b)/2+c[2]*a*b, c[0]+c[1]*b+c[2]*b*b]

def tie(bound=Q(93, 100)):
    setup(256, 1)
    t = tau_cross(); R = F(arb(25), t)
    a, f = Q(5, 2), 5*arb(3).sqrt()/2
    B = prim((-a, f), t, R); mB = B.conj()
    Z = prim((2*a, -f), t, R)
    g, m0b, m1b = cubic_slip([(B, mB, B), (B, B, mB)], B, t, R)
    gz, m0, m1 = cubic_slip([(B, mB, Z), (Z, B, mB), (Z, mB, B)], Z, t, R)
    x0, x1 = Q(1, 50), Q(1, 5)
    DZ, DB = Q(175, 4)+pi2(), 25+pi2()
    G, GZ = bern(g, x0, x1), bern(gz, x0, x1)
    MZ = [m0+m1*x0, m0+m1*x1]
    for v in MZ: gt(v, 1, "M_Z")
    for p, q in zip(G, GZ):
        gt(p, 1, "g"); gt(q, 0, "g_ZB"); gt(bound*DB*p, DZ*q, "D_Z g_ZB < .93 D_B g")
    return MZ, G, GZ, [DZ*q/(DB*p) for p, q in zip(G, GZ)]

def regular_slip_check(drop=False):
    """same primitive routine at tau=100,k=5 against exact.py (all 3 numerators)."""
    setup(256, 1)
    t = arb(100); R = F(arb(25), t); h, q3 = Q(5, 2), 5*arb(3).sqrt()/2
    A, B, C = prim((arb(5), arb(0)), t, R), prim((-h, q3), t, R), prim((-h, -q3), t, R)
    r = evaluate(S(t), S(5), 'slip')
    g = cubic_slip([(A, A.conj(), A), (A, A, A.conj())], A, t, R)[0]
    d = arb(0)
    for w, L in (('gB', B), ('gC', C), ('g', None)):
        v = g if L is None else cubic_slip([(L, L.conj(), A), (A, L, L.conj())]+([] if drop else [(A, L.conj(), L)]), A, t, R)[0]
        for i in range(3):
            e = abs(v[i]-real(cf(r[w][i], 0))); gt(Q(1, 10**30), e, "two slip formulations"); d = d.max(e.upper())
    return d

def arithmetic():
    from fractions import Fraction as Fr
    setup(200, 1)
    gt(108*pi2()**2, 10500, "second root"); gt((arb(125)/2+pi2())**2, 4950, "N>=10")
    m = 27*pi2()**2/4
    gt(m, 657, "27pi^4/4"); gt(m, 4*Q(6061, 40), "oscillation criterion"); gt(Q(151526, 1000), Q(6061, 40), "151.525")
    lo, hi = Fr(95, 100), Fr(105, 100)
    ok = lambda c, n: need(c, n)
    ok(lo-Fr(85, 100)*hi == Fr(575, 10**4), "e min"); ok(hi-Fr(6, 10)*lo == Fr(48, 100), "e max")
    ok(Fr(19, 10)*lo-hi == Fr(755, 1000), "s min")
    ok(lo*(Fr(19, 10)+Fr(9, 10))-Fr(5, 2)*hi > Fr(34, 1000), "s-3e/2 rigid")
    # c+1.5b with b>.1, c>2.25, b+c>2.8 : infimum 2.8+b/2 at b=.1
    ok(lo*Fr(285, 100)-Fr(5, 2)*hi > Fr(82, 1000), "s-3e/2 slip")
    ok(1/hi-Fr(85, 100)/lo > Fr(57, 1000) and Fr(19, 10)/hi-1/lo > Fr(75, 100), "drift")
    ok(1/(1+Fr(2, 3)+Fr(4, 9)) == Fr(9, 19) and 1/(1+Fr(3, 2)+Fr(9, 4)) == Fr(4, 19), "weights")
    w = Fr(5, 19)*(Fr(8, 100)*Fr(3, 10**4)-Fr(2, 10**9)); ok(w > Fr(63, 10**7) and Fr(63, 10**7) > Fr(44, 10**7), "width")
    f = 5*(Fr(8, 100)-Fr(7, 10**6))/(19*(Fr(105, 100)+Fr(4, 10**6))); ok(f > Fr(2, 100), "relative width")
    br = [Fr(3, 4)*(1-a)+(1-d) for a in (lo, Fr(96, 100)) for d in (Fr(104, 100), hi)]
    ok(min(br) == -Fr(2, 100) and max(br) == -Fr(25, 10**4), "tie bracket")
    sh = {}
    for a in range(-4, 5):
        for b in range(-3, 4):
            n = a*a+3*b*b
            if 0 < n <= 12: sh.setdefault((n, (a+b) % 2), []).append((a, b))
    ok({k: len(v) for k, v in sh.items()} == {(1, 1): 2, (3, 1): 2, (4, 0): 6, (7, 1): 4, (9, 1): 2, (12, 0): 6}, "shells")
    return float(w), float(f)

def example():
    from certify import example_ratio
    setup(300, 1)
    v, g, b, c, K = example_ratio()
    d = [Q(955, 1000), Q(1045, 1000), Q(1045, 1000)]
    p = [(c*d[i]-d[i-1])/(d[i-1]-b*d[(i+1) % 3]) for i in range(3)]
    V = [(p[i-2]*p[i-1]*d[i]+p[i-2]*d[i-1]+d[i-2])/(p[i-2]*p[i-1]+p[i-2]+1) for i in range(3)]
    for t in p: gt(t, Q(3, 2), "p")
    for t, w in zip(V, (97857732, 102568878, 104150145)): gt(Q(1, 10**8), abs(t-Q(w, 10**8)), "V")
    gt(V[1], V[0], "order"); gt(V[2], V[1], "order")
    fr, w = (V[2]-V[0])/V[2], K*(V[2]-V[0])
    strictly(fr, Q(6041674, 10**8), Q(6041675, 10**8), "fraction"); strictly(w, Q(231099, 10**10), Q(231100, 10**10), "width")
    return p, V, fr, w

def main():
    print("arithmetic: width/mu > %.6g, relative > %.6g" % arithmetic())
    p, V, fr, w = example()
    print("example p", [t.str(12) for t in p], "V", [t.str(14) for t in V]); print("  fraction", fr.str(15), "width/mu", w.str(15))
    out, tx, r, G = slip()
    for N, d in out.items(): print("slip R_%d-R_4 at tau=95,105:" % N, [v.str(12) for v in d])
    print("tau_x =", tx.str(25), " U7/U4 =", r.str(12), "\nG(103.5),G(104),G(105) =", [v.str(12) for v in G])
    print("two slip formulations differ by <", regular_slip_check().str(3))
    MZ, g, gz, rat = tie()
    print("tie M_Z at x=.02,.2:", [v.str(12) for v in MZ], "\n  g controls", [v.str(12) for v in g], "\n  D_Z g_ZB/(D_B g) controls", [v.str(12) for v in rat])
    setup(256, 1)
    for N in SH: print("N=%d D(4750)=%s D(9000)=%s" % (N, displayed_det(N, 4750).str(8), displayed_det(N, 9000).str(8)))
    setup(300, 2)
    print("R_N(100), k=5:", {N: find_R(acb(100), acb(5*arb(N).sqrt()/2), scan_guess(N, 100)).real.str(15) for N in SH})
    for N, v in rigid_minimum().items(): print("minimum, N=%d: R =" % N, v.str(12))
    low, rg = rigid_strip()
    for N in SH: print("strip N=%d: inf(R_N-R_4) >= %s, R_N in [%s, %s]" % (N, low[N].str(10, radius=False), rg[N].lower().str(9, radius=False), rg[N].upper().str(9, radius=False)))
    print("leaves per shell", rigid_strip.leaves)
    print("rectangle inequalities: ALL TESTS PASSED")

def controls():
    def rej(n, f):
        try: f()
        except (Fail, ValueError, ZeroDivisionError) as e: print("REJECTED ", n, "|", str(e)[:100]); return
        raise Fail("damage control accepted: "+n)
    tie(); print("ACCEPTED  undamaged tie")
    rej("tie bound .93 lowered to .929", lambda: tie(bound=Q(929, 1000)))
    rej("(A,-L|L) dropped in the comparison of slip formulations", lambda: regular_slip_check(True))
    rej("strip gap h_3 raised from 14 to 40", lambda: rigid_strip({1: 2100, 3: 40, 7: 950, 9: 2100}))
    rej("minimum bound N=3 raised to 4900", lambda: rigid_minimum({1: 8100, 3: 4900, 7: 5500, 9: 6600}))
    def wrongshell():
        setup(160, 2); gt(thr(4, arb(100), arb(5), 4728, 2, Q(1, 100))-thr(4, arb(100), arb(5), 4728, 2, Q(1, 100)), 14, "even shell in place of N=3")
    rej("even shell used as an odd one", wrongshell)
    def nn():
        setup(256, 1); t = tau_cross(); prim((arb(5), arb(0)), t, F(arb(25), t)+Q(1, 10**6))
    rej("tie primary at non-neutral R", nn)
    print("controls: ALL REJECTED")

if __name__ == "__main__":
    t0 = time.time()
    print("python", sys.version.split()[0], "python-flint", flint.__version__, "FLINT", flint.__FLINT_VERSION__)
    try: {'all': main, 'controls': controls}[sys.argv[1]]()
    except Fail as e: print("FAILED:", e); sys.exit(1)
    print("wall %.1f s, peak RSS %.0f MB" % (time.time()-t0, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20))
