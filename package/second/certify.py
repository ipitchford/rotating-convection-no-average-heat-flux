"""Certificate driver. Usage:
  certify.py strip|slip [PIECES] [WORKERS]   Taylor/Lagrange pieces covering 95<=tau<=105
  certify.py minimum | example | controls | arithmetic
Every test is an explicit comparison of balls; any failure gives exit status 1.
"""
import sys, time, json, resource, multiprocessing as mp
from exact import *

PREC = 160
N = 3                       # Lagrange remainder order in tau
Q = lambda a, b=1: arb(a)/arb(b)

BOUNDS = {                  # bounds of the first table of the paper, strict
 'rigid':   dict(R=(4512, 4945), Rk=(90, 211), b=(Q(60, 100), Q(85, 100)), c=(Q(190, 100), Q(230, 100)), bc=None),
 'slip':    dict(R=(5250, 6060), Rk=(-1000, -600), b=(Q(10, 100), Q(70, 100)), c=(Q(225, 100), Q(3)), bc=Q(280, 100)),
 'minimum': dict(R=(4712, 4713), Rk=None, b=(Q(60, 100), Q(85, 100)), c=(Q(190, 100), Q(230, 100)), bc=None)}

def strictly(v, lo, hi, name):
    need(v.is_finite() and bool(v > arb(lo)) and bool(v < arb(hi)), "%s=%s not in (%s,%s)" % (name, v.str(8), arb(lo).str(6), arb(hi).str(6)))

def real(z, name=""):
    need(z.imag.contains(0), "nonreal "+name)
    return z.real

def controls_x(c, X):
    """Bernstein controls on [0,X] of c0+c1 x+c2 x^2 (values)."""
    return [c[0], c[0]+c[1]*X/2, c[0]+c[1]*X+c[2]*X*X]

def quantities(val, X):
    """val: name -> real ball (g,gB,gC lists). Returns the quantities in the table."""
    g, gB, gC = [controls_x(val[n], X) for n in ('g', 'gB', 'gC')]
    out = dict(R=[val['R']], Rk=[val['Rk']], E=[val['E2'].sqrt()], P=[val['P']],
               M=[val['M0'], val['M0']+X*val['M1']], g=g)
    for v in g: need(bool(v > 0), "g control not positive")
    # with positive Bernstein controls of g, each quotient is a convex
    # combination of the quotients of controls
    out['b'] = [p/q for p, q in zip(gB, g)]
    out['c'] = [p/q for p, q in zip(gC, g)]
    out['b+c'] = [(p+s)/q for p, s, q in zip(gB, gC, g)]
    out['K'] = [2*val['P']**2/q for q in g]
    return out

def test(q, bd):
    def all_in(n, lo, hi):
        for v in q[n]: strictly(v, lo, hi, n)
    all_in('R', *bd['R'])
    if bd['Rk']: all_in('Rk', *bd['Rk'])
    all_in('E', 0, 30); all_in('P', Q(1, 100), Q(2, 100)); all_in('M', 1, 3)
    all_in('g', Q(1, 2), 2); all_in('b', *bd['b']); all_in('c', *bd['c'])
    all_in('K', Q(30, 100000), 1)
    if bd['bc'] is not None: all_in('b+c', bd['bc'], 10)

NAMES = ('R', 'E2', 'P', 'M0', 'M1', 'Rk')

def piece_values(tm, rad, bc, damage=None, dR=None, guess=4729, km=None):
    """Ranges over |tau-tm|<=rad (or |k-km|<=rad at tau=tm, if km is given):
    order-N point jet + Lagrange remainder on the ball."""
    def arg(r):
        return (S([tm+r, 1]), S(5)) if km is None else (S(tm), S([km+r, 1]))
    ctx.cap = N
    p = evaluate(*arg(arb(0)), bc, guess, damage, dR=dR)
    ctx.cap = N+1
    b = evaluate(*arg(arb(0, 1)*rad), bc, guess, damage, dR=dR)
    h = arb(0, 1)*rad
    def rng(sp, sb, nm):
        v = real(cf(sp, 0), nm)
        hp = arb(1)
        for j in range(1, N+1):
            hp = hp*h
            v = v+real(cf(sp if j < N else sb, j), nm)*hp
        return v
    val = {n: rng(p[n], b[n], n) for n in NAMES}
    for n in ('g', 'gB', 'gC'):
        val[n] = [rng(p[n][i], b[n][i], n) for i in range(3)]
    return val

def tau_guess(t):
    t = float(t.mid())-100
    return 4728.0835+42.555*t+0.0803*t*t

def cover(tm, rad, bc, depth=0):
    """list of (quantities) covering the piece, bisecting if an enclosure fails."""
    try:
        q = quantities(piece_values(tm, rad, bc, guess=tau_guess(tm)), Q(1, 5))
        test(q, BOUNDS[bc])
        return [q], depth
    except (Fail, ValueError, ZeroDivisionError) as e:
        if depth >= 4: raise Fail("piece tau=%s rad=%s: %s" % (tm.str(12), rad.str(4), e))
    a, da = cover(tm-rad/2, rad/2, bc, depth+1)
    b, db = cover(tm+rad/2, rad/2, bc, depth+1)
    return a+b, max(da, db)

def work(a):
    bc, i, n = a
    setup(PREC, N)
    rad = Q(5, n)
    try:
        qs, d = cover(Q(95)+(2*i+1)*rad, rad, bc)
    except Exception as e:
        return i, None, 0, 0, repr(e)
    h = {}
    for q in qs:
        for n_, l in q.items():
            for v in l:
                lo, hi = v.lower(), v.upper()
                if n_ not in h: h[n_] = [lo, hi]
                else: h[n_] = [lo if bool(lo < h[n_][0]) else h[n_][0], hi if bool(hi > h[n_][1]) else h[n_][1]]
    # outward decimal/double conversion
    dn = lambda x: float((x-abs(x)*arb(2)**-50).mid())
    up = lambda x: float((x+abs(x)*arb(2)**-50).mid())
    return i, {k_: (dn(v[0]), up(v[1])) for k_, v in h.items()}, len(qs), d, None

def strip(bc, pieces, workers):
    t = time.time(); hull = {}; done = 0; leaves = 0; dm = 0
    seen = bytearray(pieces)
    with mp.get_context("spawn").Pool(workers) as pool:
        for i, h, nl, d, err in pool.imap_unordered(work, [(bc, i, pieces) for i in range(pieces)], chunksize=8):
            if err is not None:
                pool.terminate(); raise Fail(err)
            need(seen[i] == 0, "duplicate piece"); seen[i] = 1
            for k_, v in h.items():
                o = hull.get(k_, v); hull[k_] = (min(o[0], v[0]), max(o[1], v[1]))
            done += 1; leaves += nl; dm = max(dm, d)
            if done % max(1, pieces//20) == 0: print("  %d/%d %.0fs" % (done, pieces, time.time()-t), flush=True)
    need(done == pieces and all(seen), "incomplete cover")
    print("%s strip 95<=tau<=105, 0<=1/Pr<=1/5, k=5: ALL TESTS PASSED" % bc)
    print("pieces %d leaves %d max bisection %d" % (pieces, leaves, dm))
    for k_, v in hull.items(): print("  %-4s in [%.9g, %.9g]" % (k_, v[0], v[1]))
    return hull

def val_const(r):
    v = {n: real(cf(r[n], 0), n) for n in NAMES}
    for n in ('g', 'gB', 'gC'): v[n] = [real(cf(r[n][i], 0), n) for i in range(3)]
    return v

def slope_det(tau, k, guess):
    """R'(k), R''(k) by implicit differentiation of the boundary determinant."""
    R = R_series(S(tau), S([k, 1]), guess)
    return real(cf(R, 0)), real(cf(R, 1)), 2*real(cf(R, 2))

def minimum():
    setup(300, 3)
    lo, hi = Q(478484, 100000), Q(478485, 100000)
    a = slope_det(arb(100), lo, 4712.04); b = slope_det(arb(100), hi, 4712.04)
    need(bool(a[1] < 0) and bool(b[1] > 0), "slope signs")
    I = lo.union(hi)
    n, c = 400, None
    for i in range(n):
        ki = lo+(hi-lo)*Q(2*i+1, 2*n)+arb(0, 1)*(hi-lo)/(2*n)
        q = slope_det(arb(100), ki, 4712.04)
        strictly(q[2], 700, 710, "R''"); strictly(q[0], 4712, 4713, "R")
        c = q if c is None else tuple(x.union(y) for x, y in zip(c, q))
    print("R'(4.78484)=%s  R'(4.78485)=%s" % (a[1].str(12), b[1].str(12)))
    print("on [4.78484,4.78485]: R=%s R''=%s" % (c[0].str(10), c[2].str(10)))
    k = I
    for _ in range(9):
        m = k.mid()
        s = slope_det(arb(100), m, 4712.04)[1]
        # first step uses the R'' hull proved above, later ones a fresh enclosure
        n = m-s/(c[2] if _ == 0 else slope_det(arb(100), k, 4712.04)[2])
        need(k.contains(n) or k.rad() < Q(1, 10**60), "interval Newton"); k = n
    R = slope_det(arb(100), k, 4712.04)[0]
    print("k_*=%s\nR_*=%s" % (k.str(45), R.str(45)))
    # all conditions of the second row of the table on the whole k interval, in 8 pieces
    n = 50; ctx.prec = 200
    out = {}
    for i in range(n):
        q = quantities(piece_values(arb(100), (hi-lo)/(2*n), 'rigid', guess=4712.04,
                                    km=lo+(hi-lo)*Q(2*i+1, 2*n)), Q(1, 5))
        test(q, BOUNDS['minimum'])
        for a_, l in q.items():
            for v in l: out[a_] = v if a_ not in out else out[a_].union(v)
    for a_, v in out.items(): print("  %-4s in [%s, %s]" % (a_, v.lower().str(9, radius=False), v.upper().str(9, radius=False)))
    ctx.cap = 1; ctx.prec = 300
    q = quantities(val_const(evaluate(S(100), S(k), 'rigid', 4712.04)), Q(1, 5))
    need(q['Rk'][0].contains(0), "Hellmann-Feynman slope at the minimum")
    print("  Hellmann-Feynman R_c'(k_*) =", q['Rk'][0].str(5))
    for a_ in ('b', 'c', 'K', 'g', 'M', 'P'): print("  at k_* controls", a_, [v.str(12) for v in q[a_]])
    print("rigid minimum: ALL TESTS PASSED")

def example_ratio(damage=None):
    r = evaluate(S(100), S(5), 'rigid', 4729, damage)
    v = val_const(r); x = Q(1, 10)
    g, gB, gC = [sum((v[n][i]*x**i for i in range(3)), arb(0)) for n in ('g', 'gB', 'gC')]
    b, c = gB/g, gC/g
    return v, g, b, c, 2*v['P']**2/g

def example(damage=None, quiet=False):
    setup(300, 1)
    pr = (lambda *a: None) if quiet else print
    v, g, b, c, K = example_ratio(damage)
    strictly(v['R'], 4728, 4729, "R")
    rat = (c-1)/(1-b)
    strictly(rat, Q(401904630, 10**8), Q(401904632, 10**8), "(c-1)/(1-b)")
    need(bool(abs(rat-Q(401904631, 10**8)) < Q(1, 10**8)), "ratio distance")
    ctx.cap = 2
    s = real(cf(R_series(S(100), S([5, 1]), 4729), 1))
    need(bool(abs(s-v['Rk']) < Q(1, 10**30)), "two formulas for R_c'")
    ctx.cap = 1
    pr("tau=100 Pr=10 k=5: R_c =", v['R'].str(35)); pr("R_c' =", s.str(30), "(determinant) ", v['Rk'].str(30), "(Hellmann-Feynman)")
    pr("P =", v['P'].str(25), " E =", v['E2'].sqrt().str(25)); pr("M =", (v['M0']+v['M1']/10).str(25))
    pr("g =", g.str(25), "\nb =", b.str(25), "\nc =", c.str(25), "\nK_H =", K.str(25)); pr("(c-1)/(1-b) =", rat.str(30))
    d = [Q(955, 1000), Q(1), Q(1045, 1000)]
    p = [(c*d[i]-d[i-1])/(d[i-1]-b*d[(i+1) % 3]) for i in range(3)]
    V = []
    for i in range(3):
        p1, p2 = p[i-1], p[i-2]
        V.append((p2*p1*d[i]+p2*d[i-1]+d[i-2])/(p2*p1+p2+1))
    pr("p =", [t.str(15) for t in p]); pr("V =", [t.str(20) for t in V])
    for t, w in zip(V, (97428826, 99215129, 103461250)): need(bool(abs(t-Q(w, 10**8)) < Q(1, 10**8)), "exit mean")
    need(bool(V[2] > V[1]) and bool(V[1] > V[0]), "order of exit means")
    fr, w = (V[2]-V[0])/V[2], K*(V[2]-V[0])
    strictly(fr, Q(5830, 10**5), Q(5831, 10**5), "fraction"); strictly(w, Q(2215, 10**8), Q(2216, 10**8), "width/mu")
    pr("relative width =", fr.str(20)); pr("width/mu =", w.str(20)); pr("central example: ALL TESTS PASSED")

def arithmetic():
    """Exact rational consequences and a priori spectral bounds."""
    from fractions import Fraction as F
    setup(200, 1)
    lo, hi = F(95, 100), F(105, 100)
    # p=(c d_i-d_-)/(d_- - b d_+) increases in b,c,d_i,d_+ and decreases in d_-
    pm = lambda b, c: (c*lo-hi)/(hi-b*lo)
    vals = {'rigid': [pm(F(6, 10), F(19, 10))],
            # along c=2.8-b the bound is a fractional linear function of b
            'slip': [pm(F(1, 10), F(27, 10)), pm(F(55, 100), F(225, 100))]}
    for n, l in vals.items():
        need(min(l) > F(3, 2), "p>3/2 "+n); print("min p_i", n, float(min(l)))
    need(lo-F(85, 100)*hi > 0 and F(19, 10)*lo-hi > 0, "rate signs")
    need(3 >= 1+F(2, 3)/(1-F(2, 3)), "time share >= 1/3")
    e = 2*F(1, 10**9)
    w = (F(8, 100)*F(30, 10**5)-e)/5
    need(w > 4*F(11, 10)/10**6, "width 4e-6*(1.1 mu)"); print("width/mu lower bound", float(w))
    need(e/F(30, 10**5) < F(7, 10**6), "7e-6")
    f = (F(8, 100)-F(7, 10**6))/(5*(F(105, 100)+F(4, 10**6)))
    need(f > F(152, 10**4), "1.52 percent"); print("relative width lower bound", float(f))
    pi2 = arb.pi()**2
    for name, k, Rmax, other in (("rigid5", Q(4999, 1000), 4945, Q(86, 10)**2), ("minimum", Q(477, 100), 4713, Q(82, 10)**2), ("slip5", Q(4999, 1000), Q(60601, 10), Q(86, 10)**2)):
        osc = (k*k+pi2)**2*5; oth = (other+pi2)**2
        need(bool(osc > Rmax) and bool(oth > Rmax), "onset "+name)
        print("onset", name, "oscillatory bound", osc.str(8), "other waves", oth.str(8))
    for k in (Q(477, 100), Q(5001, 1000)):
        need(bool((k*k+4*pi2)**3/(k*k) > 9000), "second eigenvalue")
    # k -> (k^2+4pi^2)^3/k^2 decreases for 2k^2<4pi^2 and increases afterwards:
    km = (2*pi2).sqrt(); print("inf over k of second-eigenvalue bound", ((km*km+4*pi2)**3/(km*km)).str(8))
    need(bool((km*km+4*pi2)**3/(km*km) > 9000), "second eigenvalue, all k")
    print("arithmetic: ALL TESTS PASSED")

def damage_controls():
    setup(PREC, N)
    def rej(name, f):
        try:
            f()
        except (Fail, ValueError, ZeroDivisionError) as e:
            print("REJECTED  %-52s %s" % (name, str(e)[:90])); return
        raise Fail("damage control accepted: "+name)
    X = Q(1, 5)
    def run(tm=Q(100), rad=Q(1, 2000), bc='rigid', X=X, bd=None, **kw):
        setup(PREC, N)
        test(quantities(piece_values(tm, rad, bc, guess=kw.pop('guess', tau_guess(tm)), **kw), X), bd or BOUNDS[bc])
    run(); print("ACCEPTED  undamaged piece at tau=100")
    run(tm=Q(95)); run(tm=Q(105)); print("ACCEPTED  undamaged pieces at tau=95, 105")
    run(bc='slip'); print("ACCEPTED  undamaged slip piece")
    rej("neutral R shifted by 1e-6", lambda: run(dR=Q(1, 10**6)))
    rej("tau=106 against strip bounds", lambda: run(tm=Q(106)))
    rej("rotation reversed (b and c exchange)", lambda: run(tm=Q(-100), guess=4728.08))
    rej("1/Pr allowed up to 1/2", lambda: run(X=Q(1, 2)))
    t = dict(BOUNDS['rigid']); t['b'] = (Q(60, 100), Q(80, 100))
    rej("false claim b<.80 at tau=95", lambda: run(tm=Q(95), bd=t))
    t2 = dict(BOUNDS['rigid']); t2['Rk'] = (Q(95), Q(211))
    rej("false claim R_c'>95 at tau=105", lambda: run(tm=Q(105), bd=t2))
    rej("piece too wide (radius .02) for the remainder", lambda: run(rad=Q(2, 100)))
    rej("rigid bounds applied to slip plates", lambda: run(bc='slip', bd=BOUNDS['rigid']))
    example(quiet=True); print("ACCEPTED  undamaged central example")
    rej("left null vector without reversal S in example", lambda: example('noS', True))
    rej("second-harmonic (A,A|-A) term dropped in example", lambda: example('dropAA', True))
    print("damage controls: ALL REJECTED")

if __name__ == "__main__":
    t = time.time()
    try:
        m = sys.argv[1]
        print("python", sys.version.split()[0], "python-flint", flint.__version__, "FLINT", flint.__FLINT_VERSION__)
        if m in ('strip', 'slip'):
            setup(PREC, N)
            strip('rigid' if m == 'strip' else 'slip', int(sys.argv[2]), int(sys.argv[3]))
        else:
            {'minimum': minimum, 'example': example, 'controls': damage_controls, 'arithmetic': arithmetic}[m]()
    except Fail as e:
        print("FAILED:", e); sys.exit(1)
    u = max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    print("wall %.1f s, peak RSS of largest process %.0f MB" % (time.time()-t, u/2**20))
