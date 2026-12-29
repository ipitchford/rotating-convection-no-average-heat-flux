"""Second evaluation of the rotating-convection coefficients.

Method: exact characteristic-root (finite exponential sum) solution.
With u = z-1/2 every linear profile is a finite sum of cosh(m u), sinh(m u).
  * primary: exponents l_j=sqrt(s_j), (s-k^2)^3+tau^2 s+k^2 R=0 (three roots),
    and the mode s=k^2 with zero vertical velocity (W=X=0, Y=sigma sinh ku, h=tau cosh ku);
  * secondary: undetermined coefficients at the exponents l_i +- l_j plus the
    four homogeneous exponents of the resulting wavenumber;
  * all integrals are the entire function I(m)=sinh(m/2)/(m/2).
No discretisation or quadrature is used. All numbers are acb balls, carried as
truncated power series in one real parameter (tau or k).
"""
import math
import flint
from flint import arb, acb, acb_series, ctx

class Fail(Exception):
    pass

def need(ok, msg):
    if not ok:
        raise Fail(msg)

def S(c):                       # constant or list of Taylor coefficients
    return acb_series(c if isinstance(c, list) else [c], ctx.cap)

def cf(s, n):
    need(n < s.prec, "coefficient beyond the truncation order was requested")
    return s[n] if n < s.length() else acb(0)

def conj(s):
    return S([cf(s, n).conjugate() for n in range(ctx.cap)])

def isz(s):                     # identically (exactly) zero
    return s.length() == 0 or all(cf(s, n).is_zero() for n in range(s.length()))

ZERO = None
def setup(prec, cap):
    global ZERO
    ctx.prec = prec
    ctx.cap = cap
    ZERO = acb_series([], 10**9)      # exact zero, valid for every truncation order

def absup(a):
    return a.abs_upper()

# ---------------------------------------------------------------- roots
def cubic_roots(tau0, l20, R0):
    """Enclose the three roots of (s-l2)^3+tau^2 s+l2 R for ball data."""
    def p(s):
        d = s-l20
        return d*d*d+tau0*tau0*s+l20*R0
    def dp(s):
        d = s-l20
        return 3*d*d+tau0*tau0
    tm, lm, Rm = tau0.mid(), l20.mid(), R0.mid()
    def pm(s): return (s-lm)**3+tm*tm*s+lm*Rm
    def dpm(s): return 3*(s-lm)**2+tm*tm
    # derivative of v^3+tau^2 v+.. is positive: exactly one real root
    # rough floating centres of v^3+t2 v+c=0 (nothing is assumed about them)
    t2, c0 = float((tm*tm).mid()), float((lm*Rm+tm*tm*lm).mid())
    v = 0.0
    for _ in range(200): v -= (v*v*v+t2*v+c0)/(3*v*v+t2)
    disc = 4*(v*v+t2)-v*v
    need(disc > 0, "root types")
    real = [acb(arb(v))]
    up = [acb(arb(-v/2), arb(math.sqrt(disc)/2))]
    out = []
    for v, isreal in ((up[0], False), (real[0], True)):
        c = acb(v.real.mid()+lm, 0 if isreal else v.imag.mid())
        for _ in range(7):                      # polish the (unverified) centre
            c = c-pm(c)/dpm(c)
            c = acb(c.real.mid(), c.imag.mid())
        res = p(c)/dp(c)
        rad = absup(res)*arb(1.2)+arb(2)**(-ctx.prec+20)
        for _ in range(12):
            b = arb(0, 1)*rad
            box = acb(c.real+b, arb(0) if isreal else c.imag+b)
            q = p(c)/dp(box)
            if absup(q) < rad.lower():
                # refined box c - q lies strictly inside box
                n = c-q
                out.append(acb(n.real, 0) if isreal else n)
                break
            rad = rad*arb(1.5)
        else:
            raise Fail("root enclosure")
    return out[0], out[1]

def roots_series(tau, l2, R):
    a, r = cubic_roots(cf(tau, 0).real, cf(l2, 0).real, cf(R, 0).real)
    out = []
    for c0 in (a, r):
        s = S(c0)
        d = S(c0-cf(l2, 0))
        d0 = S((3*d*d+tau*tau)[0])          # derivative at the constant term
        for n in range(1, ctx.cap):
            dd = s-l2
            q = dd*dd*dd+tau*tau*s+l2*R
            s = S([cf(s, i) for i in range(n)]+[-cf(q, n)/cf(d0, 0)])
        out.append(s)
    return out[0], conj(out[0]), out[1]

def lam_of(s):
    if float(cf(s, 0).real.mid()) < 0 and cf(s, 0).imag.is_zero():
        return (-s).sqrt()*S(acb(0, 1))
    return s.sqrt()

def ch(m):
    e = (m/2).exp(); return (e+1/e)/2
def sh(m):
    e = (m/2).exp(); return (e-1/e)/2

def Iint(m):
    """integral over |u|<1/2 of cosh(m u)."""
    m0 = cf(m, 0)
    if m0.abs_lower() > arb(0.5):
        return 2*sh(m)/m
    w = m*m/4
    r = absup(cf(w, 0))
    need(r < 1, "small argument")
    # sum w^n/(2n+1)!; every requested derivative of the tail is dominated
    # by sum_{n>=N} n^cap * r^(n-cap)/(2n+1)!  (r<1), added to y-coefficients.
    N = 40
    # Taylor coefficients of phi(y)=sum y^n/(2n+1)! at y=w0, then composition
    y0 = cf(w, 0)
    cs = []
    for j in range(ctx.cap):
        t = acb(0)
        for n in range(N, j-1, -1):
            t = t*y0+arb(_bin(n, j))/_fac(2*n+1)
        tail = arb(0, 1)*(arb(2)**(-180))   # N=40: sum C(n,j)/(2n+1)! < 2^-300
        cs.append(t+acb(tail, tail))
    dy = w-S(y0)
    dy = S([acb(0)]+[cf(w, n) for n in range(1, ctx.cap)])
    r = S(0)
    for c in reversed(cs):
        r = r*dy+S(c)
    return r

def _bin(n, j): return math.comb(n, j)
_F = {}
def _fac(n):
    if n not in _F: _F[n] = arb(math.factorial(n))
    return _F[n]

# ---------------------------------------------------------------- small linear algebra
def mag(s):
    return float(cf(s, 0).abs_upper())
def lowmag(s):
    return float(cf(s, 0).abs_lower())

def solve(A, B):
    """Gaussian elimination, A n*n, B list of right-hand columns (lists)."""
    n = len(A)
    M = [list(A[i])+[b[i] for b in B] for i in range(n)]
    w = n+len(B)
    for c in range(n):
        p = max(range(c, n), key=lambda r: lowmag(M[r][c])/(1e-300+max(mag(M[r][j]) for j in range(c, n))))
        need(lowmag(M[p][c]) > 0, "singular linear system")
        M[c], M[p] = M[p], M[c]
        inv = 1/M[c][c]
        for r in range(c+1, n):
            f = M[r][c]*inv
            for j in range(c+1, w):
                M[r][j] = M[r][j]-f*M[c][j]
    X = [[None]*n for _ in B]
    for t in range(len(B)):
        for i in range(n-1, -1, -1):
            v = M[i][n+t]
            for j in range(i+1, n):
                v = v-M[i][j]*X[t][j]
            X[t][i] = v/M[i][i]
    return X

def det3(a, b, c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
            + a[2]*(b[0]*c[1]-b[1]*c[0]))

# ---------------------------------------------------------------- homogeneous modes
def hom_modes(tau, l, R, sig):
    """(exponent, X, Y, W, h) amplitudes, valid for either parity."""
    l2 = l*l
    out = []
    for s in roots_series(tau, l2, R):
        m = lam_of(s)
        d = s-l2
        out.append((m, m/l, tau*m/(l*d), S(1), -sig/d))
    out.append((l, ZERO, sig, ZERO, tau))
    return out

def primary_rows(modes):
    """End values W, X, Y, h at u=1/2 for even W."""
    rows = [[], [], [], []]
    for m, X, Y, W, h in modes:
        C, Q = ch(m), sh(m)
        rows[0].append(W*C); rows[1].append(X*Q); rows[2].append(Y*Q); rows[3].append(h*C)
    return rows

def neutral_det(tau, k, R):
    """4x4 determinant of the rigid even boundary problem."""
    r = primary_rows(hom_modes(tau, k, R, R.sqrt()))
    # expand along row W whose last entry vanishes
    t = S(0)
    for j in range(3):
        cols = [c for c in range(4) if c != j]
        t = t+(-1)**j*r[0][j]*det3(*[[r[i][c] for c in cols] for i in (1, 2, 3)])
    return t

def det_with_dR(tau0, k0, R0):
    old = ctx.cap
    ctx.cap = 2
    d = neutral_det(S(tau0), S(k0), S([R0, 1]))
    r = cf(d, 0), cf(d, 1)
    ctx.cap = old
    return r

def find_R(tau0, k0, guess):
    """Newton enclosure of a neutral Rayleigh number valid for all ball data."""
    tm, km = acb(tau0.real.mid()), acb(k0.real.mid())
    Rm = acb(arb(guess))
    for _ in range(60):
        a, b = det_with_dR(tm, km, Rm)
        st = (a/b).real.mid()
        Rm = acb((Rm.real-st).mid())
        if abs(float(st)) < 2.0**(-ctx.prec*0.6): break
    else:
        raise Fail("neutral Newton")
    a = cf(neutral_det(S(tau0), S(k0), S(Rm)), 0)
    _, b = det_with_dR(tau0, k0, Rm)
    rad = (a/b).abs_upper()*arb(1.1)+arb(2)**(-ctx.prec//2)
    for _ in range(25):
        box = acb(Rm.real+arb(0, 1)*rad)
        _, b = det_with_dR(tau0, k0, box)
        if b.abs_lower() > 0:
            q = a/b
            if absup(q) < rad.lower():
                # D is (imaginary constant)*real; q real part encloses the shift
                return acb((Rm-q).real)
        rad = rad*arb(1.25)
    raise Fail("neutral enclosure")

def R_series(tau, k, guess):
    R0 = find_R(cf(tau, 0), cf(k, 0), guess)
    _, b = det_with_dR(cf(tau, 0), cf(k, 0), R0)
    cs = [R0]
    for n in range(1, ctx.cap):
        d = neutral_det(tau, k, S(cs))
        cs.append(acb((-cf(d, n)/b).real))
    return S(cs)

# ---------------------------------------------------------------- profiles
class Model:
    """bc='rigid' or 'slip'."""
    def __init__(self, tau, k, R, bc="rigid", damage=None):
        self.tau, self.k, self.R, self.bc, self.damage = tau, k, R, bc, damage
        self.sig = R.sqrt()
        pi = arb.pi()
        if bc == "rigid":
            modes = hom_modes(tau, k, R, self.sig)
            r = primary_rows(modes)
            norm = [m[3] for m in modes]        # W(1/2)=sum of W amplitudes
            one, z = S(1), S(0)
            a = solve([norm, r[0], r[1], r[3]], [[one, z, z, z]])[0]
            self.fourth = sum((a[j]*r[2][j] for j in range(4)), S(0))   # Y at wall
            self.modes = [(m[0],)+tuple(a[j]*v if not isz(v) else ZERO for v in m[1:])
                          for j, m in enumerate(modes)]
        else:
            m = S(acb(0, pi))
            d = m*m-k*k
            # W=cos(pi u)=sin(pi z)
            self.modes = [(m, m/k, tau*m/(k*d), S(1), -self.sig/d)]
            self.fourth = S(0)
        n = len(self.modes)
        self.n = n
        # merged exponents: ('+',i,m) i<=m, ('-',i,m) i<m, ('0')
        self.keys = [('+', i, m) for i in range(n) for m in range(i, n)] + \
                    [('-', i, m) for i in range(n) for m in range(i+1, n)] + [('0',)]
        self.mu = {}
        for q in self.keys:
            if q[0] == '+': self.mu[q] = self.modes[q[1]][0]+self.modes[q[2]][0]
            elif q[0] == '-': self.mu[q] = self.modes[q[1]][0]-self.modes[q[2]][0]
            else: self.mu[q] = S(0)
        self.Imu = {q: (Iint(self.mu[q]) if q[0] != '0' else S(1)) for q in self.keys}
        q3 = arb(3).sqrt()/2
        h = arb(1)/2
        self.dirs = {'A': (arb(1), arb(0)), 'B': (-h, q3), 'C': (-h, -q3)}
        for c in 'ABC':
            x, y = self.dirs[c]
            self.dirs['-'+c] = (-x, -y)
        self.hvec = {}
        for c, (x, y) in self.dirs.items():
            v = []
            for m, X, Y, W, hh in self.modes:
                v.append((smul(X, x)-smul(Y, y), smul(X, y)+smul(Y, x)))
            self.hvec[c] = v

    # products of primary mode i (first) with m (second), result merged
    def add(self, tab, kind, i, m, coeff):
        """kind: 'cc','ss' -> cosh table; 'sc','cs' -> sinh table (first,second)."""
        if isz(coeff): return
        c = coeff/2
        a, b = (i, m) if i <= m else (m, i)
        _acc(tab, ('+', a, b), c)
        if i == m:
            if kind == 'cc': _acc(tab, ('0',), c)
            elif kind == 'ss': _acc(tab, ('0',), -c)
            return                               # sinh(0)=0
        flip = 1 if i < m else -1                # l_i-l_m = flip*mu(-,a,b)
        if kind == 'cc': _acc(tab, ('-', a, b), c)
        elif kind == 'ss': _acc(tab, ('-', a, b), -c)
        elif kind == 'sc': _acc(tab, ('-', a, b), c*flip)
        elif kind == 'cs': _acc(tab, ('-', a, b), -c*flip)

    def integ(self, tab):
        t = S(0)
        for q, c in tab.items(): t = t+c*self.Imu[q]
        return t

    def scalars(self):
        n, md, k, tau = self.n, self.modes, self.k, self.tau
        def quad(kind, f, g):
            t = {}
            for i in range(n):
                for m in range(n):
                    if isz(f[i]) or isz(g[m]): continue
                    self.add(t, kind, i, m, f[i]*g[m])
            return self.integ(t)
        L = [m[0] for m in md]
        X, Y, W, h = [[m[c] for m in md] for c in (1, 2, 3, 4)]
        d = lambda f: [L[i]*f[i] if not isz(f[i]) else f[i] for i in range(n)]
        XX, YY, WW, hh = quad('ss', X, X), quad('ss', Y, Y), quad('cc', W, W), quad('cc', h, h)
        dXX, dYY = quad('cc', d(X), d(X)), quad('cc', d(Y), d(Y))
        dWW, dhh = quad('ss', d(W), d(W)), quad('ss', d(h), d(h))
        Wh = quad('cc', W, h)
        E2 = dXX+dYY+dWW+dhh+k*k*(XX+YY+WW+hh)
        P = Wh/self.sig
        M0, M1 = hh, XX-YY+WW
        # Hellmann-Feynman slope: d/dk of a(SU,U), X=W'/k in both slots
        WpY = k*quad('ss', X, Y)
        Rk = (-2*dXX/k+2*k*(WW-YY+hh)+2*tau*WpY/(k*k))/P
        return dict(E2=E2, P=P, M0=M0, M1=M1, Rk=Rk)

    # -------------------------------------------------- secondary problem
    def forcing(self, orders):
        """Tables Hx,Hy (cosh), W,h (sinh) of sum over ordered pairs (a,b)."""
        T = [{}, {}, {}, {}]
        k, md, n = self.k, self.modes, self.n
        for a, b in orders:
            Ha, Hb = self.hvec[a], self.hvec[b]
            bx, by = self.dirs[b]
            ax, ay = self.dirs[a]
            par, crs = bx*ax+by*ay, bx*(-ay)+by*ax      # q_b on unit a, J a
            for i in range(n):
                D = k*(smul(md[i][1], par)+smul(md[i][2], crs))
                Wi = md[i][3]
                for m in range(n):
                    lm = md[m][0]
                    for c, v in ((0, Hb[m][0]), (1, Hb[m][1])):
                        if isz(v): continue
                        if not isz(D): self.add(T[c], 'ss', i, m, D*v)
                        if not isz(Wi): self.add(T[c], 'cc', i, m, -Wi*lm*v)
                    for c, v in ((2, md[m][3]), (3, md[m][4])):
                        if isz(v): continue
                        if not isz(D): self.add(T[c], 'sc', i, m, D*v)
                        if not isz(Wi): self.add(T[c], 'cs', i, m, -Wi*lm*v)
        return T

    def wave(self, a, b):
        x = self.dirs[a][0]+self.dirs[b][0]
        y = self.dirs[a][1]+self.dirs[b][1]
        return x, y

    def secondary(self, a, b):
        orders = [(a, b)] if a == b else [(a, b), (b, a)]
        T = self.forcing(orders)
        qx, qy = self.wave(a, b)
        # exact length in units of k: 1, sqrt3 or 2
        L2 = (qx*qx+qy*qy).unique_fmpz()
        need(L2 is not None and int(L2) in (1, 3, 4), "pair wavenumber")
        un = arb(int(L2)).sqrt() if int(L2) != 4 else arb(2)
        if int(L2) == 1:
            nm = [c for c in self.dirs if self.dirs[c][0].overlaps(qx) and self.dirs[c][1].overlaps(qy)]
            need(len(nm) == 1, "pair direction")
            ex, ey = self.dirs[nm[0]]
        else:
            ex, ey = qx/un, qy/un
        l = self.k*un
        l2 = self.k*self.k*int(L2)
        tau, sig, R = self.tau, self.sig, self.R
        V = []      # (mu, comps for thermal forcing, comps for velocity forcing); comps X,Y,W,h
        for q in self.keys:
            f = [t.get(q) for t in T]
            if all(v is None or isz(v) for v in f): continue
            f = [S(0) if v is None else v for v in f]
            FX, FY = smul(f[0], ex)+smul(f[1], ey), smul(f[1], ex)-smul(f[0], ey)
            m = self.mu[q]
            if q[0] == '0':
                V.append((m, None, (ZERO, FY/l2, ZERO, ZERO), q)); continue
            s = m*m
            d = s-l2
            den = d*d*d+tau*tau*s+l2*R
            w0 = -l2*sig*f[3]/den
            w1 = l2*(d*(f[2]-m*FX/l)+m*tau*FY/l)/den
            Xm = m/l
            y0, y1 = tau*Xm*w0/d, (tau*Xm*w1-FY)/d
            h0, h1 = -(sig*w0+f[3])/d, -sig*w1/d
            V.append((m, (Xm*w0, y0, w0, h0), (Xm*w1, y1, w1, h1), q))
        if self.bc == "slip":
            # exponents are 0, +-2 pi i: X',Y',W,h of every term are multiples of
            # sin(pi)=0 at the plates, so the particular solution is the solution
            need(self.n == 1 and all(v[3][0] in '+0' for v in V), "slip exponents")
            return dict(q=(qx, qy), e=(ex, ey), V=V, lin=None)
        # boundary correction in the odd class: X,Y cosh; W,h sinh
        H = hom_modes(tau, l, R, sig)
        def ends(m, c):
            C, Q = ch(m), sh(m)
            return (c[0]*C, c[1]*C, c[2]*Q, c[3]*Q)
        A = [list(r) for r in zip(*[ends(h[0], h[1:]) for h in H])]
        rhs = []
        for t in (1, 2):
            e = [S(0)]*4
            for v in V:
                if v[t] is None: continue
                en = ends(v[0], v[t])
                e = [e[c]-en[c] for c in range(4)]
            rhs.append(e)
        al = solve(A, rhs)
        for j, h in enumerate(H):
            V.append((h[0], tuple(al[0][j]*c for c in h[1:]), tuple(al[1][j]*c for c in h[1:]), ('h', j)))
        return dict(q=(qx, qy), e=(ex, ey), V=V, lin=None)

    def mean(self):
        T = self.forcing([('A', '-A'), ('-A', 'A')])
        V, lin = [], S(0)
        for q, f in T[3].items():
            if q[0] == '0' or isz(f): continue
            m = self.mu[q]
            c = -f/(m*m)
            V.append((m, (ZERO, ZERO, ZERO, c), None, q))
            lin = lin-2*c*sh(m)
        self.meanforce = T
        return dict(q=(arb(0), arb(0)), e=(arb(1), arb(0)), V=V, lin=lin)

    def outer(self, sec, j):
        """[x^0,x^1,x^2] coefficients of -(SU_A, B(V,U_j)+B(U_j,V))."""
        n, md, k = self.n, self.modes, self.k
        ex, ey = sec['e']; qx, qy = sec['q']
        jx, jy = self.dirs[j]
        Hj = self.hvec[j]
        sgn = 1 if self.damage == 'noS' else -1
        Tx = [m[1] for m in md]; Ty = [sgn*m[2] for m in md]       # S U_A
        # c-type tables multiply: gC (q_j.H_V) ; s-type gS: W_V
        velC, thC, velS, thS = {}, {}, {}, {}
        # terms with V paired to T: tables for H_Vx,H_Vy (cosh), W,h (sinh) and derivatives
        A3x, A3y, A3w, A3h, A4x, A4y, A4w, A4h = ({} for _ in range(8))
        for i in range(n):
            Wi, hi = md[i][3], md[i][4]
            for m in range(n):
                lm, Wm, hm = md[m][0], md[m][3], md[m][4]
                dot = Tx[i]*Hj[m][0]+Ty[i]*Hj[m][1]
                ww = Wi*Wm
                self.add(velC, 'ss', i, m, dot); self.add(velC, 'cc', i, m, ww)
                self.add(thC, 'cc', i, m, hi*hm)
                self.add(velS, 'sc', i, m, dot*lm); self.add(velS, 'cs', i, m, ww*lm)
                self.add(thS, 'cs', i, m, hi*hm*lm)
                qh = k*(smul(Hj[m][0], qx)+smul(Hj[m][1], qy))
                self.add(A3x, 'ss', i, m, Tx[i]*qh); self.add(A3y, 'ss', i, m, Ty[i]*qh)
                self.add(A3w, 'cs', i, m, Wi*qh); self.add(A3h, 'cs', i, m, hi*qh)
                self.add(A4x, 'sc', i, m, -Tx[i]*Wm); self.add(A4y, 'sc', i, m, -Ty[i]*Wm)
                self.add(A4w, 'cc', i, m, -ww); self.add(A4h, 'cc', i, m, -hi*Wm)
        z = S(0)
        res = [S(0), S(0), S(0)]
        if sec['lin'] is not None:
            res[0] = res[0]+sec['lin']*self.integ(A4h)
        for nu, V0, V1, _ in sec['V']:
            parts = [(t, c) for t, c in ((0, V0), (1, V1)) if c is not None]
            cc, ss = {}, {}
            for q in self.keys:
                mu = self.mu[q]
                if q[0] == '0':
                    cc[q] = Iint(nu); ss[q] = z; continue
                Ip, Im = Iint(nu+mu), Iint(nu-mu)
                cc[q] = (Ip+Im)/2; ss[q] = (Ip-Im)/2
            def IC(tab):
                t = S(0)
                for q, c in tab.items(): t = t+c*cc[q]
                return t
            def IS(tab):
                t = S(0)
                for q, c in tab.items(): t = t+c*ss[q]
                return t
            iv, it, isv, ist = IC(velC), IC(thC), IS(velS), IS(thS)
            kx = IC(A3x)+nu*IS(A4x); ky = IC(A3y)+nu*IS(A4y)
            kw = IS(A3w)+nu*IC(A4w); kh = IS(A3h)+nu*IC(A4h)
            for t, (X, Y, W, h) in parts:
                Hx, Hy = smul(X, ex)-smul(Y, ey), smul(X, ey)+smul(Y, ex)
                qj = k*(smul(Hx, jx)+smul(Hy, jy))
                vel = qj*iv-W*isv+Hx*kx+Hy*ky+W*kw
                th = qj*it-W*ist+h*kh
                res[t] = res[t]+th
                res[t+1] = res[t+1]+vel
        return [-r for r in res]

    def cubic(self):
        mean = self.mean()
        two = self.secondary('A', 'A')
        def tot(*l): return [sum((c[i] for c in l), S(0)) for i in range(3)]
        mA = self.outer(mean, 'A')
        self.parts = {'mean': mA, 'AA': self.outer(two, '-A')}
        g = tot(self.parts['mean'], self.parts['AA'])
        if self.damage == 'dropAA': g = mA
        out = {'g': g}
        for L in 'BC':
            p = self.outer(self.secondary('A', L), '-'+L)
            m = self.outer(self.secondary('A', '-'+L), L)
            self.parts['A+'+L], self.parts['A-'+L] = p, m
            out['g'+L] = tot(mA, p, m)
        return out

def smul(s, a):
    """series times exact/ball real with exact zero and one shortcuts."""
    if isz(s) or a.is_zero(): return ZERO
    if bool(a == 1): return s
    return s*S(acb(a))

def _acc(t, q, c):
    t[q] = t[q]+c if q in t else c

def evaluate(tau, k, bc="rigid", guess=4729, damage=None, cubic=True, dR=None):
    """tau,k are series. Returns dict of series; also neutral R."""
    if bc == "rigid":
        R = R_series(tau, k, guess)
    else:
        pi2 = S(arb.pi()**2)
        D = k*k+pi2
        R = (D*D*D+tau*tau*pi2)/(k*k)
    if dR is not None: R = R+S(acb(dR))
    m = Model(tau, k, R, bc, damage)
    need(all(cf(m.fourth, n).contains(0) for n in range(ctx.cap)), "fourth boundary condition fails")
    r = m.scalars()
    r['R'] = R
    if cubic:
        c = m.cubic()
        r.update(c)
    r['model'] = m
    return r
