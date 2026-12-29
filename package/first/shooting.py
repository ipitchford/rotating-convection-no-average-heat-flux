"""Rigid plates: Taylor shooting with enclosures of the infinite tails.
Used by centre.py and minimum.py. State order and tail bound are given in the
section of the paper on the minimum.
"""
from flint import arb as B, arb_poly as Poly, arb_mat as Mat, ctx
from itertools import permutations
from functools import lru_cache

ctx.prec = 288
ctx.threads = 1
N = 168
k = B(5)
sqrt3 = B(3).sqrt()
units = [1, 1, 1, B(1)/40, 16, 16, B(1)/4, 24]
even = [2, 3, 4, 5]
odd = [0, 1, 6, 7]
A, Bp, C = (2, 0), (-1, 1), (-1, -1)
zero = (0, 0)

def check(test, msg):
    if not test:
        raise ArithmeticError(msg)

def neg(a):
    return (-a[0], -a[1])

def add(a,b):
    return (a[0]+b[0], a[1]+b[1])

def q(a):
    return (k*a[0]/2, k*sqrt3*a[1]/2)

def system(a,r,tau):
    x,y = q(a)
    s = x*x+y*y
    L = Mat(8,8)
    L[0,4] = L[1,5] = L[3,6] = 1
    L[2,0],L[2,1] = x,y
    L[4,0],L[4,1],L[4,7] = s,-tau,x
    L[5,0],L[5,1],L[5,7] = tau,s,y
    L[6,2],L[6,3] = -1,s
    L[7,2],L[7,3],L[7,4],L[7,5] = -s,r,x,y
    return L/2

def wall(E,cols):
    return Mat([[E[i,j] for j in cols] for i in range(4)])

def det(r,tau):
    return wall(system(A,r,tau).exp(),even).det()

def slope(r,tau):
    # Upper right block of the exponential differentiates exp(L).
    L = system(A,r,tau)
    def partial(kdiff):
        D = Mat(8,8)
        if kdiff:
            D[2,0]=D[4,7]=D[7,4]=1
            D[4,0]=D[5,1]=D[6,3]=2*k
            D[7,2]=-2*k
        else:
            D[7,3]=1
        M = Mat(16,16)
        for i in range(8):
            for j in range(8):
                M[i,j]=M[i+8,j+8]=L[i,j]
                M[i,j+8]=D[i,j]/2
        E = M.exp()
        return sum(wall(E,[j+8*(i==col) for i,j in enumerate(even)]).det()
                   for col in range(4))
    return -partial(True)/partial(False)

def size(p,n=0):
    return sum((abs(z) for z in p.coeffs()[n:]),B(0))

def pack(p):
    # The last entry encloses the tail after factoring out t**N.
    return Poly(p.truncate(N).coeffs()+[B(0)]*max(0,N-p.truncate(N).length())+[B(0,size(p,N))])

def integrate(p):
    return p.integral()(B(1))

def fields(a,U):
    x,y = q(a)
    return tuple(U[:4])+tuple([U[4],U[5],x*U[0]+y*U[1],U[6]])

def solve(a,L,initial,F=None):
    # y'=Ly+f, with prime here in t=2z-1. Omitted terms are bounded in
    # the weighted uniform norm after division by t**N.
    f = [Poly([]) for i in range(8)]
    if F is not None:
        f[4],f[5],f[6],f[7] = -F[0]*0.5,-F[1]*0.5,-F[3]*0.5,F[2]*0.5
    rows = [[(j,L[i,j]) for j in range(8) if not L[i,j].is_zero()] for i in range(8)]
    # Force a common upper bound even for overlapping balls.
    beta = max(sum(abs(c)*units[j]/units[i] for j,c in row).upper() for i,row in enumerate(rows))
    check(beta<N,'series norm')
    y = [[B(v)] for v in initial]
    for n in range(N-1):
        for i,row in enumerate(rows):
            y[i].append((f[i][n]+sum(c*y[j][n] for j,c in row))/(n+1))
    last = max((abs(y[i][-1])/units[i]).upper() for i in range(8))
    ft = max((size(f[i],N-1)/units[i]).upper() for i in range(8))
    tail = (beta*last+ft)/(N-beta)
    check(tail<B('1e-42'),'series tail')
    return [Poly(v+[B(0,tail*u)]) for v,u in zip(y,units)]

def critical(L):
    D = wall(L.exp(),even)
    c = Mat([[D[i,j] for j in range(1,4)] for i in range(3)]).solve(
        Mat([[-D[i,0]] for i in range(3)]))
    init = [0]*8
    init[2:6] = [B(1)]+c.entries()
    u = solve(A,L,init)
    check(all(v(B(1)).contains(0) for v in u[:4]),'wall residual')
    return fields(A,u)

def forced(a,L,F):
    if a==zero:
        check(all(v.contains(0) for p in F[:2] for v in p.coeffs()),'mean horizontal')
        first = -F[3].integral()*0.5
        p = first.integral()*0.5
        constant = p(B(1))
        p -= Poly([0,constant])
        z = Poly([])
        return z,z,z,pack(p),z,z,z,pack(first-Poly([2*constant]))
    U = solve(a,L,[0]*8,F)
    d = wall(L.exp(),odd).solve(Mat([[-p(B(1))] for p in U[:4]]))
    init = [0]*8
    for j,v in zip(odd,d.entries()):
        init[j]=v
    u = solve(a,L,init,F)
    check(all(v(B(1)).contains(0) for v in u[:4]),'second wall')
    return fields(a,u)

def adv(u,b,v,inv):
    x,y = q(b)
    dot = x*u[0]+y*u[1]
    return [(dot*v[i]-u[2]*v[i+4])*(inv if i<3 else 1) for i in range(4)]

def dot(f,g):
    return sum(p*q1 for p,q1 in zip(f,g))

def run(r,tau):
    G = critical(system(A,r,tau))
    def rotate(a):
        x,y=q(a)
        return tuple(c for j in (0,4) for c in
                     ((x*G[j]-y*G[j+1])*(1/k),(y*G[j]+x*G[j+1])*(1/k),G[j+2],G[j+3]))
    adj = (G[0],-G[1],G[2],r*G[3])
    kin = integrate(dot(adj[:3],G[:3]))
    therm = integrate(adj[3]*G[3])
    heat = integrate(G[2]*G[3])
    check(heat>0,'heat derivative')
    def numerators(inv):
        @lru_cache(None)
        def response(a,b):
            j=add(a,b)
            F=adv(rotate(a),b,rotate(b),inv)
            if a!=b:
                F=[u+v for u,v in zip(F,adv(rotate(b),a,rotate(a),inv))]
            return forced(j,system(j,r,tau),F)
        def coefficient(b):
            # Enumerate the unordered quadratic pair and the outside factor.
            triples={ (min(a,d),max(a,d),e) for a,d,e in permutations([A,b,neg(b)]) }
            out = Poly([])
            for a,d,e in sorted(triples):
                j=add(a,d)
                U=response(a,d)
                V=rotate(e)
                out -= dot(adj,adv(U,e,V,inv))+dot(adj,adv(V,j,U,inv))
            return integrate(out)
        return [coefficient(b) for b in (A,Bp,C)]
    def show(label,vals):
        print(label,*(v.str(15) for v in vals))
    def row(inv):
        m=therm+inv*kin
        s,b,c=numerators(inv)
        return m,s,b,c
    end0=row(B(0))
    mid=row(B(1)/10)
    end1=row(B(1)/5)
    m,s,b,c=mid
    show('M, heat pair, lambda_R, Nu_R, self, B, C',
         [m,heat,heat/m,2*heat*heat/s,s/m,b/m,c/m])
    check(b<c,'orientation')
    small,large=b,c
    show('weak/self, strong/self, rho',
         [small/s,large/s,(large-s)/(s-small)])
    check(m>0 and s>0 and small>0 and s>small and large>s and
          (large-s)>2*(s-small) and B('.01')<heat and heat<B('.02'),'base signs')
    return_value=(small/s,large/s,2*heat*heat/s)
    # Degree <=2 Bernstein coefficients for x=Pr^-1 in [0,1/5].
    ctrl=[end0,[2*y-(x+z)/2 for x,y,z in zip(end0,mid,end1)],end1]
    for j,(mass,self_,v,w) in enumerate(ctrl):
        lo,hi=v,w
        show('Bernstein %d: M, self numerator, weak/self, strong/self'%(j,),
             [mass,self_,lo/self_,hi/self_])
        check(1<mass and mass<3 and B('.5')<self_ and self_<2
              and 2*heat*heat>B('.00030')*self_ and lo>self_*B('.60') and lo<self_*B('.85')
              and hi>self_*B('1.90') and hi<self_*B('2.30'),'Pr interval')
    return return_value
