"""Rigid plates, k=5: weak polynomial solves with continuous energy error bounds.
The inequalities are proved in the section of the paper on the strip of rotation rates.
h = sqrt(R)*theta. Components in a mode are (i*X,i*Y,w,h).
"""
from flint import arb as Ball, arb_poly as P, arb_mat, ctx
from functools import lru_cache
ctx.prec=448
ctx.threads=1
order=16
Z=P([])
wall=1-P([0,0,1])
k0=Ball(5)
alpha=Ball('0.25')
one=Ball(1)
origin=(0,0)
e1=(1,0)
e2=(0,1)
e3=(-1,-1)

def must(c,label):
    if not c:
        raise ArithmeticError(label)

def opposite(a):
    return tuple(-i for i in a)

def plus(a,b):
    return tuple(i+j for i,j in zip(a,b))

def wave(a):
    m,n=a
    return k0*(2*m-n)/2,k0*Ball(3).sqrt()*n/2

def geometry(a):
    if a==origin:
        return Ball(0),one,Ball(0)
    x,y=wave(a)
    l=(x*x+y*y).sqrt()
    return l,x/l,y/l

def D(f):
    return 2*f.derivative()

def average(p):
    F=p.integral()
    return (F(one)-F(-one))/2

def inner(f,g):
    return average(sum(x*y for x,y in zip(f,g)))

def l2sq(f):
    return inner(f,f)

def Hsq(f,k):
    a=[D(p) for p in f]
    return inner(a,a)+k*k*inner(f,f)

def lift(a,w,v,h):
    k,m,n=geometry(a)
    u=D(w)*(1/k) if a!=origin else Z
    return (m*u-n*v,n*u+m*v,w,h)

def reflect(f):
    return (f[0],-f[1],f[2],f[3])

@lru_cache(None)
def basis(a,primary):
    modes=[]
    for j in range(order):
        f=wall.left_shift(2*j+int(not primary))
        if a!=origin:
            modes.extend([lift(a,f*wall,Z,Z),
                          lift(a,Z,wall.left_shift(2*j+int(primary)),Z)])
        modes.append(lift(a,Z,Z,f))
    return modes

def op(f,k,sigma,tau):
    x,y,w,h=f
    off=(-tau*y,tau*x,-sigma*h,-sigma*w)
    return tuple(k*k*p-D(D(p))+b for p,b in zip(f,off))

@lru_cache(None)
def matrix(a,primary):
    # A(sigma,tau) = A(0,0) - sigma * B + tau * C
    space=basis(a,primary)
    k=geometry(a)[0]
    cols=[op(f,k,Ball(0),Ball(0)) for f in space]
    return (arb_mat([[inner(g,c) for c in cols] for g in space]),
            arb_mat([[average(g[3]*f[2]+g[2]*f[3]) for f in space] for g in space]),
            arb_mat([[average(-g[0]*f[1]+g[1]*f[0]) for f in space] for g in space]))

def fit(a,sigma,tau,force=None):
    fixed=force is None
    space=basis(a,fixed)
    l,b,c=matrix(a,fixed)
    M=l-sigma*b+tau*c
    if fixed:
        # Set W(1/2)=1 and test only by functions with W(1/2)=0.
        for j in range(len(space)):
            M[0,j]=int(j==0)
        rhs=[one]+[Ball(0)]*(len(space)-1)
    else:
        rhs=[inner(g,force) for g in space]
    sol=M.solve(arb_mat([[v] for v in rhs]))
    coeff=[v.mid() for v in sol.entries()]
    if fixed:
        coeff[0]=one
    return tuple(sum(c*f[i] for c,f in zip(coeff,space)) for i in range(4))

def residual_sq(a,sigma,tau,U,F=(Z,Z,Z,Z)):
    k,m,n=geometry(a)
    x,y,z,t=(u-v for u,v in zip(op(U,k,sigma,tau),F))
    if a==origin:
        # The vertical mean is hydrostatic. Horizontal forcing cancels.
        return l2sq([x,y,t])
    p=-(m*x+n*y)*(1/k)
    return l2sq([-n*x+m*y,z+D(p),t])

def force(U,b,V,inv):
    x,y=wave(b)
    # Single ordering for self advection, using wavevector b.
    # Here U and V are single modes with horizontal factor i.
    return tuple(((x*U[0]+y*U[1])*p-U[2]*D(p))*(one if j==3 else inv)
                 for j,p in enumerate(V))

def mutual(a,U,b,V,inv):
    # Integrate the two orders as the divergence of a tensor.
    x,y=wave(plus(a,b))
    return tuple((x*(U[0]*v+V[0]*u)+y*(U[1]*v+V[1]*u)
                  -D(U[2]*v+V[2]*u))*(one if j==3 else inv)
                 for j,(u,v) in enumerate(zip(U,V)))

def locate(tau):
    s=Ball(69)
    for _ in range(6):
        U=fit(e1,s,tau)
        res=inner(reflect(U),op(U,k0,s,tau))
        s=(s+res/(2*average(U[2]*U[3]))).mid()
    U=fit(e1,s,tau)
    return s,U

def cosine(j,n):
    return (Ball(j)/(2*n)).cos_pi()

def bounds(v):
    return '['+str(float(v.lower()))+', '+str(float(v.upper()))+']'

def cover(centre,width,degree,ds):
    # Build polynomial trial fields in tau. Recover each scalar polynomial
    # of degree <=4*degree, including squared residuals, by cosine sums.
    print('tau centre, width, order, sigma error',centre,width,degree,ds.str(4),flush=True)
    N=4*degree+1
    table=[[cosine((2*i+1)*j,N) for i in range(N)] for j in range(N)]
    factors=[]
    for i in range(N):
        factors.append([(one+2*sum(table[j][i]*cosine((2*m+1)*j,degree+1)
                                  for j in range(1,degree+1)))/(degree+1)
                        for m in range(degree+1)])
    def bound(data):
        must(len(data)==N,'node count')
        mu=sum(data)/N
        dev=2*sum(abs(sum(c*v for c,v in zip(row,data))) for row in table[1:])/N
        return mu+Ball(0,dev)
    def maximum(data):
        return abs(bound(data)).upper().sqrt().upper()
    def blend(values,row):
        return sum(c*v for c,v in zip(row,values))
    def interp(fields):
        return [tuple(blend(comp,row) for comp in zip(*fields)) for row in factors]
    anchors=[Ball(centre)+width*cosine(2*j+1,degree+1) for j in range(degree+1)]
    sigs,inputs=zip(*(locate(t) for t in anchors))
    sig=[blend(sigs,row) for row in factors]
    rot=[Ball(centre)+width*cosine(2*j+1,N) for j in range(N)]
    Us=interp(inputs)
    sq=bound(sig)+Ball(0,ds)
    must(sq>65 and sq<74 and abs(bound(rot))<110,'parameter window')
    E=maximum([Hsq(u,k0) for u in Us])
    n0=maximum([l2sq(u) for u in Us])
    d=maximum([residual_sq(e1,s,t,u) for s,t,u in zip(sig,rot,Us)])
    p=bound([average(u[2]*u[3]) for u in Us])
    a=bound([inner(reflect(u),op(u,k0,s,t)) for s,t,u in zip(sig,rot,Us)])
    eps=(d+ds*n0)/5
    err=eps/alpha
    print('primary L2 residual, Schur radius check',d.str(5),abs(a).upper().str(6),(2*ds*p-eps*err).lower().str(6))
    must(2*ds*p>abs(a)+eps*err,'Schur signs')
    val=bound([-2*average(D(D(w))**2)/k0**3 + 2*k0*average(w*w-y*y+h*h)
               + 2*t*average(D(w)*y)/k0**2 for t,(x,y,w,h) in zip(rot,Us)])
    cross=err*(2*E+err)
    heat=(p+Ball(0,cross/25))/sq
    deriv=(val+Ball(0,2*cross))/heat
    must(E+err<30 and heat>Ball('.01') and heat<Ball('.02'),'scale')
    must(deriv>90 and deriv<211 and heat>0,'derivatives')
    must(sq*sq>4512 and sq*sq<4945,'regional onset')
    print('R, derivative, energy error (approx endpoints)',*(bounds(v) for v in (sq*sq,deriv,err)))
    def raw(inv):
        def mode(a,u):
            return lift(a,u[2],u[1],u[3])
        def term(a,b,j):
            pair=plus(a,b)
            must(plus(pair,j)==e1,'wave sum')
            mul=1 if a==b else 2
            def rhs(u):
                if a==b:
                    return force(mode(a,u),b,mode(b,u),inv)
                return mutual(a,mode(a,u),b,mode(b,u),inv)
            Vs=interp([fit(pair,s,t,rhs(u)) for s,t,u in zip(sigs,anchors,inputs)])
            len_q=geometry(pair)[0]
            d2=maximum([residual_sq(pair,s,t,v,rhs(u)) for s,t,u,v in zip(sig,rot,Us,Vs)])
            v2=maximum([Hsq(v,len_q) for v in Vs])
            lower=3 if pair==origin else 5
            eps2=(d2+ds*maximum([l2sq(v) for v in Vs])+mul*cross/2)/lower
            er2=eps2/(one if pair==origin else alpha)
            error=(cross*(v2+er2)+E*E*er2)/5
            return [-inner(reflect(u),mutual(pair,v,j,mode(j,u),inv))+Ball(0,error)
                    for u,v in zip(Us,Vs)]
        def combine(*args):
            return [sum(row) for row in zip(*args)]
        common=term(e1,opposite(e1),e1)
        self_=combine(common,term(e1,e1,opposite(e1)))
        def other(a):
            return combine(common,term(e1,a,opposite(a)),term(e1,opposite(a),a))
        mass=[average(inv*(x*x-y*y+w*w)+h*h)+Ball(0,cross/25) for x,y,w,h in Us]
        return mass,self_,other(e2),other(e3)
    v0,v1,v2=[raw(one*j/10) for j in range(3)]
    m,g,b,c=map(bound,v1)
    m1=[[2*j-(i+k)/2 for i,j,k in zip(*values)] for values in zip(v0,v1,v2)]
    print('slope, heat slope, self, B, C, b, c, rho (approx endpoints)',
          *(bounds(q) for q in (heat/m,2*heat*heat/g,g/m,b/m,c/m,b/g,c/g,(c-g)/(g-b))))
    for r in (v0,m1,v2):
        mass,self_,weak,strong=map(bound,r)
        print('Bernstein controls for M, g, weak, strong (approx endpoints)',
              *(bounds(z) for z in (mass,self_,weak,strong)))
        # Bound differences directly to retain correlated parameter variation.
        def cmp(i,t):
            return bound([a-Ball(t)*g0 for a,g0 in zip(r[i],r[1])])
        margins=[cmp(2,'.60'),-cmp(2,'.85'),cmp(3,'1.90'),-cmp(3,'2.30')]
        print('lower bounds m, g, heat slope, b-0.60, 0.85-b, c-1.90, 2.30-c (rounded)')
        print(*(format(float(v.lower()),'.8g') for v in
                [mass,self_,2*heat*heat/self_]+[z/self_ for z in margins]))
        must(1<mass and mass<3 and Ball('.5')<self_ and self_<2 and all(t>0 for t in margins),'signs')
        must(2*heat*heat>Ball('.00030')*self_,'heat margin')
    if width==0:
        must(sq*sq>4728 and sq*sq<4729 and b<g and g<c,'central bracket')
        must((c-g)>Ball('4.01904630')*(g-b) and (c-g)<Ball('4.01904632')*(g-b),'ratio refinement')
        must((c-g)>4*(g-b) and (c-g)*10<41*(g-b),'ratio')
    print('PASS',flush=True)

if __name__=='__main__':
    print('precision, order',ctx.prec,order)
    cover(100,0,0,Ball('1e-15'))
    cover(100,5,8,Ball('1e-11'))
