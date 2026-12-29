"""Stress-free plates at k=5: 500 overlapping rotation intervals."""
from flint import arb as F, ctx
ctx.prec=128
ctx.threads=1
pi=F.pi()
sqrt=lambda a:F(a).sqrt()
A=(F(5),F(0))
B=(F(-5)/2,F(5)/2*sqrt(3))
C=(F(-5)/2,F(-5)/2*sqrt(3))
def neg(a):return tuple(-z for z in a)
def dot(a,b):return sum(i*j for i,j in zip(a,b))
def J(a):return (-a[1],a[0])
def add(a,b):return tuple(i+j for i,j in zip(a,b))
def mul(c,a):return tuple(i*c for i in a)
def run(t,x):
 D=25+pi*pi
 R=(D**3+t*t*pi*pi)/25
 s=sqrt(R)
 h=s/D
 def H(a,t=t):return mul(pi/25,add(a,mul(-t/D,J(a))))
 L=H(A,-t)+(1,h)
 M=0.5*(x*(dot(L,H(A))+1)+h*h)
 def term(a,b,j):
  q=add(a,b)
  k=sqrt(dot(q,q))
  F0=(0,0)
  F2=(0,0,0,0)
  for u,v in ([(a,b),(b,a)] if a!=b else [(a,b)]):
   d=dot(v,H(u))
   F0=add(F0,mul(x*(d+pi)/2,H(v)))
   F2=add(F2,mul((d-pi)/2,mul(x,H(v))+(x,h)))
  m=2*pi
  D2=m*m+k*k
  if k.is_zero():
   H0=H2=(0,0)
   w=0
  else:
   e=mul(1/k,q)
   f=J(e)
   H0=mul(dot(f,F0)/(k*k),f)
   l=m/k
   w=(F2[2]+l*dot(e,F2)+t*l*dot(f,F2)/D2+s*F2[3]/D2)/(D2*(1+l*l)+(t*t*l*l-R)/D2)
   H2=add(mul(l*w,e),mul((dot(f,F2)-t*l*w)/D2,f))
  T=(F2[3]+s*w)/D2
  # integral adv(j,pair) with outgoing critical test
  # H comp integral cos^2 cos2=1/4, sin cos sin2=1/4; w comp sin cos sin2=1/4 sin^2 cos2=-1/4
  d=dot(q,H(j))
  f1=add(mul(d/2,H0),mul((d+m)/4,H2)) + mul((d+m)/4,(w,T))
  # adv(pair,j)
  d=dot(j,H0)/2
  f2=mul(d+(dot(j,H2)+pi*w)/4,H(j))+mul(d-(dot(j,H2)+pi*w)/4,(1,h))
  return -dot(add(f1,f2),mul(x,L[:3])+L[3:])
 common=term(A,neg(A),A)
 g=common+term(A,A,neg(A))
 b,c=[(common+term(A,u,neg(u))+term(A,neg(u),u))/g for u in (B,C)]
 return R,2*(3*D*D-R)/5,M,g,b*g,c*g

def check(a):
 if not a: raise ArithmeticError('free bounds')
for i in range(500):
 t=95+F(2*i+1)/100+F(0,'0.0100001')
 v,z,w=(run(t,F(j)/10) for j in range(3))
 for R,d,M,g,U,V in (v,w,[2*m-(l+n)/2 for l,m,n in zip(v,z,w)]):
  b,c=U/g,V/g
  r=b+c
  K=1/(2*(25+pi*pi)**2*g)
  D=25+pi*pi
  check(F('.01')<1/(2*D) and 1/(2*D)<F('.02') and R/D<900)   # P and E(U)^2
  check(5250<R and R<6060 and -1000<d and d<-600 and 1<M and M<3)
  check(F('.5')<g and g<2 and F('.10')<b and b<F('.7') and F('2.25')<c and c<3)
  check(r>F('2.8') and K>F('.00030'))
print('PASS')
