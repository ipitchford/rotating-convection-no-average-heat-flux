"""Rigid plates at k=5, rotation 100, Pr=10, and the two examples with
threshold distances (.955, 1.045, 1.045) and (.955, 1, 1.045)."""
import shooting as S
from shooting import B, check, det, slope, run

tau = B(100)
low, high = B(4728), B(4729)
sign = det(low,tau)
check(sign*det(high,tau)<0,'initial interval')
for _ in range(150):
    middle = (low+high)/2
    d = sign*det(middle,tau)
    if d>0: low = middle
    elif d<0: high = middle
    else: raise ArithmeticError('ambiguous bisection')
r = low.union(high)
print('R_*',r.str(38),'derivative',slope(r,tau).str(18))
check(slope(r,tau)>148 and slope(r,tau)<149,'slope')
b,c,K = run(r,tau)
check((c-1)>B('4.01904630')*(1-b) and (c-1)<B('4.01904632')*(1-b),'ratio')

def example(d,fractions,widths):
    p = [(c*d[i]-d[i-1])/(d[i-1]-b*d[(i+1)%3]) for i in range(3)]
    v = [(p[i-2]*p[i-1]*d[i]+p[i-2]*d[i-1]+d[i-2])/
         (p[i-2]*p[i-1]+p[i-2]+1) for i in range(3)]
    check(v[0]<v[1] and v[1]<v[2],'ordering')
    fraction = (v[2]-v[0])/v[2]
    width = (v[2]-v[0])*K
    print('threshold distances',*(z.str(5) for z in d))
    print('visit ratios',*(z.str(12) for z in p))
    print('means at the ends of visits',*(z.str(12) for z in v))
    print('relative width, width/mu',fraction.str(12),width.str(12))
    check(B(fractions[0])<fraction and fraction<B(fractions[1]),'fraction')
    check(B(widths[0])<width and width<B(widths[1]),'width')

example([B(955)/1000,B(1045)/1000,B(1045)/1000],
        ('.0604167','.0604168'),('.00002310','.00002312'))
example([B(955)/1000,B(1),B(1045)/1000],
        ('.05830','.05831'),('.00002215','.00002216'))
print('PASS')
