"""Stress-free plates at the rotation rate at which additional waves of the
rectangular cell become neutral together with the three rolls."""
from flint import arb as F, ctx
ctx.prec = 192
ctx.threads = 1
pi = F.pi()
s = F(175)/4
t = ((25*(s+pi**2)**3-s*(25+pi**2)**3)/((s-25)*pi**2)).sqrt()
R = ((25+pi**2)**3+t**2*pi**2)/25
sigma = R.sqrt()
A, B, C = (2, 0), (-1, 1), (-1, -1)
Q, Z = (2, 1), (2, -1)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def add(a,b):
    return tuple(i+j for i,j in zip(a,b,strict=True))


def mul(v,a):
    return tuple(v*i for i in a)


def dot(a,b):
    return sum(i*j for i,j in zip(a,b,strict=True))


def J(a):
    return (-a[1],a[0])


def q(n):
    return (F(5)*n[0]/2, F(3).sqrt()*5*n[1]/2)


def D(n):
    return dot(q(n),q(n))+pi**2


def H(n, rotation=t):
    return mul(pi/dot(q(n),q(n)), add(q(n),mul(-rotation/D(n),J(q(n)))))


def h(n):
    return sigma/D(n)


def mass(n,x):
    return (h(n)**2 + x*(1+dot(H(n),H(n,-t))))/2


def interaction(out, a, b, j, x):
    pair = add(a,b)
    require(add(pair,j)==out, 'frequency')
    l2 = dot(q(pair),q(pair))
    F0, F2 = (0,0), (0,0,0,0)
    for u,v in ([(a,b),(b,a)] if a!=b else [(a,b)]):
        d = dot(q(v),H(u))
        F0 = add(F0,mul(x*(d+pi)/2,H(v)))
        F2 = add(F2,mul((d-pi)/2, mul(x,H(v))+(x,h(v))))
    m = 2*pi
    D2 = m*m+l2
    if pair==(0,0):
        H0, H2, W = (0,0), (0,0), F(0)
    else:
        e = mul(1/l2.sqrt(),q(pair))
        f = J(e)
        r = m/l2.sqrt()
        H0 = mul(dot(f,F0)/l2,f)
        den = D2*(1+r*r)+(t*t*r*r-R)/D2
        require(den>0, 'second harmonic')
        W = (F2[2]+r*dot(e,F2[:2])+(t*r*dot(f,F2[:2])+sigma*F2[3])/D2)/den
        H2 = add(mul(r*W,e),mul((dot(f,F2[:2])-t*r*W)/D2,f))
    T = (F2[3]+sigma*W)/D2
    d = dot(q(pair),H(j))
    u = add(mul(d/2,H0)+(0,0),mul((d+m)/4,H2+(W,T)))
    d0 = dot(q(j),H0)/2
    d2 = (dot(q(j),H2)+pi*W)/4
    v = mul(d0+d2,H(j)) + (d0-d2,(d0-d2)*h(j))
    return -dot(add(u,v),mul(x,H(out,-t))+(x,h(out)))


def cross(out,roll,x):
    other = mul(-1,roll)
    value = interaction(out,roll,other,out,x)+interaction(out,roll,out,other,x)
    if roll!=out:
        value += interaction(out,other,out,roll,x)
    return value


def values(x):
    g = cross(B,B,x)
    require(abs(g-cross(A,A,x)) < F("1e-40"), 'self rotation')
    adj = cross(Z,B,x)*D(Z)/D(B)
    return g,adj,mass(Z,x),cross(A,B,x),cross(A,C,x)


def test_control(row, cap):
    g,w,m,b,c = row
    require(g>1 and m>1, 'positive mass and self')
    require(F('.10')*g<b and b<F('.70')*g and
            F('2.25')*g<c and c<3*g and b+c>F('2.8')*g, 'orientation')
    require(w>0 and w<cap*g, 'mixed threshold')


def check_range():
    a,b,c = (values(F(i)/100) for i in (2,11,20))
    mid = [2*v-(u+w)/2 for u,v,w in zip(a,b,c,strict=True)]
    for row in (a,mid,c):
        test_control(row, F('.93'))
        print('g, scaled cross/g, mass at Bernstein control',
              row[0].str(12), (row[1]/row[0]).str(12), row[2].str(12))
    for row in (a,values(F(0))):
        try:
            test_control(row, F('.92') if row is a else F('.93'))
        except ArithmeticError as exc:
            if exc.args != ('mixed threshold',):
                raise
            print('REJECTED', 'cap .92 at .02' if row is a else 'cap .93 at zero')
        else:
            raise ArithmeticError('adverse cap accepted')


if __name__=='__main__':
    k4 = dot(q(A),q(A))
    k7 = dot(q(Z),q(Z))
    require(k4 == 25 and abs(k7-s)<F("1e-45"), 'lengths')
    require(abs((D(Z)**3 + t*t*pi**2)/k7-R)<F('1e-42'), 'coincidence')
    U = (3*D(A)**2-R)/k4
    V = (3*D(Z)**2-R)/k7
    require(U<0 and V>0 and -V/U<F('.66'), 'slope ratio')
    print('tie, slopes, slope ratio', t.str(14), U.str(12), V.str(12), (V/U).str(12))
    require(1-F('.66')*F('.02') > F('.93')*F('1.05'), 'invasion margin')
    check_range()
    print('PASS tie')
