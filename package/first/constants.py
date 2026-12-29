"""Elementary numerical comparisons used in the text, in ball arithmetic.
Wave numbers and rotation rates are covered by intervals where the text claims
an inequality for a range. Labels name the place in the paper."""
from math import comb, factorial

from flint import arb as F, ctx

ctx.prec = 256
ctx.threads = 1
pi = F.pi()
pi2 = pi*pi
count = 0


def d(text):
    return F(text)


def need(condition, label):
    global count
    if not condition:
        raise ArithmeticError(label)
    count += 1


def pieces(lo, hi, n=2000):
    lo, hi = F(lo), F(hi)
    rad = (hi-lo)/(2*n)
    for j in range(n):
        yield lo+(2*j+1)*rad+F(0, 1)*rad*d('1.0001')


# --- neutral waves -------------------------------------------------------
need(27*(4*pi2)**2/4 > 10500, 'second critical value')
need(27*pi2*pi2/4 > 657, 'minimum of L^3/k^2')
need(F(6061)/40 < 152, 'R In / 8')

# --- rigid strip ---------------------------------------------------------
D5 = 25+pi2
need(64*pi2*pi2/25+8*pi2+25 > d('18.79')**2, 'poloidal energy')
need(74/(d('18.79')*D5.sqrt()) < d('.67'), 'constrained coupling')
for k2 in (25, 75, 100):
    need(74*F(k2).sqrt()/(k2+4*pi2)**d('1.5') < d('.72'), 'odd coupling')
need(F(2)/5+105/(5*D5) < 2, 'derivative form')

# --- cells ---------------------------------------------------------------
need(5*F(3).sqrt() > d('8.6') and d('4.78484')*F(3).sqrt() > d('8.2'), 'remaining lengths')
need((d('8.6')**2+pi2)**2 > 7000 and (d('8.2')**2+pi2)**2 > 5900, 'remaining thresholds')
for t in (95, 105):
    for N in (1, 3, 7, 9):
        s = F(25*N)/4
        need(((s+pi2)**3+F(t)**2*pi2)/s < 20000, 'reference thresholds')

# --- decaying part -------------------------------------------------------
def C(n, k, sigma):
    return sigma*k/(k*k+n*n*pi2)**d('1.5')

need(F(6061).sqrt() < d('77.9') and F(4945).sqrt() < d('70.4'), 'sigma')
need(C(1, d('8.6'), d('77.9')) < d('.91') and C(1, d('8.2'), d('70.4')) < d('.91'), 'C1 for class C')
for lo, hi, sig in (('4.99', '5.01', '77.9'), ('4.77', '4.80', '70.4')):
    for k in pieces(lo, hi, 50):
        need(C(1, k, d(sig)) < d('1.92'), 'C1')
        need(C(2, k, d(sig)) < d('.77'), 'C2')
        need(C(3, k, d(sig)) < d('.33'), 'C3')
        need((k*k+pi2)/(k*k+9*pi2) < d('.31'), 'ratio .31')
root = (1-d('.33')**2).sqrt()
need(d('.2')/root < d('.212') and d('.31')*d('.33')/root < d('.109'), 'first coefficient')
beta2 = (d('1.92')*d('.109'))**2+d('.33')**2
need(beta2 < d('.153'), 'beta')
need(d('.99')*(d('.99')-2*d('1.92')*d('.212')) > d('.174'), 'coercivity')
need(C(1, 5*F(3).sqrt()/2, F(4512).sqrt()) > d('1.8'), 'C1 for N=3')
need(F(10)/6071 > d('.001'), 'margin')
need(152/F(657) < F(1)/4, 'cross term')
need((2000+d('.2'))/pi2 < 223 and 1/F(223) > d('.004'), 'decay rate')
need(2*d('.001')*pi2 > d('.018'), 'decay rate without inertia')
Lmin = d('2.39')**2+pi2
need(80/Lmin < 9, 'stationary velocity')
need(1+4*F(6400)/Lmin**2 < 400, 'energy comparison')
need((1+9)/(1-9*80*d('.0001')) + (1+80*d('.0001')*10)/(1-9*80*d('.0001')) < 30, 'initial interval')

# --- cycle ---------------------------------------------------------------
eps = d('1e-12')
lo, hi = d('.95'), d('1.05')
need(lo/4-F(1)/8-eps > 0 and d('4.2')-16+4*eps < 0, 'trapping')
need(lo-d('.85')*hi-5*eps > d('.05'), 'e lower')
need(d('1.9')*lo-hi-5*eps > d('.75') and hi-d('.6')*lo+5*eps < d('.49'), 'rates, rigid')
need(d('2.25')*lo-hi-5*eps > d('1.08') and hi-d('.1')*lo+5*eps < d('.96'), 'rates, free')
need(d('.75') > d('1.1')*d('.49') and d('1.08') > d('1.1')*d('.96'), 'stability margin')
need(lo*d('2.8')-d('2.625') > d('.034') and d('2.8')+d('.05') > d('2.8'), 'ratio of visits')
need(1/hi-d('.85')/lo > d('.057') and d('1.9')/hi-1/lo > d('.75'), 'drift')
need(d('.057')/4-3*eps > d('.01'), 'drift lower bound')

# --- widths --------------------------------------------------------------
spread = d('.08')*d('.00030')-2*d('1e-9')
need(spread > d('2.39e-5'), 'spread')
need(2*d('1e-9')/d('.00030') < d('7e-6') and d('1e-9')/d('.00030') < d('4e-6'), 'relative errors')
rel = (d('.08')-d('7e-6'))/(hi+d('4e-6'))
need(1/(1+F(2)/3+F(4)/9) > F(9)/19-d('1e-50') and 1/(1+F(3)/2+F(9)/4) < F(4)/19+d('1e-50'), 'weights')
need(5*spread/19 > d('6.3e-6') and 5*rel/19 > d('.0200'), 'rectangular widths')
need(spread/5 > d('4.7e-6') and rel/5 > d('.0152'), 'triangular widths')

# --- limits of the rectangular case --------------------------------------
need(1-d('.66')*d('.02') > d('.9867999999') and d('.9868')-d('.93')*d('1.05') > d('.01'), 'growth bracket')

# --- explicit range ------------------------------------------------------
for k in pieces('4.77', '5.01'):
    need(64*pi2*pi2/(k*k)+8*pi2+k*k > d('18.7')**2, 'poloidal energy, range')
need(d('4.77')**2+pi2 > d('5.71')**2, 'thermal energy, range')
need(71/(d('18.7')*d('5.71')) < d('.67'), 'coupling, range')
B0 = F(31)
B1 = 500*B0
B2 = 500*(2*B1+B0)
B3 = 500*(3*B2+3*B1+B0)
need(B1 < 20000 and B2 < d('3e7') and B3 < d('1e11'), 'profile derivatives')
need(2*F(4512).sqrt()*d('.01') > d('1.3'), 'slope of f')
f15 = f7 = F(1)
for j in range(2, 16):
    f15 *= j
for j in range(2, 8):
    f7 *= j
need(f15/f7**2 < 100000, 'cut-off')
margin = d('.002')-7*d('1e-4')
need(d('1e10')+d('1e16')*(1/margin+(pi/margin).sqrt()) < d('1e20'), 'history integrals')
need((d('.01')/2).sqrt() > d('.07') and (d('.02')/d('.5')).sqrt() < d('.21'), 'amplitude scale')
need(3/d('.01') < 300+d('1e-40'), 'time scale')
need(d('1e420')*d('1e-600')+d('1e115')*2*d('1e-300') < d('1e-179'), 'reduced error')
need(d('1e430')*d('1e-600')+d('1e125')*2*d('1e-300') < d('1e-169'), 'heat error')
# --- additional modes: no common coercivity estimate ---------------------
k2 = F(75)/4
need((504/k2+24+k2)*(12+k2) < d('2141.1226') and (504/k2+24+k2)*(12+k2) < 4512, 'witness N=3')
need(C(1, F(15)/2, F(4945).sqrt()) < d('.981'), 'C1 for N=9')

# --- explicit range, counts ----------------------------------------------
B = [B0, B1, B2, B3]
Df = [3000*sum(comb(j, l)*B[j-l] for l in range(j+1)) for j in range(4)]
need(Df[2] < d('4.7e10') and Df[3] < d('7.1e13'), 'derivatives of f')
D1 = 1+d('1e6')
s2 = d('1e12')*D1**2
s3 = d('1e16')*D1**3+3*d('1e12')*D1*s2
need(s2 < d('1e25') and s3 < d('1e44'), 'derivatives of the root')
need(2*(D1**2+71*s2) < d('1e40') and 2*(3*D1*s2+71*s3) < d('1e47'), 'derivatives of R_c')
need(B1*D1 < d('1e16'), 'derivative of the profile')
need(20000*((120*d('1e-300')).exp()-1) < d('1e-293'), 'thresholds')
# sum over j>=2 of j^-3 is at most the first terms plus 1/(2 n^2)
tail = sum((1/F(j)**3 for j in range(2, 101)), F(0))+1/F(20000)
need(1+F(128)/25+128*tail < 39, 'sum of weights')
norm = F(factorial(15))/factorial(7)**2
need(norm < d('51480.5') and norm > d('51479.5'), 'normalising factor')
need(sum(comb(7, j) for j in range(8)) == 128, 'coefficient sum')
c = [F(1)]+[norm*128/3*(F(14)/3)**(j-1) for j in range(1, 8)]
S = [sum((F(factorial(j)*4**(j-2*b))/(factorial(j-2*b)*factorial(b))*c[j-b]
          for b in range(j//2+1)), F(0)) for j in range(8)]
need(4*d('1e8')+2*d('1e3') < 5*d('1e8'), 'source, order 0')
need(4*d('1e8')+3*d('1e3') < 5*d('1e8') and 2*d('1e8')+2*d('1e3') < 5*d('1e8'), 'source, orders 1 and 2')
for j in range(7):
    need(5*d('1e8')*sum((comb(j, r)*S[j-r] for r in range(min(j, 2)+1)), F(0)) < d('2e22'), 'cut-off, order %d' % j)
bell = [1]
for n in range(5):
    bell.append(sum(comb(n, i)*bell[i] for i in range(n+1)))
need(bell[2:] == [2, 5, 15, 52], 'partitions')
need((d('.1')+d('1e-38'))/(1-d('1e-38')) < d('.11'), 'first derivative')
need(d('1e-38')*52*2**5 < d('1e-34'), 'higher derivatives')
need(d('1e19')*d('1e-58')*d('1.11') < d('2e-38'), 'first derivative of the graph')
need(d('1e16')*d('1e4')*d('2e-38')*d('1e3') < d('2.0001e-15'), 'tracking')
need(52*2**5*d('1e3')*d('1e-90')*d('1e-58')*d('1e94')**5 < d('1e329'), 'fifth derivative')
need(2*100*F(40)**2 < d('1e7') and 100*(d('1e30')+d('1e18')) < d('1e34'), 'secondary profiles')
need(d('1e420')*d('1e-600')+d('1e115')*2*d('1e-300') < d('1.0001e-180'), 'reduced error, sharper')
need(1001*3*d('.21')*d('1e-300') < d('1e-90')/4, 'cut-off inactive')

print(count, 'comparisons')
print('PASS constants')
