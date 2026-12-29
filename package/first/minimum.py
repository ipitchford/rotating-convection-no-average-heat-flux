"""Rigid plates, rotation 100: the local minimum of the neutral curve."""
from flint import arb_mat as Mat
import shooting as S
from shooting import B, check, det, slope, run

k = S.k = B("4.78484688082847288608238572317140726575821541489517809147759744","1e-56")
t=B(100)
r0=B('4712.0420117351744006561138166974671971239541868475890716810395518')
I=k
r=r0+B(0,'1e-46')
for side in [-1,1]:
    S.k=I.mid()+side*B('9e-57')
    d=B('1e-59')
    check(det(r0-d,t)*det(r0+d,t)<0,'end R')
    check(side*slope(r0+B(0,d),t)>0,'end slope')
S.k=k=I
check(det(r0-B('1e-46'),t)*det(r0+B('1e-46'),t)<0,'whole bracket')
def jets(L1,L2):
    L=S.system(S.A,r,t)
    M=Mat(24,24)
    for i in range(8):
        for j in range(8):
            for a in range(3):
                for b in range(a,3):
                    M[i+8*a,j+8*b]=(L,L1,L2)[b-a][i,j]
    E=M.exp()
    def W(i,j):
        return S.wall(E,[c+8*((a==i)+(a==j)) for a,c in enumerate(S.even)]).det()
    return sum(W(i,-1) for i in range(4)),sum(W(i,j) for i in range(4) for j in range(i,4))
L1,L2=Mat(8,8),Mat(8,8)
L1[7,3]=1
dr=jets(L1/2,L2)[0]
L1[7,3]=0
L1[2,0]=L1[4,7]=L1[7,4]=1
for i,j,v in [(4,0,1),(5,1,1),(6,3,1),(7,2,-1)]:
    L1[i,j]=2*k*v
    L2[i,j]=v
curv=-2*jets(L1/2,L2/2)[1]/dr
print('partial R, curvature at stationary point',dr.str(10),curv.str(10))
check(700<curv and curv<710,'curvature')
G=S.critical(S.system(S.A,r,t))
check(S.integrate(sum((G[i+4]*G[i+4]+k*k*G[i]*G[i])*(r if i==3 else 1) for i in range(4)))<900,'scale')
run(r,t)
print('PASS')
