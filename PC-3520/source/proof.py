"""Finite arithmetic for the full K5 proof. No simulation, packages or numerical quadrature."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import isqrt

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

D=10**12
def down(x):
    return F(int(x*D//1),D)
def up(x):
    return -down(-x)
def floorroot(x):
    return F(isqrt(int(x*D*D//1)),D)
def ceilroot(x):
    return floorroot(x)+F(1,D)

def expminus(q):
    """Outward bounds for exp(-q)."""
    assert 0<=q<=64
    z=F(q)/64
    t=p=F(1)
    for j in range(1,11):
        t*=-z/j
        p+=t
    lo,hi=down(p-t*z/11),up(p)
    assert 0<=lo<=hi
    for _ in range(6):
        lo,hi=down(lo*lo),up(hi*hi)
    return lo,hi

def lattice():
    # Octant boxes [i*pi/4, (i+1)*pi/4]. pi > 3.14, pi^2 < 10.
    d=4
    images=list(product(range(-2,3),repeat=3))
    images.remove((0,0,0))
    exps={}
    worst=F(0)
    cases=list(combinations_with_replacement(range(d),3))
    for box in cases:
        total=F(0)
        for m in images:
            n=sum(max(0,i+2*d*j,-i-1-2*d*j)**2 for i,j in zip(box,m))
            assert n>=d*d
            if n not in exps:
                exps[n]=expminus(F(314,100*d)*floorroot(n))[1]
            total+=exps[n]
        worst=max(worst,total)
    # Beyond the cube, each successive shell costs at most 2 exp(-2*pi)
    # times the previous one. Shell 3 has 218 points.
    rho=2*expminus(F(628,100))[1]
    assert rho<1
    tail=up(218*expminus(F(157,10))[1]/(1-rho))
    assert 10*(worst+tail)<1
    print('periodization',len(cases),'boxes, max near',worst,'tail <=',tail,
          'combined x 10 <=',10*(worst+tail))

def energy(a):
    return (a*a+(5-a)**2)/2

B=F(91,25)
H=4000000
M=3800000
T0=F(237,1000)
delta=F(3,20)
def initial():
    assert B*(F(22,7)**2)<36
    assert 6*(F(1,25)-F(1,2000))==T0
    assert 4*B*floorroot(T0)-4*B*B/H>energy(F(34,10))
    assert 2*energy(F(34,10))/5>F(5,2)
    assert 48*25<=2*25**2 and (2000-25)**2>M
    assert 5*5*2*F(81,4)<32**2
    # Low plus high Fourier amplitude when A1 reaches 10^18.
    R=2*10**9
    assert 26*R*H < (10**9-10**18//R)**2
    print('forced E(0) >',down(4*B*floorroot(T0)-4*B*B/H),'if Z reaches',H)

def gap(a,b,l):
    # a <= amplitude <= b; 1 <= l <= 48.
    U=((energy(b)+4*B*B/H)/(4*B))**2
    Lr,Ur=floorroot(l),ceilroot(l)
    # Bound I(T) from above, exp(-I(T)) from below.
    I=b*(1-expminus(l*U)[0])/Lr
    lhs=expminus(I)[0]*(4*B*floorroot(delta)-4*B*B/M)
    # Upper bound on 2*l*integral (t-T+delta) L(t)*exp(-2t) dt.
    h=l+2
    A=expminus(h*(T0-delta))[1]
    C=1-(1+h*delta)*expminus(h*delta)[0]
    J=2*b*l*Ur*A*C/(h*h)
    rhs=(5-a)**2/2*(1+J)
    return down(lhs-rhs)
def cover():
    rows=[]
    for j in range(68,100):
        a,b=F(j,20),F(j+1,20)
        row=min((gap(a,b,l),l) for l in range(1,49))
        rows.append((row[0],a,row[1]))
        print('interval',a,b,'lower gap',row[0],'at lambda',row[1])
    print('checked',len(rows)*48,'slabs, worst gap, left endpoint, lambda:',*min(rows))
    assert min(rows)[0]>0
if __name__=='__main__':
    initial()
    lattice()
    cover()
