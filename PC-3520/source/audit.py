"""Second arithmetic audit. Uses Bernoulli powers, a time partition and direct Euler triads."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product,permutations
from math import isqrt
from random import Random

assert __debug__
S=10**16
def root(r):
    r=Q(r)
    n=isqrt(r.numerator*S*S//r.denominator)
    return Q(n,S),Q(n+1,S)
@lru_cache(None)
def decay(t):
    # (1-t/N)^N <= exp(-t) <= (1+t/N)^(-N)
    N=2**19
    t=Q(t)
    assert 0<=t<N
    small,large=1-t/N,1/(1+t/N)
    a=small.numerator*S//small.denominator
    b=-((-large.numerator*S)//large.denominator)
    for _ in range(19):
        a=a*a//S
        b=(b*b+S-1)//S
    return Q(a,S),Q(b,S)

def images():
    high=Q(0)
    for bits in product([0,1],repeat=3):
        s=Q(0)
        for m in product(range(-3,4),repeat=3):
            if not any(m):continue
            d2=0
            for i,j in zip(bits,m):
                left=4*j+i
                d2+=min(abs(left),abs(left+1))**2
            assert d2>=4
            s+=decay(Q(157,100)*root(d2)[0])[1]
        high=max(high,s)
    # From shell 4, each successive term is below half the last.
    assert 4*decay(6)[1]<1
    with_tail=high+2*(24*4**2+2)*decay(Q(314*7,100))[1]
    print('second image bound x10:',10*with_tail)
    assert 10*with_tail<1

def overlap():
    duration=Q(15,100)
    start=Q(87,1000)
    B=Q(364,100)
    steps=128
    step=duration/steps
    integral={}
    for n in range(1,49):
        # On each subinterval keep the exponential at the left, integrate x exactly.
        area=sum(decay((n+2)*(start+j*step))[1]*(2*j+1)*step**2/2 for j in range(steps))
        integral[n]=2*n*root(n)[1]*area
    for j in range(17,25):
        a,b=Q(j,5),Q(j+1,5)
        late=((b*b+(5-b)**2)/(8*B)+B/4000000)**2
        worst=None
        for n in range(1,49):
            growth=b*root(n)[1]*(1-decay(late*n)[0])/n
            required=4*B*(root(duration)[0]-B/3800000)*decay(growth)[0]
            available=Q(1,2)*(5-a)**2*(1+b*integral[n])
            row=((required-available)*1000000//1,n)
            if worst is None or row<worst:worst=row
        print('band',a,b,'gap >=',worst[0],'/ 1000000, at',worst[1])
        assert worst[0]>0

def dot(x,y):return sum(a*b for a,b in zip(x,y))
def cross(x,y):return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))
def triads():
    gen=Random(501)
    def triple():return tuple(gen.randint(-9,9) for _ in range(3))
    count=0
    for _ in range(4096):
        p,q=triple(),triple()
        k=(p,q,tuple(-a-b for a,b in zip(p,q)))
        u=tuple(cross(a,triple()) for a in k)
        if not all(map(any,u)):continue
        strain=[[[a[i]*v[j]+v[i]*a[j] for j in range(3)] for i in range(3)] for a,v in zip(k,u)]
        trace=sum(strain[0][i][j]*strain[1][j][h]*strain[2][h][i] for i,j,h in product(range(3),repeat=3))
        euler=-sum(dot(k[h],k[h])*dot(k[j],u[i])*dot(u[j],u[h]) for i,j,h in permutations(range(3)))
        assert trace==euler
        product_sq=1
        for a,v in zip(k,u):product_sq*=dot(a,a)*dot(v,v)
        assert trace**2<=product_sq
        count+=1
    print('nonzero real triad checks',count)
if __name__=='__main__':
    images()
    overlap()
    triads()
