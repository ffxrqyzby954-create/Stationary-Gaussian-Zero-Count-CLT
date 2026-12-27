"""Finite checks for the Gaussian zero-count paper. Python 3."""
from math import pi,cos,sin,erf,sqrt,exp,asin,copysign
from random import Random
rng=Random(212)
phi=lambda x:exp(-x*x/2)/sqrt(2*pi)
def jets(u,v):
    mv=phi(u)*erf(v/sqrt(2))
    m=2*phi(u)*phi(v)+v*mv
    return m,mv,-u*mv
for amp in [0,.1,.7,1,3,10,30,55]:
    n=4096
    def fun(t):return jets(amp*cos(t),-amp*sin(t))
    assert abs(sum(fun(2*pi*k/n)[0] for k in range(n))/n-1/pi)<2e-12
    for _ in range(600):
        t=rng.uniform(-pi,pi)
        u,v=amp*cos(t),-amp*sin(t)
        eps=1e-6
        m,mv,muv=fun(t)
        hi=fun(t+eps)
        lo=fun(t-eps)
        assert abs((hi[1]-lo[1])/(2*eps)+u*m)<2e-6
        assert abs((u*u-1)*m-(hi[2]-lo[2])/(2*eps)+2*phi(u)*phi(v))<2e-6
print('Period integrals and 4800 derivative checks')
Phi=lambda u:sqrt(1-u*u)+u*asin(u)
for _ in range(40000):
    x,y=rng.uniform(-10,10),rng.uniform(-10,10)
    w=x*x-1
    v=y*y-1
    factor=copysign(sqrt(abs(w*v)),w) if w*v>0 else 0
    assert abs(x*y-1-factor)<=.5*(abs(w-v)+(x-y)**2)+1e-11
    x,u=rng.uniform(-.999,.999),rng.uniform(-.999,.999)
    if abs(x-u)<.0001:
        continue
    d=abs(x-u)
    rem=Phi(u)-Phi(x)-(u-x)*asin(x)
    assert .2<rem*sqrt(1-x*x+d)/(d*d)<5
print('40000 operator and tangent-remainder trials passed')
