"""Rational guards on a chain of critically damped torsional mounts."""
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer import dither
from thermal_bounds import one
from yaw_bounds import exp_lower


def loads():
    # Add thick support shells to the uniform wheel+bob estimate in line_bounds.
    mass = F('.023')*F(5,2)*(F('.10')**3-F('.08')**3)/(F('.10')**5-F('.08')**5)
    a = 0
    for j in range(1,101):
        r2 = (F(j,4)-F('.1'))**2+F('.75')**2
        r = F(isqrt(int(r2*10**16)),10**8)
        a += F('.1')/r2+F('.02')/(r2*r)
    a += F('.1')/(F('.249')**2*100)+F('.02')/(2*F('.249')**3*100**2)
    cost = 4*mass*F('66.743')*a
    # Every multiple of pi/4 has zero torque by reflection.
    assert 1800+F('.393')*cost<2220 and 4800+cost<5900
    print('mount shell kg slope',f'{float(mass):.10g}',f'{float(cost):.10g}')


def ballast():
    # Optional coaxial rotor ballast, accounted for as an external disturbance.
    remaining = F('.023')-2*F('.1')**2-F(2,5)*2*F('.02')**2
    mass = remaining*F(5,2)*(F('.10')**3-F('.08')**3)/(F('.10')**5-F('.08')**5)
    h = F('.75')
    assert 0<mass<F('.5')
    tau = 4*F('66.743')*F('.5')*F('.1')**4*4/(1-F('.1')/h)**2*8/(3*h**4)
    assert tau<F('.60')
    print('rotor ballast inertia mass torque',*(f'{float(x):.10g}' for x in (remaining,mass,tau)))


def forced(ext=F(".00001")):
    # Norms on unweighted and exponentially weighted measures.
    lo,hi = F('.9999'),F('1.0001')
    rho = F(2,23)
    assert 2/(100*exp_lower(F(1)))<F('.00736')
    assert 1+2/exp_lower(F(2))<F('1.28')
    small = F(2000,10000)+F('.00736')*6*hi*(1+rho)
    q = F('99.5')
    m = lo-F('.5')
    sd = 1/q+100/q**2
    sa = 2*hi+3*hi**2/m+hi**3/m**2
    c = 1+2*hi/m+hi**2/m**2
    weighted = 2000/q**2+sd*sa*(1+rho)
    assert small<F('.25') and weighted<F('.47') and c<F('9.01') and sd<F('.0202')
    # Allow an independent external torque on each mount, in units of K.
    g,b,k = F('.000222'),F('97.23'),10**7
    assert 0<=ext<=F('.00002')
    assert F('.3927')+F('.00025001')+g<F('.394')
    peak = (g+ext+F('2.28')*F('.394'))/(10000*(1-small))
    mismatch = F('2.28')*F('.000348')*peak
    assert peak<F('.000120') and mismatch<F('.02')*b/k
    print('mount masses peak mismatch',*(f'{float(x):.10g}' for x in (small,weighted,peak,mismatch)))
    def tail(t):
        return (1+t)/exp_lower(F(t))
    neutral = F('1.28')*peak+F('.4')*tail(17)+g+F('1.15')*b/k+F('1e-6')
    held = F('1.28')*peak+F('.8')*tail(34)+g+F('.00025001')+F('1e-6')
    assert neutral<F('.0004') and held<F('.00065')
    loss = F('1.87')+F('.27')+5900*F('.0004')+F('.15')*b
    loss += (2220+4*b)*tail(16)+F('.4')*k*tail(33)
    gap = 1-loss/b-F('.095')
    assert gap>F('.7086')
    old = c*sd/(1-weighted)*(g+ext+c*F('.786'))/exp_lower(F('16.5'))
    late = F('2.28')*F('.00736')/(1-small)*(g+ext+F('2.28')*F('.00048'))+old
    total = late+2/exp_lower(F(1))*(g+F('.15')*b/k)+F('.4')*33/exp_lower(F(33))
    speed = total*10**6/F('47.95')
    assert speed<F('4.3')
    print('mount neutral held gap velocity',*(f'{float(x):.10g}' for x in (neutral,held,gap,speed)))


def thermal():
    a = F('1.380649e-23')*300/F('1e-5')
    # Absolute entries of one inverse mass block and local spring/drag
    # diagonals. Off-diagonal springs drop out in the single-site variance.
    q = [[2,1,1],[1,F('12.5'),1],[1,1,1]]
    w = F('1.0001')
    l = [1,F(2,23)*w*w,11000]
    c = [2,F(4,23)*w,200]
    caps = [F('5.2e-15'),F('1.91e-13'),F('2.3e-11')]
    for i in (0,1):
        row = q[i]
        velocity = a*row[i]
        noise = 2*a*sum(x*x*y for x,y in zip(row,c))
        drift = a*(sum(x*x*y for x,y in zip(row,l))+
                   sum(x*y*c[j]*c[k]*q[j][k] for j,x in enumerate(row) for k,y in enumerate(row)))
        assert all(t<u for t,u in zip((velocity,noise,drift),caps))
    d = F(1,512)
    roots = [F('7.22e-8'),F('1.94e-8'),F('1.33e-8')]
    assert all(x*x>y for x,y in zip(roots,(caps[0],d*caps[1],2*d*d*caps[2])))
    rate = 12*sum(roots)*10**6/F('47.95')
    speed = 1024*F('7.415')/sum(F(72)**j/factorial(j) for j in range(181))
    prob = one(F('10.13'),1)+speed+F('1.6e-25')*4792/25000
    assert rate<F('.030') and prob<F('2.28e-23')
    assert a*F('1.0001')*30**2<F('1e-6')**2 and 2*one(F(30),1)<F('1e-120')
    print('mount thermal rate speed risk',*(f'{float(x):.10g}' for x in (rate,speed,prob)))


if __name__=='__main__':
    loads()
    ballast()
    forced()
    thermal()
    for k,z in [(.1,1.),(.00001,.02)]:
        for f in [.001,.005,.01,.1]:
            u = dither(f,k,z)
            print('dither',k,z,f,*(f'{x:.9g}' for x in (u.plate_urad,u.leakage_nrad,u.phase_rad)))
