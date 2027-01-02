"""Rational checks for every rigid carry line with at least 35 stations."""
from fractions import Fraction as F
from math import factorial, isqrt
from thermal_bounds import one
from yaw_bounds import exp_lower


def frame():
    # Clear H0 and check a polynomial identity of degree at most five.
    c = [F(-1525,2359296), F(73675,73728), F(-525,256), F(25,24)]
    a,b = F(6100,9437184),F(989,9437184)
    for s in range(6):
        e = s*s+F(s,20)+F(1,100)
        assert s**4==(a*s+b)*(1+s)**4+e*sum(x*(1+s)**(3-i) for i,x in enumerate(c))
    def tail(t,coeff,a,b):
        # sqrt(.009375) > .0968
        height = a*a+(b-a/40)**2/F('.009375')
        bound = F(1+isqrt(int(height*10**24)),10**12)
        assert bound**2>height
        return 40*bound/exp_lower(F(t,40))+sum(
            abs(x)*sum(F(t**i,factorial(i)) for i in range(n+1))
            for n,x in enumerate(coeff))/exp_lower(F(t))
    alpha,mu,nu = F('.000875'),F('.000805'),F('.000070')
    z = alpha*F('5.14')*F('1.28')
    h = F('5.14')/(1-z)
    pos = tail(17,c,a,b)+F('1.415')*h*z
    vel = tail(33,[y-x for x,y in zip(c,c[1:]+[0])],b-a/20,-a/100)+h*z
    assert c[0]+a==0
    assert pos<F('.072') and vel<F('.033') and F('1.415')*h<F('7.32') and h<F('5.18')
    m = F('.000348')
    eps = h*nu*F('2.28')*m
    assert eps<F('3e-7')
    def response(norm,tail):
        peak = mu*norm*F('.394')/(1-eps)
        late = mu*(F('.786')*tail+norm*F('.00044'))+eps*peak
        return peak,late
    peak,late = response(F('7.32'),F('.072'))
    rate,end = response(F('5.18'),F('.033'))
    d = F('.0001')
    l = 1-d
    mismatch = m*late+peak*(2*d*(2+16*l)/l+(2+d)*d*(1+16*l)/l**2)/exp_lower(16*l)
    assert mismatch<F('18e-9') and late<F('.000050')
    print('line tails peak late mismatch',*(f'{float(t):.9g}' for t in (pos,vel,peak,late,mismatch)))
    return late, rate, end


def mechanics():
    torque = extra = 0
    for j in range(1,35):
        r2 = (F(j,4)-F('.1'))**2+F(1,16)
        r = F(isqrt(int(r2*10**16)),10**8)
        torque += F('.1')/r2
        extra += F('.02')/(r2*r)
    # d_j >= .24j for j>=35. Integrate decreasing majorants from 34.
    torque += F('.1')/(F('.24')**2*34)
    extra += F('.02')/(2*F('.24')**3*34**2)
    tau = 532+8*F('66.743')*torque
    slope = 2950+8*F('66.743')*(torque+extra)
    assert tau<1800 and slope<4800
    late,rate,end = frame()
    b,k = F('97.23'),10**7
    assert F('.00025001')+F(1800,k)<F('.00044')
    def decay(t):
        return (1+t)/exp_lower(F(t))
    neutral = late+F('.4')*decay(17)+(1800+F('1.15')*b)/k+F('1e-6')
    held = late+F('.8')*decay(34)+F('.00044')+F('1e-6')
    assert neutral<F('.0003') and held<F('.0005')
    # Before pointing, include reference mismatch but no measurement allocation.
    cost = F('1.87')+F('.27')+4800*F('.0003')+F('.15')*b
    cost += (1800+4*b)*decay(16)+F('.4')*k*decay(33)
    gap = 1-cost/b-F('.02')-F('.075')
    assert gap>F('.695')
    wheel = end+2/exp_lower(F(1))*(1800+F('.15')*b)/k+F('.4')*33/exp_lower(F(33))
    rates = [x*10**6/F('47.95') for x in (wheel,end+rate*F('.000348'))]
    assert max(rates)<F('3.27')
    print('line torque slope neutral held gap speeds',*(f'{float(t):.9g}' for t in
          (tau,slope,neutral,held,gap,*rates)))


def guards():
    # Use Q = diag(d) + m uu^T. Multiply out the yaw terms before bounding m.
    m, nm, w = F('.000023'),F('.000805'),F('1.0001')
    scale = F('1.380649e-23')*300/F('1e-5')
    def moments(d,f):
        # Q X Q diagonal with X = L, C or C diag(d) C.
        def diag(x,total):
            return x*d*(d+2*m)+m*total
        total = nm*F(25,23)
        spring = diag(f*f/d,w*w*total+F('.01'))
        drag = diag(2*f/d,2*w*total+F('.05'))
        drift = spring+diag(4*f*f/d,4*w*w*total)+m*(2*f+2*w*total+F('.05'))**2
        return (scale*(d+m),2*scale*drag,scale*drift)
    caps = [F('4.8e-15'),F('1.92e-14'),F('2.4e-14')]
    for row in [moments(F(1),F(1)),moments(F('11.5'),w)]:
        assert all(x<y for x,y in zip(row,caps))
    # Position, continuous speed, and photon failure per read.
    rice = one(F('10.13'),1)
    speed = 32*F('7.415')/sum(F(72)**i/factorial(i) for i in range(181))
    photons = F('1.6e-25')*4792/25000
    risk = rice+speed+photons
    assert risk<F('2.28e-23') and one(F(30),1)<F('1e-120')
    print('line read risk terms and sum',*(f'{float(t):.9g}' for t in (rice,speed,photons,risk)))


if __name__=='__main__':
    mechanics()
    guards()
