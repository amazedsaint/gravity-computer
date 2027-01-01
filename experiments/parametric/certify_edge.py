"""Integer interval lower sum for the ideal order-64 pulse error at gate 78.

Run from the repository root with python3 experiments/parametric/certify_edge.py.
The netlist supplies only expression IDs and exact Boolean labels.
"""
from math import factorial, isqrt

from independent_adder import topology


Q = 10**15  # Stored endpoints are integers in multiples of 1/Q.


def up(x,y):
    assert y > 0
    return -(-x//y)


def root(x):
    """Square root of x/Q."""
    a = isqrt(x*Q)
    return a,a+1


def exponential(x):
    assert 0 <= x <= 5*Q
    # Degree 48 with positive tail <= 2*5^49/49!.
    assert 2*Q*5**49 < factorial(49)
    a = b = Q
    for j in range(48,0,-1):
        a = Q + a*x//(j*Q)
        b = Q + up(b*x,j*Q)
    return a,b+1


def cosh_sinhc(w,delta=0):
    """Enclose cosh(sqrt(x)) and sinhc(sqrt(x)) for x in [w,w+delta]/Q."""
    assert 0 <= w <= w+delta <= 4*Q
    # Degree 11 in w/Q. Both positive tails <= 2*4^12/24! < 1/Q.
    a = b = c = d = Q
    for j in range(22,0,-2):
        m = (j-1)*j*Q
        n = (j+1)*j*Q
        a,b = Q + a*w//m, Q + up(b*(w+delta),m)
        c,d = Q + c*w//n, Q + up(d*(w+delta),n)
    return a,b+1,c,d+1


def settings():
    """Enclose exact pumps and lengths and their stated decimal values."""
    assert 2*Q*4**12 < factorial(24)
    r,s = root(2*Q)
    h,k = root(3*Q)
    lo,hi = 619345951139540,619345951139560
    # exp((1-x²)sqrt(1+x²)/(2x)) compared with x+sqrt(1+x²)
    z = root(Q + lo*lo//Q)[0]
    assert exponential((Q*Q-lo*lo)*z//(2*lo*Q))[0] > lo+root(Q + up(lo*lo,Q))[1]
    z = root(Q + up(hi*hi,Q))[1]
    assert exponential(up((Q*Q-hi*hi)*z,2*hi*Q))[1] < hi+root(Q + hi*hi//Q)[0]

    t1 = (1140518994451000,1140518994452000)
    t2 = (2111266454719000,2111266454720000)
    t3 = (1246450480280000,1246450480281000)
    b2 = (291962481300000,291962481301000)
    # cosh(t1/sqrt(3)) = sqrt(3/2), cosh(t3*sqrt(2)) = 3
    assert cosh_sinhc(up(t1[0]**2,3*Q))[1] < root(3*Q//2)[0]
    assert cosh_sinhc(t1[1]**2//(3*Q))[0] > root(3*Q//2)[1]
    assert cosh_sinhc(up(2*t3[0]**2,Q))[1] < 3*Q
    assert cosh_sinhc(2*t3[1]**2//Q)[0] > 3*Q
    # b2=lambda*sqrt(2)/3, t2=(1-lambda²)/b2 by stationarity.
    bl,bu = lo*r//(3*Q),up(hi*s,3*Q)
    assert b2[0] <= bl <= bu <= b2[1]
    assert t2[0] <= (Q*Q-hi*hi)//bu and up(Q*Q-lo*lo,bl) <= t2[1]
    return (h,k),(r,s),(((0,0),t1),(b2,t2),((4*Q//3,up(4*Q,3)),t3))


def positive(x,y,v0,v1):
    """Enclose u / D(u,v) for x<=u<=y, v0<=v<=v1, all in fixed units."""
    assert 0 <= x <= y and 0 <= v0 <= v1 < Q

    def denominator(u,v):
        w = (u*u + v*v)//Q
        a,b,g,h = cosh_sinhc(w,1)
        return a-up(v*h,Q), b-v*g//Q, g,h

    # The minimum at v0 occurs at an endpoint of [x,y] by unimodality.
    _,dx,_,_ = denominator(x,v0)
    _,dy,_,_ = denominator(y,v0)
    low = min(x*Q//dx, y*Q//dy)
    # If D-u D_u >= 0 at y the maximum for v1 is attained at y.
    a,_,_,g = denominator(y,v1)
    if a*Q*Q >= y*y*g:
        return low,up(y*Q,a)
    c,d,g,_ = denominator(x,v1)
    if d*3*Q**3 <= x*x*g*(3*Q-v1):
        return low,up(x*Q,c)
    # Safe fallback at an unresolved stationary point. D is increasing in u.
    return low,up(y*Q,c)


def section(a,b,p,q,pump,length):
    x,y = length
    v0 = p*pump[0]*x//(Q*Q)
    v1 = up(q*pump[1]*y,Q*Q)
    def part(l,r):
        lo,hi = positive(l*x//Q,up(r*y,Q),v0,v1)
        return lo*Q//y,up(hi*Q,x)
    if a >= 0:
        return part(a,b)
    if b <= 0:
        lo,hi = part(-b,-a)
        return -hi,-lo
    return -part(0,-a)[1],part(0,b)[1]


def divide(a,b,den):
    x,y = den
    return a*Q//(y if a >= 0 else x),up(b*Q,x if b >= 0 else y)


def profile(t):
    # t is an endpoint of the selected positive-time interval.
    x = y = t
    for _ in range(6):
        x,y = x*x//Q,up(y*y,Q)
    return Q*Q//exponential(y)[1],up(Q*Q,exponential(x)[0])


def certificate(count=1800):
    tree,_,pairs,trace,labels,_ = topology(4)
    rows = [i for i,(x,y) in enumerate(pairs) if x+y == 16 and x%2]
    assert len(rows) == 8 and all(labels[i,77] == 1 for i in rows)
    ids = {int(trace[i,77]) for i in rows}
    assert len(ids) == 1
    target = ids.pop()
    needed = {target}
    for i in range(target,1,-1):
        if i in needed:
            needed.update(tree[i])
    ops = sorted(needed - {0,1})
    assert len(ops) == 32
    print("Ordered odd pairs summing to 16",len(rows),"gate",78,"ancestor gates including self",len(ops))
    combiner,splitter,stages = settings()
    total = 0
    # Positive half only. The profiles are even.
    start,end = 990*Q//1000,1025*Q//1000
    left = start
    q = profile(left)[1]
    for j in range(1,count+1):
        right = start + (end-start)*j//count
        p,next_q = profile(right)
        f = {0:(p,q),1:(-q,-p)}
        for i in ops:
            u,v = tree[i]
            a,b = f[u]
            c,d = f[v]
            x,y = divide(-b-d-q,-a-c-p,combiner)
            for pump,length in stages:
                x,y = section(x,y,p,q,pump,length)
            f[i] = divide(x,y,splitter)
        x,y = f[target]
        minimum = max(0,p-y,x-q)
        total += (right-left)*minimum**2
        left,q = right,next_q
    # Integral of T^2 on [0,infinity) <= 1 - 6/455 + 1/896 < 988/1000.
    assert sum(2**j*(120//factorial(j)) for j in range(6)) > 7*120
    assert 1000*(455*896 - 6*896 + 455) < 988*455*896
    lower = isqrt((1000*total*10**18)//(988*Q**3))
    print("Time bins",count,"positive half squared defect lower bound in trillionths",
          total*10**12//Q**3)
    print("Relative L2 error lower bound in billionths",lower,flush=True)
    assert lower > 64000000
    if count == 1800:
        assert lower >= 64266613 and total*10**12//Q**3 >= 4080635205


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificate()
