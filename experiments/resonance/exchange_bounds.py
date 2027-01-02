"""Integer complex disks and a time-series majorant for six canonical modes.

Only the selected quartic Hamiltonian is enclosed. For the independent
Einstein tensor contractions and screen convention see exchange.py.
"""
from fractions import Fraction as F
from math import isqrt

Q = 10**30
STEPS, ORDER = 64, 21
TIME = F('.2078489890999059')
STEP = TIME/STEPS
SEED = F('.68')
PUMP = F('8.005493439335382')
A = F(4913,1800)
COEFFICIENTS = ((F(42660913,19125000),-F(1253434,796875)),
                (F(28267552630913,10798012485000),F(347556341566,449917186875)),
                (-F(60940137374,14560723125),-F(3005750048,1617858125)))
EDGES = ((0,2,1,3),(0,4,1,5),(2,5,3,4))
SCALES = (F(5,4),F(5,4),F(81,10),F(1),F(7,10),F(7,10))


def disk(x=0,y=0,r=0):
    # Euclidean radius, in lattice units, padded for two floor operations.
    return (x*Q//1,y*Q//1,r*Q//1+3)


def size(x):
    return isqrt(x[0]*x[0]+x[1]*x[1])


def add(a,b):
    return a[0]+b[0],a[1]+b[1],a[2]+b[2]


def mul(a,b):
    x,y,u = a
    z,w,v = b
    r = ((size(a)+1)*v+(size(b)+1)*u+u*v)//Q+3
    return (x*z-y*w)//Q,(x*w+y*z)//Q,r


def conj(a):
    return a[0],-a[1],a[2]


ZERO = (0,0,0)


def prod(a,b):
    # Ordinary product and derivative in the real initial seed.
    return mul(a[0],b[0]),add(mul(a[1],b[0]),mul(a[0],b[1]))


def plus(a,b):
    return add(a[0],b[0]),add(a[1],b[1])


def convolution(a,b,n,star=False):
    total = (ZERO,ZERO)
    for j in range(n+1):
        z = b[n-j]
        if star:
            z = (conj(z[0]),conj(z[1]))
        total = plus(total,prod(a[j],z))
    return total


def check_rates(trimmed=False):
    # For scaled variables, coefficient sums bounded by 20, including
    # complex time continuation with independent conjugate variables.
    sums = [0]*6
    for (x,y),edge in zip(COEFFICIENTS,EDGES):
        i,j,k,l = edge
        assert i//2==k//2 and j//2==l//2
        bound = F('1.68') if i==2 else F(1)
        assert x*x+y*y <= (A*bound)**2
        for t in edge:
            weight = bound/SCALES[t]
            for index in edge:
                if index!=t:
                    weight *= SCALES[index]
            sums[t] += weight
    if trimmed:
        # Rates are x^2 - .68^2 plus the corresponding row of W.T W
        # applied to output actions, for a real constant seed x with |x|<1.
        sums[3] += 1+SEED**2+4*SCALES[3]**2+2*SCALES[5]**2
        sums[5] += 1+SEED**2+2*SCALES[3]**2+4*SCALES[5]**2
    assert max(sums)<(26 if trimmed else 20)
    print('Scaled cubic majorants',*(float(s) for s in sums))


def advance(state, bias=None):
    # Start each disk within its pair action bound, and tangent within
    # 100 times that bound. Tail uses exact invariants for the true solution.
    for i,(_,d) in enumerate(state):
        assert size(d)+1+d[2] <= Q*100*SCALES[i]
    terms = [[z] for z in state]
    pairs = [[] for _ in range(6)]
    totals = list(state)
    shifts = {3:[],5:[]}
    for n in range(ORDER):
        update = [(ZERO,ZERO)]*6
        for j,((x,y),(a,b,c,d)) in enumerate(zip(COEFFICIENTS,EDGES)):
            for k,i,l,w,z,sgn in ((2*j,a,b,c,d,1),(2*j+1,c,d,a,b,-1)):
                coef = disk(sgn*y/A,-x/A),ZERO
                pairs[k].append(prod(coef,convolution(terms[i],terms[l],n)))
                update[w] = plus(update[w],convolution(pairs[k],terms[z],n,True))
                update[z] = plus(update[z],convolution(pairs[k],terms[w],n,True))
        if bias is not None:
            for i,j in ((3,5),(5,3)):
                v = bias if n==0 else (ZERO,ZERO)
                for t,m in ((i,4),(j,2)):
                    v = plus(v,prod((disk(m),ZERO),convolution(terms[t],terms[t],n,True)))
                shifts[i].append(prod((disk(0,-1),ZERO),v))
                update[i] = plus(update[i],convolution(shifts[i],terms[i],n))
        factor = disk(STEP/(n+1)),ZERO
        for i,v in enumerate(update):
            term = prod(factor,v)
            terms[i].append(term)
            totals[i] = plus(totals[i],term)
    # y=(1-40t)^(-1/2); derivative majorized by 100*y^3.
    # At t=.02 both majorants are <1200. Use a geometric tail.
    # With self shifts use y=(1-52t)^(-1/2) and t=1/67.
    # Then 100*y^3 < 1200. The fixed seed is an extra constant variable.
    ratio = STEP*(67 if bias is not None else 50)
    rem = disk(r=9*1200*ratio**(ORDER+1)/(1-ratio))
    return [(add(z,rem),add(d,rem)) for z,d in totals]


def check(width, offset=0, trimmed=False):
    initial = [1,SEED+offset,PUMP,0,F('.7'),0]
    # The pair invariants bound each component except R1. Its stronger
    # cap follows from |S|^2+|R1|^2+|R2|^2 = |S(0)|^2.
    assert SCALES[0]**2>=1+(initial[1]+width)**2 and SCALES[1]==SCALES[0]
    assert SCALES[2]>=PUMP and SCALES[3]>=1
    assert SCALES[4]==SCALES[5]>=F('.7')
    state = [(disk(z,r=width if i==1 else 0),disk(int(i==1))) for i,z in enumerate(initial)]
    bias = None
    if trimmed:
        assert abs(initial[1])+width<=1
        bias = plus(prod(state[1],state[1]),(disk(-SEED**2),ZERO))
    for _ in range(STEPS):
        state = advance(state,bias)
    result = []
    for i in (3,5):
        z,d = state[i]
        miss = F(abs(size(z)-Q*SEED)+1+z[2],Q)
        slope = F(size(d)+1+d[2],Q)
        print('center',float(SEED+offset),'width',float(width),'slot',i,'radius, amplitude miss, slope upper',
              *(f'{float(t):.10g}' for t in (F(z[2],Q),miss,slope)))
        result.append((miss,slope))
    return result


if __name__=='__main__':
    check_rates()
    center = check(F(0))
    width = F('.034')
    cover = [check(width/4,j*width/4) for j in (-3,-1,1,3)]
    for i in range(2):
        miss = center[i][0]
        slope = max(row[i][1] for row in cover)
        print('port',i+1,'slope',float(slope),'output half-width',float(miss+slope*width))
        assert miss+slope*width < F('.02246')
