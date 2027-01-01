"""A reversible, driven mode comparator. No Einstein equations in this model."""
from fractions import Fraction as Q
from itertools import product
import random


def rotate(x,y,g):
    """Return both signal modes, outgoing controls, phase reference and residual.
    Amplitudes are in units of one launch. g sets the reference and pump.
    The input pump amplitude is sqrt(2)*g. The residual uses the same units.
    """
    u,v=x*g,y*g
    f=(u*v-u-v-1)/2
    c,s=(1-f*f)/(1+f*f),2*f/(1+f*f)
    return g*s,g*s,(x,y,g,g*c)


def undo(left,right,record):
    x,y,g,rest=record
    u,v=x*g,y*g
    f=(u*v-u-v-1)/2
    c,s=(1-f*f)/(1+f*f),2*f/(1+f*f)
    q=(left+right)/2
    return (x,y,g,c*rest+s*q,c*q-s*rest,(left-right)/2)


def target(a,b):
    return 1 if a<0 and b<0 else -1


def cascade(a,b,l,r,g):
    p,q,record=rotate(a,b,g)
    u,_,_=rotate(p,l,g)
    v,_,_=rotate(q,r,g)
    return u,v,record


def main():
    # All corners and interior grid values. No thresholds between gates.
    grid=[Q(s*x,100) for s in (-1,1) for x in range(90,111)]
    pumps=[Q(x,100) for x in range(99,102)]
    worst=Q(0)
    for x,y,g in product(grid,grid,pumps):
        l,r,rec=rotate(x,y,g)
        assert undo(l,r,rec)==(x,y,g,g,0,0)
        assert l*l+r*r+rec[0]**2+rec[1]**2+rec[2]**2+2*rec[3]**2==x*x+y*y+3*g*g
        worst=max(worst,abs(l-target(x,y)))
    assert worst<Q(64,1000)
    print('Exact rotations',len(grid)**2*len(pumps),'worst sampled error',float(worst))
    histories=set()
    for a,b,l,r in product([Q(-1),Q(1)],repeat=4):
        u,v,rec=cascade(a,b,l,r,Q(1))
        assert (u,v)==(target(target(a,b),l),target(target(a,b),r))
        if target(a,b)==-1:
            histories.add(rec)
    assert len(histories)==3
    print('Clean forks 16, distinct records at negative output',len(histories))
    # A missing signal x=0 can fall inside the detector's sign class.
    # Check full amplitudes. With the second input -1, f(0,-1)=0.
    assert rotate(Q(0),Q(-1),Q(1))[0]==0
    rng=random.Random(51032)
    err=0.
    count=0
    for _ in range(64):
        layer=[(rng.choice((-1,1))*rng.uniform(.9,1.1),None)]
        for depth in range(10):
            following=[]
            for x,expected in layer:
                y=rng.choice((-1,1))*rng.uniform(.9,1.1)
                intended=target(expected if expected is not None else x,y)
                p,q,_=rotate(x,y,rng.uniform(.99,1.01))
                err=max(err,abs(p-intended),abs(q-intended))
                following.extend([(p,intended),(q,intended)])
                count+=1
            layer=following
    assert err<.064 and count==64*1023
    print('64 depth-10 trees, gates',count,'worst sampled error',format(err,'.8f'))
    print('The records are isolated by the specified wiring. No gravity claim.')


if __name__=='__main__':
    main()
