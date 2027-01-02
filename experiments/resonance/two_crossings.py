"""Integer and rational bounds for the complete signed two-crossing coefficient."""
from fractions import Fraction as Q
import numpy as np
from energy import majorant, up
from support import S, box, check


def frame(n, e):
    return np.array([e, np.cross(n, e), n], dtype=object).T


def geometry(side):
    s, h, d, out = np.array([[3,4,0],[-3,0,4],[3,0,4],[-3,4,0]], dtype=object)*Q(1,5)
    rot = frame(out, [0,0,1]) @ np.array([[0,-side,0],[side,0,0],[0,0,1]]) @ frame(d, [0,1,0]).T
    check(np.array_equal(rot @ rot.T, np.eye(3)) and np.array_equal(rot @ d, out))
    directions = [s,h,d,rot@s,rot@h,rot@out]
    rows = np.array([[sign, *(sign*n)] for sign,n in zip([-1,-1,1,1,1,-1],directions)],dtype=object)
    check(not rows.sum(0).any())
    return rows


def bound(side):
    rows = geometry(side)
    legs = np.array([[box(x) for x in k] for k in rows[:5]], dtype=object)
    r = S//1000
    def tt(row, width):
        # Each spatial entry for unit plus/cross coefficient norm.
        components = [max(Q(0),abs(x)-2*width) for x in row[1:]]
        tangent = [0]+[box(1-x*x).root().hi for x in components]
        return up(np.outer(np.array(tangent,dtype=object),tangent))
    waves = [tt(row,Q(1,1000)) for row in rows[:5]]
    test = tt(rows[5],Q(5,1000))
    b,margins = majorant(legs,[1,2,4,8,16],waves,r,pole_mask=7)
    src,_ = majorant(legs,[1,2,4],waves[:3],r,pole_mask=7)
    f,_ = majorant(legs,[7,8,16],[src,*waves[3:]],r,pole_mask=7)
    check(len(margins)==24)
    check(min(margins.values())*5>S)
    costs = tuple(up((t*test).sum(),2*S*S) for t in (f,b))
    check(costs[0]<117000000 and costs[1]<3240000000)
    print('two crossings side gap costs',side,Q(min(margins.values()),S),*costs)

def constants():
    from itertools import combinations
    lo,hi = Q('3.14'), Q('3.1416')
    for side in [-1,1]:
        rows = geometry(side)
        n = [v[1:]/v[0] for v in rows]
        link = sum(rows[:3])[1:]*(-1)
        for i,j in [*combinations(range(3),2), *combinations(range(3,6),2)]:
            diff = n[i]-n[j]
            check(diff@diff > (Q('1.11')+Q('.012'))**2)
        for i in (2,4):
            for sign in (-1,1):
                diff = n[i]-sign*link
                check(diff@diff > (Q('1.11')+Q('.008'))**2)
        check((n[0]-n[1])@(n[0]-n[1]) > (Q('1.63')+Q('.004'))**2)
    pair, first = Q('.27'), Q('.23')
    check(4*lo*Q('1.11')*pair**2 > 1 and 4*lo*Q('1.63')*first**2 > 1)
    check(6*lo**2*Q('.14')**2 > 1)
    check(Q('.595')**4>Q(1,8) and Q('.708')**2>Q(1,2))
    check(Q(595,292)**2*3 < 4*lo)
    check(first*pair**3/Q('.997') < Q('.0046'))
    check(pair**3/2 < Q('.010'))
    check(first*pair*Q('.14')**2 < Q('.0013'))
    check(hi*(2*hi)**5/Q('.999')**5 < 31000)
    print('pair first other retarded level tail regular normalization',first,pair,'1/2 0.0046 0.010 0.0013 31000')


def budget():
    from gravity_computer.retarded_budget import crossings
    for j in [3,4,6,10]:
        r = Q(1,10**j)
        def cost(n):
            pole = 117000000*(Q('.0092')*n+Q('.010')/2**n/r)
            return 31000*r**4*(pole+3240000000*Q('.0013')*r)
        c,n = min((cost(n),n) for n in range(60))
        result = crossings(6*4.77e18,900,float(r))
        check(abs(result.coefficient/c-1)<1e-14 and 2*n==result.levels)
        print('crossing radius levels coefficient floor gain',r,2*n,
              *(f'{x:.10g}' for x in (float(c),result.unity_j,result.smaller_gain)))
        if j==3:
            e0 = Q('3.14159')*299792458**5/(2*Q('6.67430e-11')*900)
            check(c==Q('.369234493875'))
            check(c*Q('5.895e50')**2 < 32*e0**2)
            check(c*(6*Q('4.77e18'))**2 < 32*e0**2*Q('2.357e-63'))
            print('exact coefficient',c)


if __name__=='__main__':
    for side in [-1,1]:
        bound(side)
    constants()
    budget()
