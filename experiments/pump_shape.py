"""Check the ray integral, fixed-axis loss, and all binary paths by exact inequalities."""
from fractions import Fraction as F
from itertools import product
from math import exp, pi, sqrt
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import quad
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer import packet
from gravity_computer.shape import geometry, ROLLS, CENTERS, coupling, select, pair_norm


I = np.eye(3,dtype=object)*F(1)
TURNS = [[geometry(i,r) for i,r in enumerate(row,1)] for row in ROLLS]


def adj(a):
    return np.stack([np.cross(a[:,i],a[:,j]) for i,j in [(1,2),(2,0),(0,1)]])


def positive(q):
    assert (q==q.T).all()
    assert q[0,0]>0 and q[0,0]*q[1,1]>q[0,1]**2 and adj(q)[0]@q[:,0]>0


def advance(k,p,i):
    u,v = TURNS[p][i]
    a = I+k
    return u.T@(I+a-np.outer(a@v,a@v)/(v@a@v))@u


def certificate():
    # Work in the first frame. The three adjustable displacements cancel
    # any terminal position. Intermediate positions are partial sums.
    dets = []
    for parity in range(2):
        for word in product(range(2), repeat=3):
            m = I
            columns = []
            for j,i in enumerate(word):
                u,v = TURNS[(j+parity)%2][i]
                columns.append(m@v)
                m = m@u
            b = np.column_stack(columns)
            d = adj(b)[0]@b[:,0]
            dets.append(abs(d))
            assert d and (b@adj(b)==d*I).all()
            q = I
            for j in (1,2):
                l = b[:,:j]@adj(b)[:j,:]/d
                q = q+2*l.T@l
            positive(93*I-q)
    print("three-turn schedules",len(dets),"minimum determinant",min(dets),"bound 93")
    for parity in range(2):
        for initial,depth,bound in [(1,8,17),(93,6,12)]:
            paths = [initial*I]
            for j in range(depth):
                paths = [advance(k,(j+parity)%2,i) for k in paths for i in range(2)]
                if initial==1 or j+1==depth:
                    for q in paths:
                        positive(bound*I-q)
            print("parity initial steps paths strict bound",parity,initial,depth,len(paths),bound)


def pair():
    c = max(abs(v@u@w/(v@v)) for row in TURNS for u,v in row for _,w in row)
    assert c==F(205,221)
    a = 1-c*c
    for t,lower in [(F('.789909'),True),(F('.789910'),False)]:
        d = 2/t**2-2-a
        assert d>0 and (d*d>a*(8+a))==lower
    print("pair maximum cosine",c,"norm %.10f"%pair_norm(c))
    # Direct two-line Gaussian integral as a weighted symmetric matrix.
    for n in (64,128,256):
        x,m = np.polynomial.legendre.leggauss(n)
        x,m = 4*x,4*m
        y = x[:,None]
        b = float(c)
        t,r = (x-b*y)/sqrt(a),(y-b*x)/sqrt(a)
        kernel = np.exp(-x*x-y*y-(r*r+t*t)/2)/sqrt(pi*a)
        norm = np.linalg.eigvalsh(kernel*np.sqrt(m*m[:,None]))[-1]
        print("pair quadrature",n,"%.10f"%norm)
    assert abs(norm-pair_norm(c))<1e-11


def transport():
    worst = 0.
    for i in (1,2):
        s,d,h,r = (np.array(CENTERS[j])/85 for j in (0,1,2*i,2*i+1))
        u,_ = geometry(i)
        a,b,v = r-s,r-h,r-d
        assert abs(a@b)<1e-14 and abs(v@v-68/25)<1e-14
        rng = np.random.default_rng(320+i)
        for trial in range(15):
            m = rng.normal(size=(3,3))
            k = m.T@m+np.eye(3)
            y = rng.normal(size=3)
            t = select(k,i)
            def source(x):
                p,q,z = y+a*x,y+b*x,y+v*x
                return exp(-.5*(p@p+q@q+z@k@z))
            value = quad(source,-np.inf,np.inf,epsabs=1e-13,epsrel=1e-12)[0]
            z = u.astype(float).T@y
            predicted = sqrt(pi/(v@v))*t.peak*exp(-.5*(z@t.precision@z))
            worst = max(worst,abs(predicted-value))
    assert worst<1e-12
    print("direct ray quadrature worst absolute discrepancy %.3g"%worst)
    print("900 Hz W=1e9 h=1e-21 multiplier %.8g"%coupling(900,1e9,1e-21,1e-21))
    for word in ['1','11','12','21','22','1'*64,'2'*64,'12'*32]:
        for alternating in (False,True):
            p = packet(word,alternate=alternating)
            print("path depth alternate min_width overlap log_norm",word[:3],len(word),
                  alternating,"%.8f %.8f %.8f"%(p.widths[-1],p.round_overlap,p.log_norm_ratio))


if __name__=='__main__':
    certificate()
    pair()
    transport()
