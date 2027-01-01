"""Reflection tests for four disjoint launches. No time evolution or decoder fit."""
from itertools import product
from math import cos, sin, sqrt

import numpy as np

from constraints import newton
from evolution import load_row
from receiver import factory, packet


THETA, EPS, ETA = .00285, .01, -.00019665
C, S, K = cos(THETA), sin(THETA), EPS*ETA
REFLECT = (1,1,-1)
ROTATE = (1,-1,-1)
SIGNS = (1,-1)


def norm(t):
    return float(np.sqrt(np.sum(t*t)))


def action(t, signs):
    """Active pushforward on a centered grid of covariant spatial tensors."""
    coordinates = tuple(slice(None,None,s) for s in signs)
    return t[coordinates]*np.outer(signs,signs)


def transform_state(u, signs):
    """Same transformation on the ten symmetric metric entries and velocities."""
    parity = np.outer((1,*signs),(1,*signs))[np.triu_indices(4)]
    coordinates = tuple(slice(None,None,s) for s in signs)
    return u[(slice(None),)+coordinates]*np.tile(parity,2)[:,None,None,None]


def compare(x,y):
    assert np.max(np.abs(x-y)) < 2e-12


def data_fields(x,y,z):
    bits = factory(THETA,1,EPS,ETA,0,"none")
    left,right = bits(x,y,z)
    # Drop exactly the components that obstruct reflection parity.
    left0 = packet(x+1.5,y,z,C,0,K)
    right0 = packet(x-1.5,y,z,0,C,0)
    return left,right,left0,right0


def sizes(n):
    axis = (np.arange(2*n)+.5)/n-1
    x,y,z = np.ix_(axis,axis,axis)
    left,_,left0,_ = data_fields(x-1.5,y,z)
    _,right,_,right0 = data_fields(x+1.5,y,z)
    D,R,Z = (packet(x,y,z,*p) for p in np.eye(3))
    compare(left,C*D+S*R+K*Z)
    compare(right,-S*D+C*R+K*Z)
    for tensor,parity in ((D,-1),(R,1),(Z,-1),(left0,-1),(right0,1)):
        compare(action(tensor,REFLECT),parity*tensor)
        compare(action(tensor,ROTATE),tensor)
    # The delayed receiver uses a half-width copy of the left input.
    # Match its actual translated factory call and its open-ball mask.
    width = .5
    mask = x*x+y*y+z*z < width**2
    child = factory(THETA,1,EPS,ETA,0,"none")(x/width-1.5,y/width,z/width)[0]/width
    odd = (child-action(child,REFLECT))/2
    even = (child+action(child,REFLECT))/2
    compare(odd,packet(x/width,y/width,z/width,C,0,K)/width)
    compare(even,packet(x/width,y/width,z/width,0,S,0)/width)
    compare(action(odd,REFLECT),-odd)
    compare(action(child,ROTATE),child)
    alpha = norm(odd[mask])/norm(child[mask])
    assert .99999593 < alpha < 1
    # Midpoint of the two allowable target centers attains the two-row bound.
    compare(norm((-even+child)[mask])/norm(child[mask]),alpha)
    compare(norm((-even+action(child,REFLECT))[mask])/norm(child[mask]),alpha)

    scales = np.array([norm(D),norm(R),norm(Z)])
    assert abs(scales[0]/scales[2]-1) < 2e-13
    for a,b in ((D,R),(D,Z),(R,Z)):
        assert abs(np.sum(a*b))/(norm(a)*norm(b)) < 1e-13
    dl,dr = norm(left-left0)/norm(left), norm(right-right0)/norm(right)
    compare(np.array([dl,dr]),np.array([abs(S)*norm(R)/norm(left),
            sqrt(S*S+K*K)*norm(D)/norm(right)]))
    compare(norm(action(left,REFLECT)+left)/norm(left),2*dl)
    compare(norm(action(right,REFLECT)-right)/norm(right),2*dr)
    assert max(dl,dr) < .0029

    # Equal D pump phases allow proper diagonal rotations only. If x is
    # reversed the two dissimilar data shapes would have to be exchanged.
    swaps = []
    for sy in SIGNS:
        for sign in SIGNS:
            image = action(left,(-1,sy,-sy))
            swaps.append(norm(image-sign*right)/(norm(left)+norm(right)))
    assert min(swaps)>.70
    print(n, "relative changes L, B", dl,dr,"equal-phase swap lower bound",min(swaps),
          "child odd fraction",alpha,"minimum directional gain",(alpha-.064)/max(dl,dr))


def completed():
    """Full spatially varying Cauchy data at p=3, n=8, D=1.25."""
    n, p, distance = 8, 3, 1.25
    shape = (5*n,2*n,4*n)
    axes = [(np.arange(m)+.5-m/2)/n for m in shape]
    x,y,z = np.ix_(*axes)
    _,_,left,right = data_fields(x,y,z)
    minus,plus = [2*p*packet(2*x,2*y,2*(z-offset),1,0,0)
                  for offset in (-distance,distance)]
    L,R = EPS*left,EPS*right
    compare(action(minus,REFLECT),-plus)
    compare(action(plus,REFLECT),-minus)
    compare(action(minus,ROTATE),plus)
    compare(action(plus,ROTATE),minus)
    power = np.sum((L+R+minus+plus)**2,axis=(-1,-2))
    assert np.max(sum(np.any(T!=0,axis=(-2,-1)) for T in (L,R,minus,plus)))<=1
    green = newton(shape,1/n)
    psi = np.ones_like(power)
    for _ in range(120):
        delta = 1+green(power*psi**-7)-psi
        if np.max(abs(delta))<3e-15:
            break
        psi += .7*delta
    else:
        raise ArithmeticError("constraint solve did not converge")
    metric = psi**4-1
    def fields(a,b,c,d):
        u = np.zeros((20,)+shape)
        P = a*L+b*R+c*minus+d*plus
        compare(np.sum(P*P,axis=(-1,-2)),power)
        load_row(u,metric,(slice(None),)*3,P,np.zeros_like(P),1,1,1,1/n)
        return u

    for a,b,c,d in product(SIGNS, repeat=4):
        state = fields(a,b,c,d)
        compare(transform_state(state,REFLECT), fields(-a,b,-d,-c))
        compare(transform_state(state,ROTATE), fields(a,b,d,c))
        if c==-d and b==1:
            target = lambda x: (-1-x-b+x*b)/2
            assert target(a)==target(-a)==-1
    print("All 16 words pass the reflection and rotation identities on completed initial data.")


if __name__=="__main__":
    for n in (8,12,16,24):
        sizes(n)
    completed()
    delta = sqrt((S*S+K*K)/(1+K*K))
    alpha = sqrt((C*C+K*K)/(1+K*K))
    print("Continuum delta, child odd fraction and minimum directional gain for error 0.064",
          delta,alpha,(alpha-.064)/delta)
