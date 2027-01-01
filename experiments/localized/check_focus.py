"""Check the expansion operator on known geometries, independently of evolution."""
import numpy as np
from focus import expansions, margins


def check():
    # The PG slice has a flat three-metric and infalling shift sqrt(2M/r) n.
    # Only use samples with stencils away from the central singularity.
    radii = (.25, .375, .5)
    horizon = .375
    errors = []
    for n in (32,64,128):
        h = 1/n
        m = n+10
        u = np.zeros((20,m,m,m))
        if n == 32:
            assert margins(u) == (1,1)
            flat = expansions(u,h,radii)
            for r,values in zip(radii,flat):
                assert np.allclose(np.array(values)*r,[2,2,-2,-2],rtol=0,atol=2e-14)
            u[4,0,0,0] = -2.
            try:
                margins(u)
            except ArithmeticError:
                pass
            else:
                raise AssertionError("indefinite slice accepted")
            u[4,0,0,0] = 0.
        pos = (np.arange(m)+.5-m/2)*h
        xyz = np.ix_(pos,pos,pos)
        R = np.sqrt(sum(x*x for x in xyz))
        u[0] = horizon/R
        for i,x in enumerate(xyz):
            u[i+1] = np.sqrt(horizon/R)*x/R
        labels = np.array(expansions(u,h,radii,rings=24))
        expected = np.array([[2*(s-np.sqrt(horizon/r))/r for s in (1,1,-1,-1)]
                             for r in radii])
        assert labels[0,1] < 0 and labels[0,3] < 0 and labels[2,0] > 0
        errors.append(np.max(abs(labels-expected)))
    print("PG maximum absolute expansion errors at n=32,64,128:",*errors)
    assert errors[0] > errors[1] > errors[2] and errors[-1] < .02


if __name__ == "__main__":
    check()
