"""Analytic cone and ghost-exclusion checks for adaptive.py."""
import numpy as np
from adaptive import resize, speeds, size
from evolution import middle


def check():
    rng = np.random.default_rng(42)
    for _ in range(100):
        a = rng.normal(size=(3,3))
        metric = a.T @ a + np.eye(3)
        shift = rng.normal(size=3)/10
        lapse = 1.5
        g = np.zeros((4,4))
        g[0,0] = 1-lapse**2+shift @ metric @ shift
        g[0,1:] = metric @ shift
        g[1:,1:] = metric-np.eye(3)
        expected = lapse*np.sqrt(np.linalg.inv(metric)[0,0])+np.array([-1,1])*shift[0]
        assert np.allclose(speeds(g[np.triu_indices(4)]),expected,atol=2e-14,rtol=0)

    parent = np.ones((20,32,32,32))
    fine = np.full((20,32,32,32),np.nan)
    fine[:,2:-2,2:-2,2:-2] = 2
    expanded = resize(fine,parent,40)
    assert np.isfinite(expanded).all()
    assert np.allclose(expanded[:,0],1)
    assert np.all(resize(expanded,parent,28)==2)
    assert size(parent,16)==48
    parent[14:] = 0
    parent[middle(parent.shape[1:],(2,2,2))] = 1
    assert size(parent,16)==36
    print("ADM cone, adaptive tags and ghost exclusion checks passed.")


if __name__ == "__main__":
    check()
