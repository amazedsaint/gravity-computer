"""Kinematic Bondi-news tests for prescribed, time-separated output slots.

All signals are real. Each dual rail uses two adjacent windows for 0 and 1.
One operand occupies one rail at unit amplitude in the clean case. The four
history coefficients occupy four further windows. This file never evolves
an incident field into an outgoing field. The target data are assigned.
"""
import numpy as np

N = 512  # Midpoint samples per shortest occupied slot.
TOL = 2e-10


def peak(x):
    return float(np.max(np.abs(x)))


def raw(n):
    """Derivative of a compact odd function, and that primitive, on (-1/2,1/2)."""
    t = (np.arange(n) + 0.5)/n - 0.5
    d = 1 - 4*t*t
    b = np.exp(1 - 1/d)
    w = 2*np.pi*np.arange(1, 6)
    phase = t[:, None]*w
    H = b[:, None]*np.sin(phase)
    h = b[:, None]*w*np.cos(phase) - (8*t/d**2)[:, None]*H
    return t, h, H


# The exact prescription uses the continuous Gram matrix. Approximate it on
# a separate mesh. The norms and moments below use other integration grids.
_, reference, _ = raw(12288)
transform = np.linalg.inv(np.linalg.cholesky(reference.T@reference/len(reference))).T


def basis(n):
    t, h, H = raw(n)
    return t, h@transform, H@transform


def projection():
    """Project a Cartesian STF basis to local 2D trace-free tensors T_i.

    q_{i,a}=n.E_i.e_a, d_A T_{i,bc}=-g_Ab q_ic-g_Ac q_ib+g_bc q_iA.
    Local frames are orthonormal. Angular derivatives are analytic.
    """
    E = np.zeros((5, 3, 3))
    E[0] = np.diag([1, -1, 0])/np.sqrt(2)
    E[1] = np.diag([1, 1, -2])/np.sqrt(6)
    for j, (a, b) in enumerate([(0, 1), (0, 2), (1, 2)], 2):
        E[j, a, b] = E[j, b, a] = 1/np.sqrt(2)
    z, weights = np.polynomial.legendre.leggauss(12)
    z = np.repeat(z, 24)
    weights = np.repeat(weights, 24)/48  # angular average
    phi = np.tile(2*np.pi*np.arange(24)/24, 12)
    s, c, l = np.sin(phi), np.cos(phi), np.sqrt(1-z*z)
    n = np.stack((l*c, l*s, z), axis=1)
    frame = np.stack((np.stack((z*c, z*s, -l), axis=1),
                      np.stack((-s, c, 0*z), axis=1)), axis=1)
    a = np.einsum('np,ipq,nq->ni', n, E, n)
    q = np.einsum('np,ipq,nbq->nib', n, E, frame)
    Id = np.eye(2)
    T = np.einsum('nap,ipq,nbq->niab', frame, E, frame) + 0.5*a[:, :, None, None]*Id
    dT = (-np.einsum('ab,nic->niabc', Id, q)
          -np.einsum('ac,nib->niabc', Id, q)
          +np.einsum('bc,nia->niabc', Id, q))
    TT = np.einsum('niab,njab->nij', T, T)
    assert peak(np.trace(TT, axis1=1, axis2=2)-2) < TOL
    assert peak(np.einsum('niaac->nic', dT) + 2*q) < TOL
    # Angular factors for time-integrated J_A = N_A - u D_A m.
    dt_t = np.einsum('niabc,njbc->naij', dT, T)
    cross = (np.einsum('nibc,njbca->naij', T, dT)
             - 6*np.einsum('nic,njca->naij', q, T))
    return n, weights, a, q, T, TT, dt_t, cross


def moments(n):
    t, h, H = basis(n)
    # The compact primitive is analytic inside each slot and zero outside.
    return (h.T@h/n, h.T@(t[:, None]*h)/n, h.T@H/n,
            h.mean(axis=0), t@h/n, H.mean(axis=0))


def ports(coeff, durations, angular, templates):
    """Angle-resolved integrated constraints for a whole ordered slot train.

    N_AB=2 sum_i T_i h_i. The mass change of an emitted unit word is -1.
    Div div T_i=6 n.E_i.n. The divergence of T_i is a gradient, so the
    linear curl-type term in the angular equation vanishes identically.
    """
    n, weights, a, q, _, TT, dt_t, cross = angular
    G, M, Q = np.zeros((3, 5, 5))
    memory, first, shear = np.zeros((3, 5))
    start = 0.0
    for x, d in zip(coeff, durations, strict=True):
        g, m, c, h, v, H = templates[d]
        t0 = start + d/2
        G += x*x*d*g
        M += x*x*d*(t0*g + d*m)
        Q += x*x*d*d*c
        memory += x*d*h
        first += x*d*(t0*h + d*v)
        shear += x*d*d*H
        start += d
    # f is 4*pi times the fluence per steradian.
    f = np.einsum('nij,ij->n', TT, G)/2
    energy = float(weights@f)
    momentum = (weights*f)@n
    dm = -f + 3*a@memory
    # -u D_A dot m, then the two terms quadratic in C and N.
    flux = np.einsum('naij,ij->na', dt_t, M)
    linear = -6*np.einsum('nia,i->na', q, first)
    quadratic = np.einsum('naij,ij->na', cross, Q)
    dJ = flux + linear + quadratic
    expected = np.dot(coeff**2, durations)
    residuals = np.array([abs(energy-expected), peak(f-expected),
                          peak(momentum), peak(dm+expected), peak(dJ),
                          peak(memory), peak(first), peak(shear), peak(Q)])
    return energy, f, residuals


def examples(k):
    """Eight actual mode outputs, then eight separate controls."""
    from modes import forward, letter
    for a in (0,1):
        for b in (0,1):
            for x,y,p,q in [(1.,1.,0.,0.),(.9,1.1,-.05,.05)]:
                h=np.r_[letter(a,x,p),letter(b,y,q)]
                o,g=forward(h,k)
                yield h, np.r_[o,o,g]
    rng = np.random.default_rng(283)
    for j in range(8):
        if j < 4:
            a, b = divmod(j, 2)
            inputs = np.r_[np.eye(2)[a], np.eye(2)[b]]
            y = np.eye(2)[1-a*b]
            outputs = np.r_[y, y]
            code = np.eye(4)[j]
        else:
            # Arbitrary rail contamination and relative signs, including
            # unrelated left/right outputs to avoid relying on symmetry.
            x = rng.normal(size=(4, 2))
            x /= np.linalg.norm(x, axis=1, keepdims=True)
            inputs, outputs = x[:2].ravel(), x[2:].ravel()
            code = rng.normal(size=4)
            code /= np.linalg.norm(code)
        rem = inputs@inputs - outputs@outputs/k
        yield inputs, np.r_[outputs, np.sqrt(rem)*code]


def readout(k, angular, target):
    """Synthesize both polarization traces on one ray and recover all slots.

    The receiver knows the frame, timing and templates. It has no access
    to the coefficients when projecting the sampled data. The local
    polarization energy divided by eight equals one in unit duration.
    """
    _, _, _, _, T, _, _, _ = angular
    T0 = T[111].reshape(5, 4)
    fast = 2*basis(N)[1]@T0
    slow = 2*basis(k*N)[1]@T0
    slots = [fast]*4 + [slow]*4
    samples = np.concatenate([w*target[i] for i, w in enumerate(slots)])
    duration = np.array([1/k]*4 + [1.]*4)
    energy = np.sum(samples*samples)/(8*k*N)
    recovered = []
    start = 0
    for w, d in zip(slots, duration, strict=True):
        part = samples[start:start+len(w)]
        recovered.append(np.sum(part*w)/(8*k*N*d))
        start += len(w)
    return max(peak(np.array(recovered)-target), abs(energy-np.dot(target**2,duration)))


def overlap_control(k, angular):
    """Deliberately delay one of two adjacent pulses into its neighbor."""
    W = 2*basis(N)[1]@angular[4][111].reshape(5, 4)
    shift = N//4
    received = np.zeros((2*N, 4))
    received[shift:shift+N] += W
    received[N:] += W
    amps = np.array([np.sum(received[:N]*W), np.sum(received[N:]*W)])/(8*N)
    delta_E = np.sum(received**2)/(8*N*k) - 2/k
    # This is a single-ray proxy, not an integral over the sphere.
    return amps, delta_E


def main():
    angular = projection()
    print("Prescribed Bondi data. Disjoint dual rails and four later history slots.")
    print("288 directions, 512 samples per shortest slot. No bulk evolution.")
    print("time Gram error, odd first product moment, h-H cross term")
    G, M, Q, *_ = moments(N)
    print(peak(G-np.eye(5)), peak(M), peak(Q))
    assert max(peak(G-np.eye(5)), peak(M), peak(Q)) < TOL
    print("k cases energy angular momentum_xyz mass angular_J memory first shear hH"
          " energy_balance local_fluence_balance matched_trace")
    for k in (4, 8, 16, 64):
        dur = np.array([1/k]*4 + [1.]*4)
        templates = {1/k: moments(N), 1.: moments(N*k)}
        worst = np.zeros(12)
        count = 0
        for inputs, target in examples(k):
            ei, fi, ri = ports(inputs, np.ones(4), angular, templates)
            eo, fo, ro = ports(target, dur, angular, templates)
            checks = np.r_[np.maximum(ri, ro), abs(ei-eo), peak(fi-fo),
                           readout(k, angular, target)]
            worst = np.maximum(worst, checks)
            count += 1
        assert count == 16 and peak(worst) < TOL
        print(k, count, *(f"{v:.3e}" for v in worst))
    amps, mismatch = overlap_control(8, angular)
    print("Overlap control at k=8. First slot delayed 1/4 of its duration.")
    print("Matched coefficients vs [1,1]", amps, "single-ray energy offset", mismatch)
    assert peak(amps-1) > .01 and abs(mismatch) > 1e-6
    print("Boundary tests passed.")


if __name__ == "__main__":
    main()
