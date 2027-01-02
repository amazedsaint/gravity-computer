"""Independent finite-chain check of a hybrid gravitational readout.

Seven rotors, all pairs and both masses on every rotor. The seven sites
are an open truncation of the line, not a periodic array. Command changes
are prescribed active operations. The optical readout is ideal, with
neither photon noise nor thermal fluctuations. No SDK routines are used.
"""
from itertools import product
from math import sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import erf

G, MASS, D, A = 6.67430e-11, 1., .2, .1
INERTIA, K = .0215, 1.e-5
TRUE = .2
BIAS = .185*G/(.2*K)
SITES = np.arange(-3, 4)
CENTERS = SITES*D
# Rotor i mass signs are consecutive. Exclude both self and rigid partner.
LEVER = np.tile([A, -A], len(SITES))
ORIGIN = np.repeat(CENTERS, 2)
SELF = ORIGIN[:, None] == ORIGIN[None, :]
WORDS = np.array(list(product((False, True), repeat=4)))


def torque(theta, gravity=True, charges=None):
    """Generalized torque from the direct 14-body accelerations."""
    s = LEVER*np.repeat(np.sin(theta), 2, axis=-1)
    c = LEVER*np.repeat(np.cos(theta), 2, axis=-1)
    x = ORIGIN + s
    dx = x[..., None, :] - x[..., :, None]
    dy = c[..., None, :] - c[..., :, None]
    r2 = dx*dx + dy*dy
    r2[..., SELF] = np.inf
    force = float(gravity)*G*MASS**2
    if charges is not None:
        q = np.repeat(charges, 2)
        force = force-8.98755179e9*np.outer(q,q)
    weight = force/(MASS*r2**1.5)
    ax, ay = (weight*dx).sum(-1), (weight*dy).sum(-1)
    # Positive theta runs clockwise, tangent vector (c, -s).
    per_mass = MASS*(c*ax - s*ay)
    return per_mass[..., ::2] + per_mass[..., 1::2]


def potential(theta):
    """Unordered pairs using analytic squared separations."""
    u = 0.
    for i, j in zip(*np.triu_indices(len(SITES), 1)):
        spacing = (j-i)*D
        for p, q in product((-1, 1), repeat=2):
            squared = (spacing**2 + 2*A*spacing*(q*np.sin(theta[j])-p*np.sin(theta[i]))
                       + 2*A**2*(1-p*q*np.cos(theta[j]-theta[i])))
            u -= G*MASS**2/np.sqrt(squared)
    return u


def check_torque():
    rng = np.random.default_rng(92)
    worst = 0.
    for angles in rng.uniform(-.21, .21, (5, len(SITES))):
        steps = 1.e-20j*np.eye(len(SITES))
        gradient = np.array([potential(angles+step).imag/1.e-20 for step in steps])
        worst = max(worst, np.max(abs(torque(angles)+gradient)))
    print(f"Potential derivative vs acceleration max discrepancy {worst:.3e} N m")
    if worst > 1.e-22:
        raise ArithmeticError("inconsistent gravitational torque")


def readout(theta):
    return TRUE*np.tanh(500*erf(sqrt(2)*.5*np.tan(2*theta)/.0005))


def expected():
    a, b, u, v = WORDS.T
    parent = ~(a & b)
    children = ~(parent[:, None] & np.column_stack((u, v)))
    # Both outer inputs are true, so the next NAND inverts each child.
    return np.column_stack((parent, children, ~children))


def run(sense=24., gravity=True, rtol=1.e-10, damping=1., write=24., charges=None):
    a, b, u, v = WORDS.T
    ones = np.ones(len(a), bool)
    cmd = TRUE*np.where(np.column_stack((ones, u, a, a, b, v, ones)), 1., -1.)
    cmd[:, 3] = 0.
    state = np.zeros((2, *cmd.shape))

    def rhs(_, y):
        angle, velocity = y.reshape(state.shape)
        acceleration = cmd-angle-2*damping*velocity
        if gravity or charges is not None:
            acceleration += torque(angle,gravity,charges)/K
        return np.stack((velocity, acceleration)).ravel()

    def evolve(duration):
        result = solve_ivp(rhs, (0., duration), state.ravel(), method="DOP853",
                           atol=rtol*1.e-5, rtol=rtol)
        if not result.success:
            raise ArithmeticError(result.message)
        state[:] = result.y[:, -1].reshape(state.shape)

    evolve(write)
    measurements, held, written = [], [], []
    for sites in ([3], [2, 4], [1, 5]):
        cmd[:, sites] = BIAS
        evolve(sense)
        measurements.append(state[0][:, sites])
        cmd[:, sites] = readout(measurements[-1])
        held.append(cmd[:, sites])
        evolve(write)
        written.append(state[0][:, sites])
    return tuple(np.hstack(x) for x in (measurements, held, written))


def report(label, values):
    sense, held, angle = values
    signs = np.where(expected(), 1., -1.)
    print(label)
    print("sites      min signed sense(rad)   max held error(rad)   max written error(rad)   wrong signs")
    errors = []
    for name, cols in (("0", [0]), ("-1,+1", [1, 2]), ("-2,+2", [3, 4])):
        signed = signs[:, cols]
        wrong = int(np.count_nonzero(signed*angle[:, cols] <= 0.))
        errors.append(wrong)
        print(f"{name:8s} {np.min(signed*sense[:, cols]):20.10g}"
              f" {np.max(abs(held[:, cols]-signed*TRUE)):22.10g}"
              f" {np.max(abs(angle[:, cols]-signed*TRUE)):24.10g} {wrong:12d}")
    return errors


def main():
    check_torque()
    print(f"Time unit {sqrt(INERTIA/K):.8g} s. Preparation and six full stages "
          f"{168*sqrt(INERTIA/K):.8g} s. Bias {BIAS:.10g} rad.")
    print("16 simultaneous words in a batch of separate seven-site systems")
    main_run = run()
    refined = run(rtol=1.e-12)
    gap = np.array([np.max(abs(a-b)) for a, b in zip(main_run, refined)])
    print("Refinement max differences in sense, held and written angles (rad)",
          *(f"{x:.4g}" for x in gap))
    ok = report("All interactions, full sense", refined)
    off = report("Gravity off, retaining the same bias", run(gravity=False))
    short = report("All interactions, one time unit per sense", run(sense=1.))
    target = np.where(expected(), TRUE, -TRUE)
    np.testing.assert_allclose(refined[2], target, rtol=0, atol=4.e-5)
    if any(ok) or off != [4, 12, 20] or short != [0, 12, 4] or max(gap) > 1.e-8:
        raise ArithmeticError("unexpected chain or control result")


if __name__ == "__main__":
    main()
