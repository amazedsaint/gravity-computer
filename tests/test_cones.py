"""Independent numerical controls for the internal null triple."""
import unittest
import numpy as np
from gravity_computer.radiation import ETA, basis, carriers, probes, readout, residual, square


def witness(side):
    rows = carriers(side)
    mask = 70 if side == 1 else 69
    inside = np.array([bool(mask >> i & 1) for i in range(7)])
    n = rows[:, 1:]/rows[:, :1]
    delta = np.zeros_like(n)
    for take, q, width in [(inside, rows[inside].sum(0), .012227078969340277),
                           (~inside, rows.sum(0), .01040637563150985)]:
        v = q[1:]/np.linalg.norm(q[1:])-np.sign(q[0])*n[take]
        delta[take] = width*v/np.linalg.norm(v, axis=1)[:, None]
    rows[:, 1:] += delta
    rows[:, 0] = np.sign(rows[:, 0])*np.linalg.norm(rows[:, 1:], axis=1)
    return rows, inside, mask


class ConeTests(unittest.TestCase):
    def test_both_poles(self):
        for side in (-1, 1):
            k, use, mask = witness(side)
            z = k[use].sum(0)
            out = k.sum(0)
            self.assertLess(abs(square(out))+abs(square(z)), 2e-14)
            self.assertGreater(abs(square(k[:4].sum(0))), .004)
            h = np.array([basis(row, np.eye(3)[int(i in (0, 1, 4, 5))])
                          [int(i in (2, 3, 6))] for i, row in enumerate(k)])
            with self.assertRaises(ValueError):
                residual(k, h, parent_inverse=0, parent_mask=127)
            cube = residual(k[use], h[use])
            np.testing.assert_allclose(2*z @ ETA @ cube, z*np.trace(ETA @ cube), atol=1e-11)
            screens = basis(out, [1, 0, 0])

            def project(tensor):
                return np.einsum('aij,ij->a', screens, tensor)/2

            def fifth(tensor):
                return residual(np.vstack((z, k[~use])), np.concatenate(([tensor], h[~use])))

            def all_terms(inv):
                return residual(k, h, parent_inverse=inv, parent_mask=mask)

            coefficient = (all_terms(1)-all_terms(-1))/2
            np.testing.assert_allclose(coefficient, fifth(cube), atol=1e-8, rtol=1e-9)
            np.testing.assert_allclose(project(coefficient), [side*19.954993, 178.764851],
                                       atol=2e-6, rtol=0)
            # Independently remove the pure gauge part at the inner join.
            axes = basis(z, [0, 0, 1])
            reduced = sum(t*(t*cube).sum()/2 for t in axes)
            np.testing.assert_allclose(project(fifth(reduced)), project(coefficient),
                                       atol=1e-8, rtol=0)
            # Change the physical polarizations of the fresh waves and
            # the output screen to the transported prescription.
            local = probes(k, side)
            def transported(inv):
                return residual(k, local, parent_inverse=inv, parent_mask=mask)
            rotated = readout((transported(1)-transported(-1))/2, out, side)
            np.testing.assert_allclose(rotated, [-side*170.744939, -256.022925],
                                       atol=2e-6, rtol=0)
