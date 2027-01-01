from fractions import Fraction as Q
from itertools import product
import unittest

from gravity_computer.occupation import error_certificate, phi, tracks, xi


class OccupationTests(unittest.TestCase):
    def test_truth(self):
        for a,b,r in product((0,1),repeat=3):
            bit = r*(1-a*b)
            self.assertEqual(tracks(a,b,r),(bit,bit))
        self.assertEqual(tracks(0,0,0),(0,0))
        self.assertEqual(tracks(1j,.375-.1j,0),(0,0))

    def test_forks(self):
        for a,b,c,d in product((0,1),repeat=4):
            x,y = tracks(a,b,1)
            left = tracks(x,c,1)
            right = tracks(y,d,1)
            self.assertEqual(left,(1-(1-a*b)*c,)*2)
            self.assertEqual(right,(1-(1-a*b)*d,)*2)

    def test_common_profile(self):
        for a,b,r in product((0,1),repeat=3):
            for z in (Q(0),Q(9,10),Q(-3,5),Q(1),.75+.25j,1j):
                self.assertEqual(tracks(a*z,b*z,r*z),(r*(1-a*b)*xi(z),)*2)
        self.assertNotEqual(xi(Q(1,2)), Q(1,2))

    def test_phase_blind(self):
        for x,y in product((1,-1,1j,-1j),repeat=2):
            self.assertEqual(tracks(x,y,1),(0,0))

    def test_exact_errors(self):
        certified = error_certificate()
        self.assertEqual(error_certificate(0,0).worst,0)
        self.assertEqual(certified.empty,tracks(Q("1.04"),Q("1.04"),Q(".999"))[0])
        self.assertEqual(certified.occupied,1-tracks(0,0,Q("1.001"))[0])
        self.assertLess(certified.empty, Q(".026"))
        self.assertLess(certified.occupied, Q(".00912"))
        self.assertLess(certified.worst + Q(".014"), Q(".04"))

        # Enumerate radial endpoints independently of the endpoint formulas.
        for i,j in product(range(6),range(3)):
            d,r = Q(i,100),Q(j,1000)
            box = error_certificate(d,r)
            errors = [0,0]
            for a,b in product((0,1),repeat=2):
                target = 1-a*b
                xs = (max(0,a-d),a+d)
                ys = (max(0,b-d),b+d)
                for x,y,z in product(xs,ys,(1-r,1+r)):
                    error = abs(tracks(x,y,z)[0]-target)
                    errors[target] = max(errors[target],error)
            self.assertEqual(errors,[box.empty,box.occupied])

    def test_complex_disks(self):
        # Sample the two channels independently and perturb the outputs
        # in different directions on the way to the next operation.
        dirs = (1,-1,1j,-1j,.6+.8j)
        for a,b,i,j,k in product((0,1),(0,1),dirs,dirs,dirs):
            u,v = tracks(a+.04*i,b+.04*j,1+.001*k)
            target = 1-a*b
            self.assertLess(abs(u-target),.026)
            for noisy,c in ((u-.014j,0),(v+.014,1)):
                for output in tracks(noisy,c+.04*j,1-.001*k):
                    self.assertLess(abs(output-(1-target*c)),.026)

    def test_larger_error_fails(self):
        x = Q(21,20)
        error = tracks(x,x,1)[0]
        self.assertEqual(error, error_certificate(Q(".05"),0).empty)
        self.assertGreater(error, Q(".064"))
        self.assertLess(error, Q(".07"))

    def test_input_validation(self):
        for z in (float("nan"),float("inf"),complex(0,float("inf"))):
            with self.assertRaises(ValueError):
                phi(z)
        with self.assertRaises(TypeError):
            error_certificate(.04)
        for d,r in ((Q("-.001"),0),(Q(".051"),0),(0,Q(".003"))):
            with self.assertRaises(ValueError):
                error_certificate(d,r)


if __name__ == "__main__":
    unittest.main()
