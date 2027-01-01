import cmath
import itertools
import math
import unittest

from gravity_computer.parametric import TWO, THREE, Stage, add, propagate, recover, switch


class ParametricTests(unittest.TestCase):
    def test_closed_form_and_reverse(self):
        for s,p,z in ((0,1.4,.9),(-1,.3,1.1),(.01,2.,.8),(-.5,-.8,1.3),(.7,0,1.4)):
            a,b=propagate(s,p,z)
            c,d=propagate(s,p,z,steps=256)
            self.assertLess(abs(a-c)+abs(b-d),2e-10)
            x,y=propagate(a,b,-z)
            self.assertLess(abs(x-s)+abs(y-p),2e-14)

    def test_complex_phase_covariance_and_invariants(self):
        s=.55+.23j
        b=.93-.36j
        for alpha in (.2,1.9,3.14):
            r=cmath.exp(1j*alpha)
            a,p=propagate(s,b,.8,steps=256)
            x,y=propagate(s*r,b*r*r,.8,steps=256)
            self.assertLess(abs(a*r-x)+abs(p*r*r-y),1e-13)
            self.assertLess(abs(abs(s)**2+abs(b)**2-abs(a)**2-abs(p)**2),1e-10)
            self.assertLess(abs((a*a*p.conjugate()-s*s*b.conjugate()).imag),1e-10)

    def test_inverse_with_history(self):
        for design in (TWO,THREE):
            for x,y in itertools.product((-1.,1.),repeat=2):
                data=(x+.07+.006j,y-.08-.007j,.994-.0004j)
                g=switch(*data,stages=design,steps=384)
                recovered,pumps,empty=recover(g,stages=design,steps=384)
                self.assertLess(max(abs(a-b) for a,b in zip(data,recovered)),1e-8)
                self.assertLess(max(abs(a.pump-b) for a,b in zip(design,pumps)),1e-8)
                self.assertLess(max(map(abs,empty)),1e-13)
                power=sum(abs(b)**2 for b in data)+sum(abs(a.pump)**2 for a in design)
                self.assertLess(abs(power-g.power),1e-8)

    def test_stationary_both_quadratures(self):
        for x,y in itertools.product((-1.,1.),repeat=2):
            h=1e-5
            goal=1 if x==y==-1 else -1
            self.assertLess(abs(switch(x,y,stages=THREE).children[0]-goal),1e-14)
            for dz in (h,1j*h):
                u=switch(x+dz,y,stages=THREE,steps=384)
                v=switch(x-dz,y,stages=THREE,steps=384)
                self.assertLess(abs(u.children[0]-v.children[0])/(2*h),1e-8)

    def test_erase(self):
        for design in (TWO,THREE):
            self.assertEqual(switch(1,-1,0,stages=design).children,(0.,0.))
            self.assertLess(abs(switch(-1,-1,stages=[Stage(0,d.length,d.transmission)
                                                     for d in design]).children[0]),.5)

    def test_ripple(self):
        for i,j in itertools.product(range(4),repeat=2):
            word=lambda k: [(-1)**((k>>l)&1) for l in range(2)]
            for design in (TWO,THREE):
                result=add(word(i),word(j),stages=design)
                self.assertEqual(result.gates,42)
                self.assertEqual(result.consumed_ones,24)
                self.assertEqual(len(result.fields),3)
                for k,v in enumerate(result.fields):
                    self.assertLess(abs(v-(-1)**(((i+j)>>k)&1)),.042)

    def test_invalid(self):
        for x in (float("nan"),float("inf")):
            with self.assertRaises(ValueError):
                Stage(x,.2)
            with self.assertRaises(ValueError):
                propagate(1,x,.9)
        with self.assertRaises(ValueError):
            Stage(1,.4,1.2)
        with self.assertRaises(ValueError):
            recover(switch(1,1),stages=THREE)
        with self.assertRaises(ValueError):
            add([1],[])


if __name__=="__main__":
    unittest.main()
