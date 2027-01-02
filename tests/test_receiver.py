from contextlib import redirect_stdout
from io import StringIO
from math import radians, cos, sin, tan, pi, sqrt, inf, nan
import json
import numpy as np
import unittest
from gravity_computer import spot,collector
from gravity_computer.cli import main


class ReceiverTests(unittest.TestCase):
    def test_plane(self):
        for a in [-.001,0,.000377,.0008]:
            for inc in [-60,0,.04,45,60]:
                q=spot(a*1e6,2,-.75,incidence_deg=inc)
                expected=2000*sin(radians(inc)-a)*(2*cos(a)+.75*sin(a))/cos(2*a)
                self.assertLess(abs(q.error_nm-expected),5e-8)
                self.assertAlmostEqual(q.horizontal_nm,50e6*tan(2*a)+expected)
                self.assertEqual(q.vertical_nm,0)

    def test_retroreflection(self):
        for x in [1,10,100]:
            self.assertEqual(spot(0,x,incidence_deg=0).horizontal_nm,0)
            self.assertAlmostEqual(spot(0,x).horizontal_nm,1000*sqrt(2)*x)

    def test_rock(self):
        # At zero yaw and incidence the reflected ray stays in the xz plane.
        a=12e-6
        q=spot(0,0,0,12,0,0)
        self.assertEqual(q.horizontal_nm,0.)
        self.assertAlmostEqual(q.vertical_nm,50e6*2*a*sqrt(1-a*a)/(1-2*a*a))

    def test_pointing(self):
        for x in np.linspace(-pi,pi,61):
            for incidence in [-.04,.04]:
                for yaw in [-700,0,700]:
                    r=spot(yaw,3*cos(x),3*sin(x),10*sin(x),10*cos(x),incidence)
                    self.assertLess(abs(r.error_nm),8.42)
                    y=spot(yaw,3*cos(x),3*sin(x),10*sin(x),10*cos(x),incidence/10,4,30)
                    self.assertLess(abs(y.error_nm),9.431)
                    self.assertAlmostEqual(y.translation_nm,
                        y.error_nm-spot(yaw,0,0,10*sin(x),10*cos(x),incidence/10,4,30).error_nm)

    def test_collector(self):
        q=collector()
        self.assertLess(q.fraction_upper,.00614)
        self.assertTrue(883338.61<q.required_radius_km<883338.62)
        self.assertGreater(q.light_time_s,2.9465)
        self.assertEqual(collector(0).fraction_upper,0)
        self.assertEqual(collector(1e8).fraction_upper,1.)

    def test_dilation(self):
        a=collector()
        b=collector(41500,max_hz=1801.8)
        self.assertEqual(a.required_radius_km,2*b.required_radius_km)
        self.assertEqual(a.fraction_upper,b.fraction_upper)

    def test_fraction(self):
        for f in [.01,.2,.499,.5,.8,1]:
            d=collector(fraction=f)
            t=collector(d.required_radius_km).fraction_upper
            self.assertGreaterEqual(t+1e-13,f)
            if f==.5:
                self.assertGreater(t,.695)

    def test_invalid(self):
        for v in [nan,inf,False,-1e9]:
            self.assertRaises(ValueError,spot,v)
            self.assertRaises(ValueError,collector,v)
        self.assertRaises(ValueError,collector,fraction=0)
        self.assertRaises(ValueError,collector,patch_mrad=0)
        self.assertRaises(ValueError,spot,incidence_deg=61)

    def test_spot_cli(self):
        out=StringIO()
        with redirect_stdout(out):
            main(['spot','--incidence-deg','0','--json'])
        self.assertAlmostEqual(json.loads(out.getvalue())['result']['error_nm'],-.019446)

    def test_collector_cli(self):
        out=StringIO()
        with redirect_stdout(out):
            main(['collector','--radius-km','0','--json'])
        self.assertEqual(json.loads(out.getvalue())['result']['fraction_upper'],0)
