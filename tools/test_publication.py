"""Deliberately introduce inconsistencies in memory, leaving the checkout intact."""
from pathlib import Path
import unittest
from unittest.mock import patch
import publication as pub


class PublicationTests(unittest.TestCase):
    def changed_text(self,name,old,new,audit):
        path = pub.ROOT/name
        real = Path.read_text
        self.assertIn(old,real(path))

        def changed(p,*args,**kwargs):
            text = real(p,*args,**kwargs)
            return text.replace(old,new,1) if p==path else text

        with patch.object(Path,'read_text',changed),self.assertRaises(SystemExit):
            audit()

    def test_broken_heading(self):
        self.changed_text('README.md','Research.md#run-the-research-sdk',
                          'Research.md#missing-heading',pub.links)

    def test_missing_file(self):
        self.changed_text('README.md','docs/Guide.md','docs/absent.md',pub.links)

    def test_wrong_experiment_count(self):
        self.changed_text('Research.md','| Wheel relative to frame | 10 |',
                          '| Wheel relative to frame | 0 |',pub.evidence)

    def test_wrong_sensor_sign(self):
        self.changed_text('docs/Guide.md','−4.358','+4.358',pub.evidence)

    def test_stale_child_inputs(self):
        self.changed_text('Research.md','0.67900260','0.68000000',pub.evidence)

    def test_extra_triples(self):
        self.changed_text('results/handoff.txt','(1, 27, 11)','(1, 27, 12)',pub.evidence)

    def test_long_flight(self):
        self.changed_text('docs/PacketLink.md','0.233596','0.999820',pub.evidence)

    def test_receiver_leakage(self):
        self.changed_text('results/packet_link.txt','leakage < 0.0032','leakage < 0.032',pub.evidence)

    def test_early_limit(self):
        self.changed_text('docs/BeamSwap.md','7.821','13.039',pub.evidence)

    def test_receiver_example(self):
        self.changed_text('SDK.md','0.678880','0.690000',pub.evidence)

    def test_pair_loss(self):
        self.changed_text('docs/Shape.md','0.789910','0.989910',pub.evidence)

    def test_drift_reversal(self):
        self.changed_text('docs/CrossRead.md','−1.559888','+1.559888',pub.evidence)

    def test_path_width(self):
        self.changed_text('SDK.md','0.343393','0.943393',pub.evidence)

    def test_terminal_table(self):
        self.changed_text('examples/budget.html','9.01863744e-7','9.01863744e-6',pub.evidence)

    def test_controlled_load(self):
        self.changed_text('docs/Budget.md','0.052615','0.152615',pub.evidence)

    def test_ripple_sign(self):
        self.changed_text('docs/Sampling.md','−2.303923','+2.303923',pub.evidence)

    def test_diffracting_terminal(self):
        self.changed_text('docs/Diffraction.md','5.9507','7.9507',pub.evidence)

    def test_vacuum_term(self):
        self.changed_text('results/diffraction.txt','2.525771797e-36','2.525771797e-12',pub.evidence)

    def test_shutter_sign(self):
        self.changed_text('docs/Shutter.md','−11.285577','+11.285577',pub.evidence)

    def test_photon_margin(self):
        self.changed_text('docs/Shutter.md','10.0167','11.0167',pub.evidence)

    def test_two_crossings(self):
        self.changed_text('docs/Crossings.md','2.357 × 10⁻⁶³','2.357 × 10⁻³⁶',pub.evidence)

    def test_tensor_cost(self):
        self.changed_text('results/two_crossings.txt','116524059','216524059',pub.evidence)

    def test_mechanical_rate(self):
        self.changed_text('results/speed.txt','4.94279604','6.94279604',pub.evidence)

    def test_clocked_control(self):
        self.changed_text('examples/crossings.html','28 / 80','18 / 80',pub.evidence)

    def test_line_record(self):
        self.changed_text('results/line.txt','76 8 16','75 8 16',pub.evidence)

    def test_line_voltage(self):
        self.changed_text('examples/line.html','18.68497203','8.68497203',pub.evidence)

    def test_line_risk(self):
        self.changed_text('docs/Line.md','4.834','4.843',pub.evidence)

    def test_transfer_norm(self):
        self.changed_text('results/transfer.txt','124.27419224','125.27419224',pub.evidence)

    def test_transfer_energy(self):
        self.changed_text('docs/Transfer.md','1.447 × 10⁻³⁴','1.447 × 10⁻³³',pub.evidence)

    def test_probe_difference(self):
        self.changed_text('SDK.md','4.613 × 10⁻²⁹','4.613 × 10⁻²⁰',pub.evidence)

    def test_wrong_load_angle(self):
        self.changed_text('results/mounts.txt','-0.3926769468','0.3926769468',pub.evidence)

    def test_soft_levels(self):
        self.changed_text('examples/mounts.html','<td>80</td>','<td>0</td>',pub.evidence)

    def test_dither_leakage(self):
        self.changed_text('docs/Mounts.md','0.087022','0.87022',pub.evidence)

    def test_ballast(self):
        self.changed_text('results/mount_bounds.txt','0.599121911','5.99121911',pub.evidence)

    def test_angular_integral(self):
        self.changed_text('results/bright.txt','3350900294161','3350900294160',pub.evidence)

    def test_illuminated_port(self):
        self.changed_text('SDK.md','1.248 × 10⁻²⁸','1.248 × 10⁻²⁶',pub.evidence)

    def test_reversed_tilt(self):
        self.changed_text('results/leveling.txt','0.125 28 28','0.125 28 27',pub.evidence)

    def test_trim_control(self):
        self.changed_text('examples/leveling.html','<td>0 mg</td>','<td>1 mg</td>',pub.evidence)

    def test_drift_budget(self):
        self.changed_text('docs/Leveling.md','19.8625','198.625',pub.evidence)

    def test_peak_sum(self):
        self.changed_text('results/passband.txt','2.38895717661','2.38995717661',pub.evidence)

    def test_complementary_energy(self):
        self.changed_text('docs/Passband.md','5.174 × 10⁻¹⁶','5.174 × 10⁻¹⁵',pub.evidence)

    def test_narrow_filter(self):
        self.changed_text('SDK.md','6.721 × 10⁻²⁹','6.721 × 10⁻³⁰',pub.evidence)

    def test_spring_control(self):
        self.changed_text('results/leveling.txt','common 60 1 0 36','common 60 1 0 0',pub.evidence)

    def test_fiber_loading(self):
        self.changed_text('results/suspension.txt','1276.531886','127.6531886',pub.evidence)

    def test_spindle_correction(self):
        self.changed_text('examples/suspension.html','<td>+60 µrad</td>','<td>+6 µrad</td>',pub.evidence)

    def test_swing_amplitude(self):
        self.changed_text('SDK.md','86.13 nm','8.613 nm',pub.evidence)

    def test_pilot_trigger(self):
        self.changed_text('results/pilots.txt','1.841587022e-07 0','1.841587022e-07 0.1',pub.evidence)

    def test_pilot_energy(self):
        self.changed_text('docs/Arrival.md','3.661 × 10⁻²⁹','3.661 × 10⁻³⁰',pub.evidence)

    def test_pilot_replay(self):
        self.changed_text('results/verification.txt','pilot expected -0.378607123','pilot expected 0.0',pub.evidence)

    def test_raised_path(self):
        self.changed_text('docs/Moving.md','9.431 nm','8.431 nm',pub.evidence)

    def test_moving_companion(self):
        self.changed_text('results/moving.txt','moving word 0110','moving word 0100',pub.evidence)

    def test_browser_angles(self):
        self.changed_text('examples/receiver.html','0.392681924','0.292681924',pub.evidence)

    def test_shake_reserve(self):
        self.changed_text('docs/Moving.md','| 0 | 0 | 72 |','| 0 | 0 | 0 |',pub.evidence)

    def test_optical_translation(self):
        self.changed_text('SDK.md','0.019446','19.446',pub.evidence)

    def test_half_norm(self):
        self.changed_text('results/collector.txt','499999999984163','500000000000002',pub.evidence)

    def test_remote_causal_fraction(self):
        self.changed_text('docs/Collector.md','0.6181%','6.181%',pub.evidence)

    def test_trigger_radius(self):
        self.changed_text('examples/receiver.html','883,338.61','88,333.86',pub.evidence)

    def test_head_bias(self):
        self.changed_text('docs/Head.md','| +1 | On | 28 |','| +1 | On | 0 |',pub.evidence)

    def test_head_pose(self):
        self.changed_text('results/head.txt','-0.3926722705','0.3926722705',pub.evidence)

    def test_head_controls(self):
        self.changed_text('results/verification.txt','36 36 52 -3.515','36 36 51 -3.515',pub.evidence)

    def test_trigger_ceiling(self):
        self.changed_text('docs/Array.md','136.86854445','13.686854445',pub.evidence)

    def test_array_test_vector(self):
        self.changed_text('results/array.txt','array fit 0.15 24','array fit 0.15 12',pub.evidence)

    def test_pilot_table(self):
        self.changed_text('examples/head.html','79602.02134','796.02134',pub.evidence)

    def test_optical_half_difference(self):
        self.changed_text('README.md','−340.3 nm','−681 nm',pub.evidence)

    def test_bench_drawing(self):
        self.changed_text('README.md','paper/figures/readout.png','paper/figures/balance.png',pub.evidence)

    def test_missing_proof(self):
        self.changed_text('Research.md','(formal/Detuning.lean) | 7 |',
                          '(formal/Detuning.lean) | 6 |',pub.inventory)

    def test_article_control(self):
        self.changed_text('paper/GravityComputer.tex','gravity off & 36 & 36','gravity off & 0 & 0',pub.evidence)

    def test_article_wave_limit(self):
        self.changed_text('paper/GravityComputer.tex','2.357','23.57',pub.evidence)

    def test_supplement_control(self):
        self.changed_text('paper/Supplement.tex','28 & 28 & 44','28 & 28 & 0',pub.evidence)

    def test_changed_paper(self):
        real = Path.read_bytes
        for source,name in [(pub.PAPER,'GravityComputer.tex'),(pub.PAPER,'figures/readout.png'),
                            (pub.SUPPLEMENT,'Supplement.tex'),(pub.SUPPLEMENT,'adaptive.pdf')]:
            path = pub.PAPER.parent/name
            with self.subTest(name=name),patch.object(Path,'read_bytes',
                    lambda p: real(p)+(b' ' if p==path else b'')),self.assertRaises(SystemExit):
                pub.verify_pdf(source.with_suffix(".pdf"), source)


if __name__=='__main__':
    unittest.main()
