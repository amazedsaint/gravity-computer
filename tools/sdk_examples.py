"""Stable, rounded SDK observables used by the publication checks."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer import add, balance, wave, packet, from_energy, sample, wave_tree, shutter, crossings, read_margin, line_budget, forward_bound, bright, dither, leveling, passband, suspension, pilot_clock

run = add(5,3)
print('SDK sum',run.bits(),len(run.trace.gates),len(run.trace.recover()),run.energy.residual)
for label,kw in [('nominal',{}),('limited',dict(clip_first=True)),
                 ('beam',dict(detector_skew=0.,beam_skew=-.01))]:
    h = balance(**kw)
    print('SDK balance',label,'%.3f %.6f'%(h.target,h.target_volts))
for label,length in [('nominal',3e10),('far',1e13)]:
    m = wave(length_m=length)
    print('SDK wave',label,'%.6f %.6f %.6f'%(m.overlap,*m.child_magnitudes),m.inputs_in_band)
for alternate in (False,True):
    p = packet('1'*64,alternate=alternate)
    print('SDK packet alternate',alternate,'%.6f %.6f'%(p.widths[-1],p.log_norm_ratio))
print('SDK budget terminal %.6g'%from_energy(4.77e18,900,1e9).terminal)
print('SDK sample single paired %.6f %.6f'%(sample(paired=False),sample()))
print('SDK tree terminal %.6g'%wave_tree(4.77e18,900,.001).per_channel)
print('SDK shutter ppm %.6f'%shutter())

pair = crossings(2.862e19)
print('SDK crossings %.6g %.6g'%(pair.smaller_gain,pair.unity_j))
print('SDK read %.6f %.6f'%(read_margin(),read_margin(3)))

line = line_budget()
print('SDK line %d %d %.6f %.6g'%(line.wheels,line.writes,line.hours,line.guard_risk))
forward = forward_bound()
print('SDK forward %.6g %.6g'%(forward.relative_energy,forward.smaller_gain))

print('SDK dither %.8g %.8g'%(dither().leakage_nrad,dither(stiffness=1e-5,damping=.02).leakage_nrad))
print('SDK bright %.8g %.8g'%(bright().probe_ratio,bright().signal_ratio))

print('SDK leveling %.4f %.4f'%(leveling().remaining_pnm,leveling(tilt_urad=6).remaining_pnm))
print('SDK passband %.8g %.8g'%(passband().relative_energy,passband(3600).relative_energy))
print('SDK trim %.4f'%leveling(tilt_urad=60,common_trim=True).remaining_pnm)

swing = suspension()
print('SDK suspension %.9g %.9g %.9g'%(swing.low_hz,swing.high_hz,swing.hub_nm))
clock = pilot_clock()
print('SDK pilots %.9g %.9g'%(clock.gain,clock.delay([1,2,3,4])))

from gravity_computer import spot, collector
print('SDK spot %.9g %.9g'%(spot().error_nm,spot(incidence_deg=0).error_nm))
disk=collector()
print('SDK collector %.9g %.9g'%(disk.fraction_upper,disk.required_radius_km))

from gravity_computer import head, pilot_array
print('SDK head %.9g %.9g'%(head().total_pnm,head(imbalance=0).total_pnm))
modes=pilot_array(.15)
print('SDK array %.9g %.9g'%(modes.noise_gain_upper,modes.affine_gain_upper))
