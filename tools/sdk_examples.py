"""Stable, rounded SDK observables used by the publication checks."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from gravity_computer import add, balance, wave, packet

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
