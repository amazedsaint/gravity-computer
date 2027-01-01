"""Two live spectral children, exhaustive three-site fork test and controls."""
import argparse
from itertools import product
from pathlib import Path
import subprocess
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from gravity_computer.arms import broadcast
from gravity_computer.relay import Design, Kernel, Relay


def patterns():
    # 16 possible settings at EACH of three adjacent sites.
    a = np.array(list(product((0,1), repeat=12))).reshape(-1,3,4)
    return np.pad(a, ((0,0),(1,1),(0,0))).transpose(2,0,1)


def device(path, grid, inputs, expected, gain):
    n, w = inputs[0].shape
    payload = b''.join(np.ascontiguousarray(z, dtype='<c16').tobytes()
                       for z in (grid.matrix,*inputs))
    out = subprocess.run([path,str(n),str(w),str(gain)],input=payload,
                         stdout=subprocess.PIPE,check=True)
    values = np.frombuffer(out.stdout, dtype='<c16').reshape(3,n,w)
    diff = np.max(abs(values-np.stack(expected)))
    if not diff < 1.e-10:
        raise ArithmeticError(f"independent GPU discrepancy {diff}")
    print("GPU complex comparisons",values.size,"max discrepancy",format(diff,'.3g'))


def probe_matrix(grid):
    # Probe at quarter and half widths between peaks and along the tails.
    d, k = grid.kernel.design, grid.kernel
    dc = np.arange(1-grid.sites,grid.sites)
    off = (np.arange(64)-32)*d.spacing/64
    nodes = grid.x[:grid.size]-grid.center[0]
    tab = k((dc[:,None]*d.spacing+off).ravel()[:,None]-nodes)
    i = (np.arange(grid.sites)[:,None]-np.arange(grid.sites)+grid.sites-1)
    tab = tab.reshape(len(dc),64,grid.size)[i].transpose(0,2,1,3)
    P = tab.reshape(-1,grid.sites*grid.size)
    return P*np.tile(grid.weights,grid.sites), P[:,grid.half::grid.size]


def network(grid, gain=.0005, gpu=None, probes=False):
    x,y,c,d = patterns()
    full = np.ones_like(x)
    full[:,[0,-1]] = 0
    ref = grid.field(full[0])
    inputs = [grid.field(a) for a in (x,y,c,d)]
    # Four copies arrive in the designated frames. Each destination has
    # its own fixed transfer. No bit decisions inside the two levels.
    def cell(a, b):
        source = grid.spectra(broadcast(a),broadcast(b),broadcast(ref))
        return source,grid.propagate(source)
    s,v = cell(*inputs[:2])
    t,w = cell((1+gain)*v,inputs[2])
    u,z = cell((1-gain)*v,inputs[3])
    if gpu:
        device(gpu,grid,inputs+[ref],(v,w,z),gain)
    # The truth table and template synthesis are for scoring only.
    p = full-x*y
    targets = (p,full-p*c,full-p*d)
    worst = np.zeros(len(p))
    if probes:
        observe, peaks = probe_matrix(grid)
    for src,field,bits in zip((s,t,u),(v,w,z),targets):
        ideal = grid.field(bits)
        if probes:
            sample = src @ observe.T
            target = bits @ peaks.T
        for a in (1+gain,1-gain):
            worst = np.maximum(worst,np.max(abs(field*a-ideal),axis=-1))
            if probes:
                worst = np.maximum(worst,np.max(abs(sample*a-target),axis=-1))
    return worst


def controls(g):
    ref = g.field([0,1,1,1,0])
    zero = ref*0
    def emit(a,b,r):
        return g.propagate(g.spectra(a,b,r))
    v,o = broadcast(ref),broadcast(zero)
    unpowered = emit(o,o,o)
    rotated = (ref*np.exp(1j*np.pi/3),ref,ref,ref)
    shifted = emit(rotated,v,v)
    common = emit(broadcast(rotated[0]),v,v)
    obliterated = emit(o,v,v)
    print("11 wrong-arm phase, common phase, absent first arm group, 00 no reference")
    print(" ".join("%.9f"%np.max(abs(f-target)) for f,target in
                   [(shifted,zero),(common,zero),(obliterated,zero),(unpowered,ref)]))
    assert np.max(abs(shifted))>.9 and np.max(abs(common))<.001
    assert np.max(abs(obliterated))>.9 and np.max(abs(unpowered))==0.
    # Complement by a live occupied track. Opposite transfer errors alternate.
    v0 = zero
    hi = 0.
    for i in range(256):
        v0 = emit(broadcast(v0),v,v)*(1+.0005*(-1)**i)
        hi = max(hi,np.max(abs(v0-(ref if i%2==0 else zero))))
    print("256 cascaded inversions, peak sampled field error %.9f"%hi)
    assert hi < .002


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gpu", help="path to the optional fork.cu executable")
    ap.add_argument("--refine",action="store_true")
    args = ap.parse_args()
    top = Kernel()
    g = Relay(5,top)
    print("K(0) %.12f %+.12fi"%(top.origin.real,top.origin.imag))
    print("Spacing Power GainError Pass/4096 within .04 WorstMaximum")
    records = []
    for spacing, power, gain in [(64,65536,.0005),(96,65536,.0005),
            (128,65536,.0005),(128,1048576,0.),(128,1048576,.0005),
            (128,1048576,.01),(128,1048576,.04)]:
        test = Relay(5,Kernel(Design(spacing=spacing,power=power)))
        chosen = (spacing,power,gain)==(128,1048576,.0005)
        err = network(test, gain, args.gpu if chosen else None, probes=chosen)
        print(spacing,power,gain,int(sum(err<.04)),format(err.max(),'.9f'))
        records.append(err)
    assert records[4].max()<.002 and records[-1].max()>.04
    controls(g)
    if args.refine:
        print("Refinements against the designated case including intersite probes")
        for label,half,order,bins,span in [('frequency',16,160,2048,8.),
                           ('radius',16,320,1024,8.),('site',32,160,1024,8.),
                           ('window',20,160,1024,10.)]:
            alt = Relay(5,Kernel(order=order,bins=bins),half=half,span=span)
            err = network(alt,probes=True)
            diff = np.max(abs(err-records[4]))
            print(label,'%.10f'%err.max(),'%.3g'%diff)
            assert diff<1e-8


if __name__=="__main__":
    main()
