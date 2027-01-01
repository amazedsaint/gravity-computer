"""Send two complex helicities on each arm through a parent and two children."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from gravity_computer.vertex import RATIO, NORMALIZER, vertex, update, line
from fork import Relay, patterns, probe_matrix


def check_table():
    """Read the independent exact field-equation output, including both phases."""
    import re
    from fractions import Fraction
    table = (Path(__file__).resolve().parents[2]/'results/resonance.txt').read_text()
    count = set()
    for row in table.splitlines():
        match = re.fullmatch(r'([-1234]+) \(([^,]+), ([^)]+)\) \(([^,]+), ([^)]+)\)',row)
        if not match:
            continue
        name,*values = match.groups()
        a,b,c,d = map(Fraction,values)
        inputs = [(0,1) if str(j) in name else (1,0) for j in range(1,5)]
        p,q = vertex(*inputs,unit=1/65536)
        assert (p,q)==(complex(a,b),complex(c,d))
        count.add(name)
    assert len(count)==16
    print("16 basis columns agree with the rational Einstein calculation")


def replay(g,amount,gain=.0005):
    # Different smooth complex perturbations on all external arms. Fixed
    # across words. Neither the rotation nor gain uses decoded data.
    def supply(field,mark):
        return tuple(tuple(z + amount*np.exp(1j*((8*mark+2*j+k)+.013*(j+1)*g.x))
                     for k,z in enumerate(line(field))) for j in range(4))

    def send(x,y,r):
        raw = update(x,y,r)
        fields = tuple(g.propagate(z) for z in raw)
        return raw,fields

    def route(fields,side):
        # Opposite phase rotations on the two helicities in each frame.
        return tuple(tuple(z*(1+gain*side)*np.exp(1j*side*(1-2*k)*(j+1)*amount)
                     for k,z in enumerate(fields)) for j in range(4))

    observe, peaks = probe_matrix(g)
    full = np.array([0,1,1,1,0])
    ref = g.field(full)
    words = patterns()
    maximum = np.zeros(2)
    deviation = 0.
    passed = 0
    for i in range(0,words.shape[1],128):
        batch = words[:,i:i+128]
        a,b,c,d = batch
        x,y,r,s = [supply(g.field(bits),j) for j,bits in enumerate(batch)]
        first,v = send(x,y,supply(ref,4))
        second,w = send(route(v,1),r,supply(ref,5))
        third,z = send(route(v,-1),s,supply(ref,6))
        parent = full-a*b
        error = np.zeros(len(a))
        for raw,bits in [(first,parent),(second,full-parent*c),(third,full-parent*d)]:
            actual = tuple(m @ observe.T for m in raw)
            deviation = max(deviation,float(np.max(abs(actual[1]-RATIO*actual[0]))))
            target = line(bits @ peaks.T)
            for h in (-1,1):
                # Inspect all four received pairs on both branches.
                for arm in route(actual,h):
                    for k,field in enumerate(arm):
                        diff = np.max(abs(field-target[k]),axis=-1)
                        maximum[k] = max(maximum[k],np.max(diff))
                        error = np.maximum(error,diff)
        passed += int(np.sum(error<.04))
    print("%.1e %d %.10g %.10g %.6g"%(amount,passed,*maximum,deviation))
    return maximum,deviation


def main():
    check_table()
    print("q %.16f  main coefficient %.12f"%(RATIO,NORMALIZER/4800))
    print("Arm perturbation, passes, primary error, secondary error, off-line defect")
    g = Relay(5)
    clear,defect = replay(g,0.)
    assert clear[0]<.001 and defect<1.e-12
    noisy,defect = replay(g,1.e-6)
    assert noisy[0]<.001 and noisy[1]<1.e-5 and 0<defect<1.e-6


if __name__=="__main__":
    main()
