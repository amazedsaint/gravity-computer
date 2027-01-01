"""Disjoint angular apertures at null infinity. Prescribed radiation data only.

The spatial support calculation is independent of the overlapping tensor
harmonics in news.py. The time basis is shared. All angular means use dΩ/(4π).
"""
import numpy as np
from news import basis, peak
from modes import forward

def window(x):
    # A flat cutoff around either pole. A fixed transverse vector projected
    # onto each cap defines a smooth polarization frame on its support.
    out = np.zeros_like(x)
    inside = np.abs(x) > .8
    out[inside] = np.exp(1-.2/(np.abs(x[inside])-.8))
    return out

def sky():
    a, w = np.polynomial.legendre.leggauss(96)
    norm = .1 * (w @ window(.9+.1*a)**2)
    # A different, global grid for the actual check.
    z, w = np.polynomial.legendre.leggauss(240)
    t = np.arange(480)*np.pi/240
    x = np.sqrt(1-z*z)[:,None]*np.exp(1j*t)
    n = np.stack([x.real.ravel(), x.imag.ravel(), np.repeat(z,480)], axis=1)
    w = np.repeat(w,480)/960
    caps = window(n)/np.sqrt(norm)
    assert (np.count_nonzero(caps,axis=1)<=1).all()
    return n,w,caps

def audit():
    n,w,caps = sky()
    f = caps**2
    gram = (caps.T*w) @ caps
    assert peak(gram-np.eye(3)) < 1.e-8
    t,h,H = basis(1024)
    G = h.T@h/len(t)
    first = (h.T*t)@h/len(t)
    assert max(peak(h.mean(0)),peak(H.mean(0)),peak(t@h/len(t)),
               peak(G-np.eye(5)),peak(first),peak(H.T@h/len(t))) < 1.e-11

    print("Disjoint angular data, 115200 sky points. Aperture Gram error", peak(gram-np.eye(3)))
    print("k cases max |energy-2| ray fluence mismatch momentum time moment read error")
    rng = np.random.default_rng(301)
    for k in (4,8,16,32,64,128):
        worst=np.zeros(5)
        # For each input the angular distribution is the same, independent
        # of label. Its three lobes have these energy fractions.
        shares=np.array([.5/k,.5/k,1-1/k])
        profile=f@shares
        for j in range(16):
            a,b=divmod(j%4,2)
            x,y=np.eye(2)[[a,b]]
            if j>=4:
                for v in (x,y):
                    v+=rng.uniform(-.04,.04,2)
                    v/=np.linalg.norm(v)
            o,g=forward(np.r_[x,y],k)
            assert np.argmax(o)==1-a*b
            # Input slots (centres -1,+1), outgoing packets all centred at 0.
            xh,yh=h[:,:2]@x,h[:,:2]@y
            signal=h[:,:2]@o
            history=h[:,:4]@g
            inc=profile*(np.mean(xh*xh)+np.mean(yh*yh))
            out=(f[:,0]+f[:,1])*np.mean(signal**2)/k+f[:,2]*np.mean(history**2)
            moment=profile*np.mean((t-1)*xh**2+(t+1)*yh**2)
            m_out=(f[:,0]+f[:,1])*np.mean(t*signal**2)/k**2+f[:,2]*np.mean(t*history**2)
            # Project sampled news at one point inside each cap, removing
            # only the known beam pattern. No other cap contributes.
            read=[]
            for i in range(3):
                R=caps[caps[:,i].argmax()]
                trace=R[0]*signal+R[1]*signal+R[2]*history
                dims=2 if i<2 else 4
                read.extend(h[:,:dims].T@trace/len(t)/R[i])
            worst=np.maximum(worst,[abs(w@out-2),peak(inc-out),peak((w*out)@n),
                                     max(peak(moment),peak(m_out)),peak(read-np.r_[o,o,g])])
        print(k,16,*(f"{v:.3e}" for v in worst))
        assert max(worst)<1.e-8
    print("Disjoint angular data passed. No bulk propagation or automatic refocusing.")

if __name__=="__main__":
    audit()
