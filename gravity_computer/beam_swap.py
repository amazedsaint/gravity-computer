"""Local analog detector exchange. Angles in radians, offsets in contrast units."""
import numpy as np
from .handoff import contrast

ORDER = np.array([1.,-1.,-1.,1.])
SLOT = .025


def block(wheel, reference, *, gains=(.99,1.01), pedestal=0., beam_skew=0.,
          route=(0.,0.), clip_first=False):
    """Four successive direct, exchanged, exchanged, direct readings.

    Each input angle is constant or has a trailing axis of length four.
    Gains belong to the two detectors. A beam imbalance instead travels with
    the corresponding mirror. The pedestal is A minus B before reversal.
    """
    w = contrast(np.asarray(wheel)+route[0])*(1+beam_skew)
    r = contrast(np.asarray(reference)+route[1])*(1-beam_skew)
    a = np.where(ORDER>0,w,r)
    b = np.where(ORDER>0,r,w)
    slots = 12500*ORDER*(gains[0]*a-gains[1]*b+pedestal)
    if not np.isfinite(slots).all():
        raise ValueError('finite readings required')
    avg = np.mean(np.clip(slots,-20,20) if clip_first else slots,axis=-1)
    return slots, np.clip(avg,-20,20)


def track(wheel,reference,**params):
    """Frozen-angle approximation to one four-slot block for the slow wheel model."""
    return block(np.asarray(wheel)[...,None],np.asarray(reference)[...,None],**params)[1]
