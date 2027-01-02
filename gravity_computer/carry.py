"""Serial clock, shared carry rotors and end-of-run history checks."""
import numpy as np
from .balanced import AND, NAND, LEVEL, BIAS, K, drive, torque

TILE = ('.N...N.&.', 'N.&.&.N.&', '.N.&.N.N.', 'N...N.&..',
        '.N.N.N.&.', '&.&.&.N..', '.&.N...&.', '&.N.N....',
        '.N.&.&.N.', '&...N.&.N', '...N.&..&', '.&..N.N..',
        '..N..&.&.', '.N....&.N', '.....&.N.', '&.....N..')

COMPACT = ('.....&.', '..&.N.&', '.&.N.N.', '..N.&..',
           '.N.N.N.', '&.N.&.&', '.N.&.&.', '&.&.N..',
           '.&.N.&.', '..N.&.N', '.&.&.N.', '&.&.N..')


def program(width, tile=TILE):
    """One-based gate sites, guard zero. Only the last carry is unconsumed."""
    if type(width) is not int or width < 1 or tile not in (TILE, COMPACT):
        raise ValueError("expected a positive width and a supported tile")
    stride = len(tile[0])-1
    return [{stride*j+i: NAND if op=='N' else AND
             for i,op in enumerate(row,1) if op!='.'}
            for j in range(width) for row in tile]


def prepare(width, a, b, cin=0, tile=TILE):
    program(width,tile)
    if any(type(k) is not int or not 0<=k<limit
           for k,limit in [(a,1<<width),(b,1<<width),(cin,2)]):
        raise ValueError("operands must fit and carry must be a bit")
    d = len(tile[0])-1
    state = np.ones(d*width+3,bool)
    state[1] = cin
    for j in range(width):
        state[d*j+1+d//2] = (a>>j)&1
        state[d*j+d+1] = (b>>j)&1
    return state


def logic(bits, rows):
    """Discrete oracle for comparison only, including every intermediate write."""
    q = np.array(bits,bool)
    trace = []
    for row in rows:
        i = np.array(list(row))
        q[...,i] = (q[...,i-1] & q[...,i+1]) ^ (np.array(list(row.values()))==NAND)
        trace.append(q[...,i])
    return q, np.concatenate(trace,axis=-1)


def settled(bits, rows, coupling=1.):
    """One force evaluation per constant command, no intermediate sign tests."""
    cmd = np.where(bits,LEVEL,-LEVEL)
    samples = []
    for row in rows:
        i = list(row)
        cmd[...,i] = BIAS
        x = BIAS+coupling*torque(cmd)[...,i]/K
        samples.append(x)
        cmd[...,i] = np.array(list(row.values()))*drive(x)
    return cmd+coupling*torque(cmd)/K, np.concatenate(samples,axis=-1)


# Indexed by cin + 2*a + 4*b. These retained sites never serve as the
# outgoing shared wheel. The inverse is for a terminal observer only.
MASKS = (0x96,0x96,0xfb,0xae,0xf7,0x17,0xe8,0xff,0xe8)
INVERSE = {tuple(bool((m>>k)&1) for m in MASKS[:8]): k for k in range(8)}


def recover(labels):
    """Check final words and reconstruct (a,b,cin,result) from discrete labels."""
    q = np.asarray(labels)
    if (q.ndim!=1 or len(q)<11 or (len(q)-3)%8 or not np.isin(q,[0,1]).all()
            or not q[0] or not q[-1]):
        raise ValueError("invalid line")
    a = b = result = 0
    for j,i in enumerate(range(1,len(q)-2,8)):
        k = INVERSE.get(tuple(q[i:i+8]))
        if k is None or (j and k%2!=carry):
            raise ValueError("invalid history")
        if j==0:
            cin = k%2
        a += ((k>>1)&1)<<j
        b += (k>>2)<<j
        carry = k.bit_count()//2
        result += int(q[i])<<j
    if carry!=q[-2]:
        raise ValueError("invalid final carry")
    return a,b,cin,result+carry*(1<<(j+1))
