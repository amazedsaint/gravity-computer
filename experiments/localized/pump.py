"""Finite common pump, four independent vacuum evolutions, no signal reset."""
import argparse
import json
import math
from itertools import combinations
import numpy as np
from scipy.ndimage import map_coordinates
from receiver import packet, factory, solver
from evolution import initial, load_row, read, FOLD, SIGNS, PORTS, tt

PAIRS=list(combinations(range(3),2))
TARGET=np.array([-1.,-1.,-1.,1.])


def extraction(u,h,radius,rings=24):
    """Weighted radial characteristics of the transverse traceless spatial metric.
    This finite-coordinate diagnostic has neither a Bondi nor a flux normalization.
    """
    mu,w=np.polynomial.legendre.leggauss(rings)
    phi=np.arange(2*rings)*np.pi/rings
    z,t=np.meshgrid(mu,phi,indexing='ij')
    z,t=z.ravel(),t.ravel()
    rho=np.sqrt(1-z*z)
    n=np.array([rho*np.cos(t),rho*np.sin(t),z])
    frame=np.stack([np.array([z*np.cos(t),z*np.sin(t),-rho]),
                    np.array([-np.sin(t),np.cos(t),np.zeros_like(t)])])
    weight=np.sqrt(np.repeat(w,2*rings)/(4*rings))
    origin=(np.array(u.shape[1:])-1)[:,None]/2
    def sample(k,r):
        p=origin+n*(r/h)
        if p.min()<0 or np.any(p>2*origin):
            raise ValueError('shell outside grid')
        return map_coordinates(u[k],p,order=1)
    def transverse(M):
        q=np.einsum('ain,bjn,ijn->abn',frame,frame,M)
        return np.array([.5*(q[0,0]-q[1,1]),q[0,1]])*weight
    V=np.empty((3,3,n.shape[1]))
    W=np.empty_like(V)
    for i,j in zip(*np.triu_indices(3)):
        k=FOLD[i+1,j+1]
        V[i,j]=V[j,i]=radius*sample(k+10,radius)
        W[i,j]=W[j,i]=((radius+h)*sample(k,radius+h)
                        -(radius-h)*sample(k,radius-h))/(2*h)
    return np.stack([transverse(V-W),transverse(V+W)]).reshape(2,-1)


def gram(A):
    return (A@A.T).tolist()


def distances(A):
    return [float(np.linalg.norm(A[i]-A[j])) for i,j in PAIRS]


def port_data(data,width,eps):
    r=data[0][1]
    take=np.sum(r*r,axis=-1)<width**2
    xyz=(r[take]/width).T
    template=tt(*xyz,(0,0,1)).ravel()/width
    child=factory(.00285,1,eps,-.00019665,0.,'none')(
        xyz[0]-1.5,xyz[1],xyz[2])[0].ravel()/width
    norm=np.linalg.norm(template)
    Z=template/norm
    A=child/norm
    X=np.stack([k[take].ravel() for k,_,_ in data])/norm
    m=((X[3]-X[1])-(X[2]-X[0]))/4
    delta=X[1:3]-X[0]
    # Remove both within-answer contrasts before computing the available gain.
    coeff=np.linalg.lstsq(delta.T,m,rcond=None)[0]
    residual=m-coeff@delta
    def test(target):
        return dict(projection=(X@target/(target@target)).tolist(),
                    relative=(np.linalg.norm(X-eps*TARGET[:,None]*target,axis=1)
                              /(eps*np.linalg.norm(target))).tolist())
    return dict(width=width,z=test(Z),child=test(A),history=distances(X),
                norms=np.linalg.norm(X,axis=1).tolist(),
                gram=gram(np.vstack([delta,m])),mixed=float(np.linalg.norm(m)),
                blind=2*float(np.linalg.norm(residual)),
                gauge=[float(g[1]) for _,_,g in data])


def run(args):
    eps,n,p=args.eps,args.n,args.pump
    h=1/n
    shape=tuple(2*(L+args.margin)*n for L in (4,5,4))
    axes=tuple((np.arange(m)+.5-m/2)*h for m in shape)
    bits=factory(.00285,1,eps,-.00019665,0.,'none')
    common=[]
    def make(x,y,z,tilt=False):
        a,b=bits(x,y,z)
        if args.erase:
            a*=0
            b*=0
        if args.polar=='R':
            aux=packet(2*x,2*y,2*z,0,1,0)
        else:
            aux=packet(2*x,2*y,2*z,1,0,0)
        aux*=2*p/eps
        assert not np.any(aux*(a+b))
        common.append(aux)
        return a+aux,b
    meta={}
    metric,w,left,right=initial(axes,h,eps,False,make,meta)
    aux=common[0]
    left=left-aux
    evolve=solver(False)
    u=np.empty((20,)+shape)
    data=[[],[]]
    outgoing=[]
    late=getattr(args,"late",False)
    times=((2.4,2.),(2.65,2.25)) if late else ((1.72,3.),(1.97,3.25))
    for a,b in (SIGNS[:1] if args.erase else SIGNS):
        # a*(left+a*aux) = a*left + aux. All rows share the conformal solve.
        load_row(u,metric,w,left+a*aux,right,a,b,eps,h)
        last=0
        shell=[]
        for t,radius in times:
            steps=math.ceil((t-last)*n/args.cfl)
            if evolve(u,*shape,h,(t-last)/steps,steps) or not np.isfinite(u).all():
                raise RuntimeError('evolution failed')
            shell.append(extraction(u,h,radius))
            last=t
        outgoing.append(shell)
        for group,center in zip(data,PORTS):
            group.append(read(u,axes,h,center,eps,fields=True))
    if args.erase:
        data=[group*4 for group in data]
        outgoing*=4
    shells=np.array(outgoing)
    contrasts=[]
    for i,j in PAIRS:
        d=shells[i]-shells[j]
        contrasts.append(gram(d.reshape(4,-1)))
    result=dict(config=vars(args),**meta,ports=[[port_data(group,wid,eps)
        for wid in (1.,.5)] for group in data],shell_grams=contrasts)
    if late:
        mixed=((shells[3]-shells[2])-(shells[1]-shells[0]))/4
        result["shell_mixed"]=gram(mixed.reshape(4,-1))
    print(json.dumps(result,allow_nan=False,separators=(',',':')),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n',type=int,default=8)
    parser.add_argument('--eps',type=float,default=.01)
    parser.add_argument('--pump',type=float,default=0.)
    parser.add_argument('--polar',choices=['D','R'],default='R')
    parser.add_argument('--margin',type=int,default=0)
    parser.add_argument('--cfl',type=float,default=.32)
    parser.add_argument('--erase',action='store_true')
    parser.add_argument('--late',action='store_true',default=argparse.SUPPRESS)
    args=parser.parse_args()
    assert args.n>=6 and args.eps>0 and not (args.erase and args.pump==0)
    run(args)
