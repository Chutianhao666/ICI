"""Independent algebra, timing causality and noiseless consistency checks."""
import numpy as np
from model import *
from receiver import Bank, prepare, solve, soft
from study import methods

def raw(k,d,f):
    if k=='R':return ra(d,f)
    if k=='diag':return (P*ph(f[:,None,None]*T[PIL,None]-d[:,None,None]*1e-9*DF*K)).reshape(len(d),-1)
    return ofdm(P[:int(k)],d,f,PIL[:int(k)]).reshape(len(d),-1)

def check():
    rng=np.random.default_rng(318)
    banks={k:Bank(k) for k in ['1','2','diag','R']}
    o,t=simulate('base',4,1172)
    pre=prepare(banks['R'],o)
    for k,b in banks.items():
        z=o.r if k=='R' else o.y[:,PIL[:1 if k=='1' else 2]].reshape(4,-1)
        proj=b.project(z,1.)
        assert np.all(proj.s.max((1,2,3))<np.sum(abs(z)**2,1)+1e-7)
        err=0.
        for _ in range(150):
            i=rng.integers(len(V))
            j=rng.integers(len(F))
            l=rng.integers(len(D))
            x=raw(k,np.array([0,D[l]]),np.array([F[j],F[j]+V[i]])).T
            co=np.linalg.lstsq(x,z.T,rcond=None)[0]
            ref=np.sum(abs(x@co)**2,0)
            est=b.pick(proj,np.full((4,1), (i*len(F)+j)*len(D)+l))
            err=max(err,np.max(abs(ref-proj.s[:,i,j,l])),
                    np.max(abs(co-np.vstack([est.a.T,est.b.T]))))
        print(k,'rank',b.basis.shape[1],'max atom residual',b.err,'max LS discrepancy',err)
        assert err<1e-6
    for end in [3,7,12]:
        for m in methods(end):
            bank=banks['diag' if m=='diag' else '1' if end<12 else '2']
            a=solve(bank,o,m,end,pre)
            cut=NS(y=o.y[:,:end],allow=o.allow)
            b=solve(bank,cut,m,end,pre)
            for key in vars(a):np.testing.assert_allclose(vars(a)[key],vars(b)[key],atol=1e-8)
    x=qpsk(rng,(2,2,72))
    h=ph(rng.uniform(size=(2,4,2,72)))
    const=(1+1j)*1j**np.arange(4)/np.sqrt(2)
    brute=np.log(np.exp(-abs(x[:,None,:,:,None]-h[:,:,:,:,None]*const)**2/N0).mean(-1)).sum((2,3))
    val=soft(x,h)-x[0].size*np.log(4)-np.sum(abs(x)**2,(1,2))[:,None]/N0
    np.testing.assert_allclose(brute,val,atol=1e-9)
    for k in ['1','2','R']:
        b=banks[k]
        atoms=raw(k,np.array([0,100]),np.array([25,-725]))
        proj=b.project(atoms[[0]]+.6j*atoms[[1]],1.)
        assert np.unravel_index(proj.s.argmax(),proj.s.shape)==(0,22,3,1)
    print('Noiseless grid, truncation and marginal QPSK checks passed.')
if __name__=='__main__':check()
