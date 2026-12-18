"""All inputs to the receiver come from the observed samples or known configuration."""
import numpy as np
from types import SimpleNamespace as NS
from model import (P, PIL, F, V, D, ABS, T, K, DF, NR, N0, ra, ofdm, ph)

class Bank:
    def __init__(self,kind):
        self.kind=kind
        d,w=np.meshgrid(D,ABS,indexing='ij')
        d=np.r_[F*0,d.ravel()]
        w=np.r_[F,w.ravel()]
        if kind=='R':
            z=ra(d,w)
        elif kind=='diag':
            z=(P*ph(w[:,None,None]*T[PIL,None]-d[:,None,None]*1e-9*DF*K)).reshape(len(d),-1)
        else:
            m=int(kind)
            z=ofdm(P[:m],d,w,PIL[:m]).reshape(len(d),-1)
        # Cache a low-rank basis for the entire known waveform dictionary.
        _,s,vh=np.linalg.svd(z,full_matrices=False)
        rank=np.sum(s>s[0]*1e-11)
        self.basis=vh[:rank].conj().T.copy()
        small=z@self.basis
        self.err=np.max(np.linalg.norm(small@self.basis.conj().T-z,axis=1)/np.linalg.norm(z,axis=1))
        assert self.err<1e-8
        norm=np.linalg.norm(small,axis=1)
        unit=small/norm[:,None]
        self.cor=unit.conj().T.copy()
        self.i=len(F)+np.arange(len(D))[None,None,:]*len(ABS)+((V[:,None,None]+F[None,:,None]-ABS[0])//25)
        self.g=(unit[:len(F)].conj()@unit.T)[np.arange(len(F))[None,:,None],self.i]
        self.den=1-abs(self.g)**2
        assert self.den.min()>1e-5
        self.n=norm
    def project(self,z,var):
        corr=(z@self.basis)@self.cor
        a=corr[:,:len(F)]
        res=corr[:,self.i]-self.g.conj()*a[:,None,:,None]
        score=(abs(a[:,None,:,None])**2+abs(res)**2/self.den)/var
        return NS(s=score,a=a,res=res,one=(abs(a)**2).max(1)/var)
    def pick(self,p,h):
        j=np.arange(len(h))[:,None]
        v=h//(len(F)*len(D))
        f=(h//len(D))%len(F)
        d=h%len(D)
        b=p.res[j,v,f,d]/self.den[v,f,d]
        a=(p.a[j,f]-self.g[v,f,d]*b)/self.n[f]
        return NS(v=V[v],f=F[f],d=D[d],a=a,b=b/self.n[self.i[v,f,d]])

def profile(s):
    z=s.reshape(len(s),len(V),-1)
    return z.max(2),z.argmax(2)+np.arange(len(V))*z.shape[2]

def shortlist(score,k):
    # Same four separated proposals as the previous pure PUSCH baseline.
    z=score.copy()
    j=np.arange(len(z))
    cols=[]
    for _ in range(min(4,k)):
        h=z.argmax(1)
        h=np.where(np.isfinite(z[j,h]),h,score.argmax(1))
        cols.append(h)
        z[abs(V-V[h,None])<250]=-np.inf
    if k>4:
        z=score.copy()
        for h in cols:z[j,h]=-np.inf
        cols.extend(np.argsort(-z,axis=1)[:,:k-4].T)
    return np.stack(cols,axis=1)

def channel(u,ix):
    return (u.a[:,:,None,None]*ph(u.f[:,:,None,None]*T[ix,None])+
            u.b[:,:,None,None]*ph((u.f+u.v)[:,:,None,None]*T[ix,None]
                                  -u.d[:,:,None,None]*1e-9*DF*K))

def soft(z,h):
    # Exact uniform QPSK log sum over symbols for a diagonal channel.
    a=(np.sqrt(2)/N0)*z[:,None,:,:]*h.conj()
    def lc(x):
        y=np.abs(x)
        return y+np.log1p(np.exp(-2*y))
    return (lc(a.real)+lc(a.imag)-abs(h)**2/N0).sum((2,3))

def prepare(rb,o):
    p=rb.project(o.r,o.rvar)
    return p.s.max(axis=2),p.one

def solve(bank,o,method,end,pre=None):
    # end is the number of complete symbols available, never read future data.
    pilots=[i for i in PIL if i<end]
    p=bank.project(o.y[:,pilots,:].reshape(len(o.y),-1),N0)
    j=np.arange(len(o.y))
    s,idx=profile(p.s)
    s[~o.allow]=-np.inf
    detect=s.max(1)-p.one
    if method in ['I','diag']:
        h=idx[j,s.argmax(1)]
    elif method in ['J','JD']:
        sr,one=pre
        if method=='J':
            score=s+sr.max(2)
            h=idx[j,score.argmax(1)]
            detect=score.max(1)-p.one-one
        else:
            score=p.s+sr[:,:,None,:]
            score[~o.allow]=-np.inf
            z=score.reshape(len(j),-1)
            h=z.argmax(1)
            detect=z[j,h]-p.one-one
    else:
        ids=np.array([i for i in range(end) if i not in PIL])
        if method=='Q7':
            candidates=shortlist(s,7)
        elif method=='Qall':
            candidates=np.broadcast_to(np.arange(len(V)),s.shape)
        else:raise ValueError(method)
        h=idx[j[:,None],candidates]
        ch=channel(bank.pick(p,h),ids)
        sc=s[j[:,None],candidates]+soft(o.y[:,ids,:],ch)
        h=h[j,sc.argmax(1)]
    out=bank.pick(p,h[:,None])
    out.detect=detect
    return out
