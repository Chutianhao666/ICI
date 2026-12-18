"""Local information using analytic derivatives and independent central differences."""
import numpy as np
from model import P,T,PIL,SAMPLE,DF,K,N,KR,Z,TR,NR,ph,N0
from checks import raw
from study import write

def deriv(kind,d,f):
    if kind=='R':
        z=np.zeros(NR,complex)
        z[KR]=Z*ph(-KR*d*1250e-9)
        t=TR
        ramp=NR/np.sqrt(len(KR))*ph(f*t)
        h=np.fft.ifft(z)*ramp
        hd=np.fft.ifft(np.fft.fftfreq(NR)*NR*(-2j*np.pi*1250e-9)*z)*ramp
        hf=h*(2j*np.pi*t)
    else:
        ix=PIL[:int(kind)]
        z=np.zeros((len(ix),N),complex)
        z[:,K]=P[:len(ix)]*ph(-K*d*DF*1e-9)
        t=T[ix,None]+SAMPLE
        ramp=ph(f*t)
        wave=np.fft.ifft(z)*ramp
        h=np.fft.fft(wave)[:,K].ravel()
        zd=z.copy()
        zd[:,K]*=-2j*np.pi*K*DF*1e-9
        hd=np.fft.fft(np.fft.ifft(zd)*ramp)[:,K].ravel()
        hf=np.fft.fft(wave*(2j*np.pi*t))[:,K].ravel()
    eps=.001
    plus=raw(kind,np.array([d,d+eps,d-eps,d,d]),np.array([f,f,f,f+eps,f-eps]))
    np.testing.assert_allclose([h,hd,hf],[plus[0],(plus[1]-plus[2])/(2*eps),(plus[3]-plus[4])/(2*eps)],atol=1e-9)
    return h,hd,hf

def efim(kind,d,v,p,phase):
    a,_,af=deriv(kind,0,0)
    b,bd,bf=deriv(kind,d,v)
    x=np.stack([a,b],axis=1)
    slopes=np.stack([af,bf,bd],axis=1)
    slopes-=x@np.linalg.lstsq(x,slopes,rcond=None)[0]
    scale=ph(phase)[:,None]*10**(p/20)
    u=slopes[:,0]+scale*slopes[:,1]
    derivatives=np.stack([scale*slopes[:,2],scale*slopes[:,1]],axis=2)
    # Remove the remaining real common CFO slope.
    coeff=(u.conj()[:,:,None]*derivatives).sum(1).real/(abs(u)**2).sum(1)[:,None]
    y=derivatives-u[:,:,None]*coeff[:,None,:]
    return (2/(1 if kind=='R' else N0))*(y.conj().transpose(0,2,1)@y).real

def main():
    phases=np.arange(32)/32
    pp,pr=np.meshgrid(phases,phases)
    rows=[]
    for d,p in [(50,-3.14),(100,-3.14),(200,-3.14),(282.813,-10.9)]:
        for v in [0,300,778,1100]:
            r=efim('R',d,v,p,pr.ravel())
            for end in ['1','2']:
                b=efim(end,d,v,p,pp.ravel())
                for key,m in [('I',b),('JD',b+r),('R',r)]:
                    if key=='R' and end=='2':continue
                    assert np.all(np.linalg.eigvalsh(m)>0)
                    sd=np.sqrt(np.diagonal(np.linalg.inv(m),axis1=1,axis2=2))
                    rows.append(dict(d_ns=d,p_db=p,v_hz=v,pilots=end if key!='R' else 0,method=key,
                                     d50=np.median(sd[:,0]),v50=np.median(sd[:,1]),
                                     d90=np.quantile(sd[:,0],.9),v90=np.quantile(sd[:,1],.9)))
    write('efim.csv',rows)
if __name__=='__main__': main()
