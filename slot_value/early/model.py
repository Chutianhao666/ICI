"""One detected/associated UE. SI time, excess delay in ns. Frequency in Hz."""
import numpy as np
from types import SimpleNamespace as NS

N, DF, NR = 256, 15000., 1024
K = np.arange(-36, 36)
CP = np.full(14,18)
CP[[0,7]] = 20
END = (N+CP).cumsum()/(N*DF)
T = END - (N+1)/(2*N*DF)
T -= T[2]
SAMPLE = (np.arange(N)-(N-1)/2)/(N*DF)
PIL = [2,11]
N0 = 10**-1.5
F = np.arange(-50,51,25)
V = np.arange(-1850,1851,50)
D = np.arange(50,401,50)
ABS = np.arange(-1900,1901,25)
KR = np.arange(-419,420)
TR = (np.arange(NR)-(NR-1)/2)/(NR*1250)
Q = np.arange(839)
Z = np.fft.fft(np.exp(-1j*np.pi*129*Q*(Q+1)/839))/np.sqrt(839)
def ph(x):
    return np.exp(2j*np.pi*x)
def qpsk(rng,shape):
    return ((1+1j)*1j**rng.integers(0,4,shape))/np.sqrt(2)
P = qpsk(np.random.default_rng(912),(2,72))
P[:,1::2]=0

def ra(d,f):
    z=np.zeros((len(d),NR),complex)
    z[:,KR]=Z*ph(-d[:,None]*1e-9*1250*KR)
    return np.fft.ifft(z)*NR/np.sqrt(839)*ph(f[:,None]*TR)

def ofdm(x,d,f,ix):
    # Circular shifts within CP. Retain all 72 tones, including pilot holes.
    z=np.zeros((len(d),len(ix),N),complex)
    z[:,:,K]=x*ph(-d[:,None,None]*1e-9*DF*K)
    z=np.fft.ifft(z)*ph(f[:,None,None]*(T[ix,None]+SAMPLE))
    return np.fft.fft(z)[:,:,K]

# speed, geometry error (-1 for unavailable), nominal delay, power, preamble state,
# stress, timing error bound (ns), PRACH SNR, delay jitter bound, PUSCH echo
CASES={
 'base':(350,50,100,-3.14,'same',0,0,0,20,1),
 'speed':(350,-1,100,-3.14,'same',0,0,0,20,1),
 'weak':(350,50,282.813,-10.9,'same',0,0,0,20,1),
 'short':(350,50,60,-3.14,'same',0,0,0,10,1),
 'lowR':(350,50,100,-3.14,'same',0,0,-10,20,1),
 'timing':(350,50,100,-3.14,'same',0,20,0,20,1),
 'drift':(350,50,100,-3.14,'drift',0,0,0,20,1),
 'birth':(350,50,100,-3.14,'none',0,0,0,20,1),
 'change':(350,50,100,-3.14,'new',0,0,0,20,1),
 'alias':(500,50,100,-3.14,'same',1,0,0,20,1),
 'null':(350,50,100,-3.14,'none',0,0,0,20,0),
 'loss':(350,50,100,-3.14,'same',0,0,0,20,0),
 'ongrid':(350,50,100,-3.14,'same',0,0,0,0,1),
}
def simulate(name,n,seed,*,jump_hz=None):
    speed,e,d0,p,state,stress,te,snr,jitter,present=CASES[name]
    rng=np.random.default_rng(seed)
    def u():return rng.uniform(-1,1,n)
    def noise(z,v):
        return z+np.sqrt(v/2)*(rng.normal(size=z.shape)+1j*rng.normal(size=z.shape))
    fd=speed/3.6*1.97e9/299792458
    x=u()*(4 if stress else 500)
    los=-fd*x/np.sqrt(x*x+50**2+21.8**2)
    pred=los+e*u()
    uv=u()
    v=np.sign(uv)*(730+90*np.abs(uv)) if stress else fd*uv-los
    assert np.max(abs(v+los))<=fd+1e-9
    allow=abs(V+pred[:,None])<=fd+e+25 if e>=0 else np.tile(abs(V)<=2*fd+25,(n,1))
    assert (np.where(allow,abs(v[:,None]-V),np.inf).min(1)<=25.000001).all()
    f,fr=50*u(),50*u()
    d=d0+jitter*u()
    t0,tr=te*u(),te*u()
    other=fd*u()-los
    shift=np.clip(v+100*u()+los,-fd,fd)-los
    vr={'new':other,'drift':shift}.get(state,v)
    # Controlled jump: draw the lower Doppler in the intersection of the
    # physical intervals. Keeping both rays feasible avoids clipping large jumps.
    if jump_hz is not None:
        if not (0 <= jump_hz <= 2*fd) or not present or stress or state != 'same':
            raise ValueError("jump requires two active paths and a feasible separation")
        lower=-fd-los+(uv+1)*(fd-jump_hz/2)
        v=lower+np.where(other+los>=0,jump_hz,0)
        vr=lower+np.where(other+los<0,jump_hz,0)
        assert np.all(np.abs(v+los)<=fd+1e-9) and np.all(np.abs(vr+los)<=fd+1e-9)
    a,b,ar,br=[ph(u()) for _ in range(4)]
    b*=10**(p/20)*present
    br*=10**(p/20)*(state!='none')
    rvar=10**(-snr/10)
    r=noise(ar[:,None]*ra(tr,fr)+br[:,None]*ra(tr+d,fr+vr),rvar)
    data=qpsk(rng,(n,14,72))
    data[:,PIL,:]=P
    y=noise(a[:,None,None]*ofdm(data,t0,f,np.arange(14))+
            b[:,None,None]*ofdm(data,t0+d,f+v,np.arange(14)),N0)
    receive=NS(y=y,r=r,rvar=rvar,allow=allow)
    truth=NS(d=d,f=f,v=v,vr=vr,x=data,present=present)
    return receive,truth
