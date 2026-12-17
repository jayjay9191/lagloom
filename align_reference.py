"""Independent Fourier shift/clock reference, via the public LagLoom CLI."""
from pathlib import Path
import json, subprocess, sys
import numpy as np

root=Path(sys.argv[1] if len(sys.argv)>1 else '.')
w=1024
n=16*w

def run(cases,*flags,code=0):
    job=subprocess.run(['node','cli.cjs',*map(str,flags)],cwd=root,text=True,capture_output=True,
                       input='\n'.join(map(json.dumps,cases)))
    assert job.returncode==code,(job.returncode,job.stderr[:300],job.stdout[:150])
    rows=list(map(json.loads,job.stdout.splitlines()))
    assert len(rows)==len(cases)
    return rows

def synth(d,sign,band=.45):
    # Same analytic trigonometric polynomial on grids of two different sizes.
    # X(k) is independent of the time grid, with support strictly below Nyquist.
    rng=np.random.default_rng(121308+d+sign)
    z=rng.normal(size=int(band*n))+1j*rng.normal(size=int(band*n))
    z[:int(.005*n)]=0
    nb=n+sign*n//(2*w)
    def read(m): return np.fft.irfft(z,m)*m/n**0.5/8
    a=read(n)[:12*w+max(-d,0)]
    b=np.roll(read(nb),d)[:12*w+max(d,0)]
    return a,b

def data(a,b):return dict(a=a.tolist(),b=b.tolist(),limit=24)
def rmse(a,b):return np.mean((a-b)**2)**.5

# Each start and length is fixed independently of the reported fit.
improvements=[]
start=3*w
count=6*w
for d in [-2*w,0,2*w]:
    cases=[data(*synth(d,s)) for s in [-1,0,1]]
    reports=run(cases,'--drift',w,d)
    aligned=run(cases,'--align',w,d,start,count)
    for s,c,r,y in zip([-1,0,1],cases,reports,aligned):
        a,b=np.array(c['a']),np.array(c['b'])
        target=a[start:start+count]
        direct=rmse(target,b[start:start+count])
        static=rmse(target,b[start+d:start+d+count])
        err=rmse(target,y)
        assert len(y)==count and np.isfinite(y).all()
        assert abs(r['ppm']-s*1e6/(2*w))<1e-8 and abs(r['offset']-d)<1e-3
        print(f"delay={d:+5d} rate={s*1e6/(2*w):+10.5f} ppm  RMSE raw={direct:.7f} static={static:.7f} aligned={err:.7f}")
        if not s:
            assert err==static==0
        else:
            assert err<0.05*static
            improvements.append(1-err/static)
print(f"PASS 3 static controls, 6 drift cases. RMSE reduction vs exact static delay: {min(improvements):.3%} to {max(improvements):.3%}.")

# A large finite gain must not change the clock or cause intermediate
# overflow when the normalized result remains representable.
a,b = synth(0, 1)
gain = 1.15e308
b = b / np.max(np.abs(b))
unit, loud = run([data(a,b), data(a,b*gain)], '--align', w, 0, start, count)
assert np.max(np.abs(unit))*gain < np.finfo(float).max
np.testing.assert_allclose(np.array(loud)/gain,unit,rtol=0,atol=1e-12)
print("PASS finite high-gain alignment against unit-scale output")

# Window 5 is silent. Window 8 has a loud but incorrect shift. Their centers
# may not be bridged, even if both ends of the request are on accepted windows.
a,b=synth(0,1)
b[5*w:6*w]=0
b[8*w:9*w]=np.roll(b[8*w:9*w],13)
case=data(a,b)
fit=run([case],'--drift',w,0)[0]
assert fit['skipped_windows']==[5] and fit['outlier_windows']==[8],fit
assert [(x['a_start'],x['a_end']) for x in fit['spans']]==[(511.5,4607.5),(6655.5,7679.5),(9727.5,11775.5)]
for left,length in [(4*w,3*w+1),(7*w,3*w+1),(5*w,1),(8*w,1),(0,1),(12*w-1,1),
                    (512,1),(4*w,512),(6656,1),(11775,1)]:
    assert run([case],'--align',w,0,left,length,code=2)==[None],(left,length)
for left in (w,7*w,10*w):
    chunk,=run([case],'--align',w,0,left,64)
    assert len(chunk)==64 and np.isfinite(chunk).all()
print("PASS 10 gap, outlier and filter-boundary rejections, 3 accepted interiors.")
