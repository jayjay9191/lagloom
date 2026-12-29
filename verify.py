"""Independent NumPy oracle against the public JSONL interface. No shared FFT code."""
import json, subprocess
from fractions import Fraction
from statistics import median
import numpy as np

rng = np.random.default_rng(202612)
def batch(cases, *flags):
    p = subprocess.run(["node","cli.cjs",*flags],text=True,capture_output=True,
                       input="".join(json.dumps(x)+"\n" for x in cases))
    rows = list(map(json.loads,p.stdout.splitlines()))
    assert len(rows)==len(cases), p.stderr
    assert p.returncode == (2 if None in rows else 0), (p.returncode, p.stderr)
    return rows

def oracle(a,b,limit):
    n = 1 << (len(a)*2-2).bit_length()
    cross = np.conj(np.fft.rfft(a-a.mean(),n))*np.fft.rfft(b-b.mean(),n)
    m = np.abs(cross)
    phase = np.divide(cross,m,out=np.zeros_like(cross),where=m>m.max()*1e-12)
    curve = abs(np.fft.irfft(phase,n)[np.arange(-limit,limit+1)])
    lag = int(curve.argmax())-limit
    rho = np.corrcoef(a[max(-lag,0):len(a)-max(lag,0)],b[max(lag,0):len(a)-max(-lag,0)])[0,1]
    return lag, curve.max(),np.sort(curve)[-2],rho

cases,expected = [],[]
for n in [95,128,255,512,997,2048]:
    limit = n//3
    for i in range(40):
        lag = int(rng.integers(-limit,limit+1))
        a = rng.normal(size=n)
        b = rng.normal(scale=0.08,size=n)+2.4
        b[max(lag,0):n-max(-lag,0)] += (-1)**i*a[max(-lag,0):n-max(lag,0)]
        cases.append(dict(a=a.tolist(),b=b.tolist(),limit=limit))
        expected.append((lag,oracle(a,b,limit)))
errors = []
for (lag,ref),r in zip(expected,batch(cases)):
    assert r["lag"]==ref[0]==lag, (ref,r)
    errors.extend(abs(r[k]-v) for k,v in zip(["peak","runner","rho"],ref[1:]))
assert max(errors) < 1e-8, max(errors)
print(f"PASS {len(cases)} signed shifts, worst absolute score error {max(errors):.3g}")
cases = [dict(a=rng.normal(size=512).tolist(),b=rng.normal(size=512).tolist(),limit=128) for _ in range(64)]
assert all(not r["reliable"] for r in batch(cases))
print("PASS 64 unrelated pairs flagged for review")
a = rng.normal(size=9*1024)
for step in (-1,0,1):
    b = np.concatenate([np.roll(block,18+i*step) for i,block in enumerate(np.split(a,9))])
    b[1024:2048]=0
    b[4096:5120]=np.roll(b[4096:5120],37)
    result, = batch([dict(a=a.tolist(),b=b.tolist(),limit=96)],"--drift","1024")
    assert result["skipped_windows"]==[1] and result["outlier_windows"]==[4],result
    assert abs(result["max_error"]-37)<1e-6 and result["inlier_span"]==8192
    assert result["inliers"]==7 and abs(result["ppm"]-step*1e6/1024)<1e-6, result
print("PASS 3 blockwise drift cases with one dropout and one outlier")
assert batch([dict(a=[1]*32,b=[0]*32,limit=8),dict(a=[1],b=[],limit=2),{}]) == [None]*3
print("PASS 3 invalid or degenerate windows")

sample = json.loads(open("example.jsonl").read())
for args, data in [([],dict(sample,typo=True)),(["--drift","16","extra"], sample),([], {})]:
    result = subprocess.run(["node","cli.cjs",*args],input=json.dumps(data),text=True,capture_output=True)
    assert result.returncode==2, (args,result)
print("PASS strict schema and arguments")

# Independent band-limited shifts using the Fourier shift theorem.
offsets = np.linspace(-0.48,0.48,25)
cases = []
for d in offsets:
    a = rng.normal(size=2048)
    b = np.fft.irfft(np.fft.rfft(a)*np.exp(-2j*np.pi*np.fft.rfftfreq(len(a))*(4+d)))
    cases.append(dict(a=a.tolist(), b=(-b).tolist(), limit=64))
got = batch(cases)
errors = [abs(r["fractional"]-(4+d)) for r,d in zip(got,offsets)]
assert max(errors) < 0.05 and all(r["lag"]==4 for r in got), errors
print(f"PASS fractional shifts n={len(errors)} max error {max(errors):.4f} sample")

a = np.random.default_rng(421).normal(size=24*2048)
i = np.arange(len(a))
rates = [-120,-60,0,60,120]
cases = [dict(a=a.tolist(),b=np.interp((i-16)/(1+rate/1e6),i,a,left=0).tolist(),limit=64) for rate in rates]
errs = [abs(r["ppm"]-ppm) for ppm,r in zip(rates,batch(cases,"--drift","2048"))]
assert max(errs)<3, errs
print(f"PASS continuous resampling, 5 rates, worst error {max(errs):.4f} ppm")

# Simulated resampling around offsets outside the local search range.
for initial in (-8192,864):
    shifted = [dict(a=a.tolist(),b=np.interp((i-initial)/(1+rate/1e6),i,a,left=0,right=0).tolist(),limit=64)
               for rate in rates]
    rows = batch(shifted,"--drift","2048",str(initial+9))
    errors = [abs(r["ppm"]-rate) for r,rate in zip(rows,rates)]
    intercepts = [abs(r["offset"]-initial) for r in rows]
    print("offset",initial,"max ppm error",max(errors),"max intercept error",max(intercepts))
    assert max(errors)<6 and max(intercepts)<0.5,(errors,intercepts)
for value in ("0x10","1.0","2147483648","-2147483649","1e3"):
    p=subprocess.run(["node","cli.cjs","--drift","2048",value],input="{}",text=True,capture_output=True)
    assert p.returncode==2 and not p.stdout
periodic = []
for size in [257,512,1024]:
    for period in range(5,33):
        x = np.sin(2*np.pi*np.arange(size)/period) + rng.normal(scale=0.025,size=size)
        periodic.append(dict(a=x.tolist(), b=(-x).tolist(), limit=size//3))
assert all(not row["reliable"] for row in batch(periodic))
print("PASS 84 periodic ambiguity checks")

# Independently enumerate actual overlap correlations at all separated lags.
clips = np.random.default_rng(301)
cases = []
for shift in (-17, 0, 23):
    for _ in range(8):
        a = clips.normal(size=128)*np.linspace(1,0.08,128)
        b = np.roll(a,shift) + clips.normal(scale=0.03,size=128)
        cases.append(dict(a=a.tolist(),b=b.tolist(),limit=45))
for c,r in zip(cases,batch(cases)):
    a,b = c["a"],c["b"]
    candidates = {}
    for d in range(-c["limit"],c["limit"]+1):
        if abs(d-r["lag"])<=2: continue
        n = len(a)-abs(d)
        x,y = a[max(0,-d):][:n],b[max(0,d):][:n]
        candidates[d] = abs(np.corrcoef(x,y)[0,1])
    assert r["rival_lag"] == max(candidates,key=candidates.get),r
    assert abs(r["rival"]-max(candidates.values()))<1e-8,r
print("PASS",len(cases),"direct Pearson competitor rankings")

# Explicitly replay competing offsets in ordinary sample space.
cases = []
for period in (2,3,4,8,16):
    for gain in (1,-1):
        a = np.tile(np.arange(period,dtype=float), 256//period)
        cases.append(dict(a=a.tolist(),b=(a*gain).tolist(),limit=max(1,period-1 if period==2 else period)))
for c,r in zip(cases,batch(cases)):
    d = r["rival_lag"]
    assert not r["reliable"] and d is not None and d!=r["lag"] and abs(d)<=c["limit"],r
    n = len(c["a"])-abs(d)
    u = c["a"][max(0,-d):][:n]
    v = c["b"][max(0,d):][:n]
    assert abs(abs(np.corrcoef(u,v)[0,1])-r["rival"])<1e-8,r
print("PASS",len(cases),"competing offsets independently replayed")

reference = rng.normal(size=256).tolist()
ok = json.dumps(dict(a=reference, b=reference,limit=32))
uncertain = json.dumps(cases[0])
for rows,code in [([ok],0),([uncertain,ok],1),(["{}",uncertain],2),([uncertain,"{}"],2),([],2),
                  (["\ufeff"+ok],0),([ok,"\u00a0","\u2028"],2)]:
    p=subprocess.run(["node","cli.cjs","--check"],input="\n".join(rows),encoding="utf-8",capture_output=True)
    assert p.returncode==code and len(p.stdout.splitlines())==len(rows),(p,code)
for window in ["0x400","1e3","16.0"]:
    p=subprocess.run(["node","cli.cjs","--drift",window],input=ok,text=True,capture_output=True)
    assert p.returncode==2 and not p.stdout
print("PASS reliability check mode and decimal-only window syntax")

# Check the public JSON decoder and energy guard together on a full-size track.
plateau = [1.0]+[1.0-5e-12]*262143
assert batch([dict(a=plateau,b=plateau,limit=32)])==[None]
print("PASS full-size near-DC rejection through CLI")

# Direct overlap slices independently verify the sliding Pearson moments.
cases = []
for na,nb in [(63,131),(131,63),(96,71),(71,96)]:
    needed = (min(na,nb)+1)//2
    lo,hi = needed-na,nb-needed
    for d in [lo,lo+1,0,(nb-na)//2,nb-na,hi-1,hi]:
        a,b = rng.normal(size=na),rng.normal(size=nb)
        start,end = max(0,-d),min(na,nb-d)
        b[start+d:end+d] = -0.6*a[start:end]+0.11
        cases.append(dict(a=a.tolist(),b=b.tolist(),limit=max(-lo,hi)))
assert batch([dict(cases[0],limit=12)]) == [None]
for case,r in zip(cases,batch(cases,"--clip")):
    a,b = np.array(case["a"]),np.array(case["b"])
    needed = (min(len(a),len(b))+1)//2
    lags = np.arange(needed-len(a),len(b)-needed+1)
    n = 1 << (len(a)+len(b)-2).bit_length()
    cross = np.conj(np.fft.rfft(a-a.mean(),n))*np.fft.rfft(b-b.mean(),n)
    m = abs(cross)
    phase = np.divide(cross,m,out=np.zeros_like(cross),where=m>m.max()*1e-12)
    scores = abs(np.fft.irfft(phase,n)[lags])
    lag = int(lags[scores.argmax()])
    def rho(d):
        start,end = max(0,-d),min(len(a),len(b)-d)
        return np.corrcoef(a[start:end],b[start+d:end+d])[0,1]
    rival,second = max((abs(rho(d)),d) for d in lags if abs(d-lag)>2)
    assert r["lag"]==lag and r["rival_lag"]==second,r
    assert r["overlap"]==min(len(a),len(b)-lag)-max(0,-lag)
    np.testing.assert_allclose([r["rho"],r["peak"],r["runner"],r["rival"]],
                               [rho(lag),scores.max(),np.sort(scores)[-2],rival],atol=1e-9,rtol=0)
print("PASS",len(cases),"unequal windows vs NumPy and direct Pearson scan")

# Test all-zero overlaps after nonzero whole-track centering.
cases = []
for n in (63,94,101,127,128,165,199,225,256,385,512,513,779,997,1023):
    for tail in range(1,n//2+1,max(1,n//25)):
        for pulse in (np.ones(tail),np.linspace(0.3,1,tail)):
            a,b = np.zeros(n),np.zeros(n)
            a[-tail:],b[:tail] = pulse,pulse
            cases.append(dict(a=a.tolist(),b=b.tolist(),limit=n//2))
silent = 0
for c,r in zip(cases,batch(cases)):
    d,n = r["lag"],len(c["a"])
    a,b = c["a"][max(0,-d):min(n,n-d)],c["b"][max(0,d):min(n,n+d)]
    if np.ptp(a)==0 or np.ptp(b)==0:
        silent += 1
        assert r["rho"]==0 and not r["reliable"],r
assert silent
print("PASS",silent,"zero-variance overlaps among",len(cases),"endpoint pairs")

# Exact Theil-Sen reference in original sample coordinates.
patterns = [[0,1,0,2,0,3],[0,0,4,5,2,3],[3,2,5,4,0,0],[0,1,1,2,2],[0,-1,-1,-2,-2],[0,1,2,2,3],[1,3,2,0,0],[0,8,0,8,0,8],[3,None,4,3,3,2,2,2],[1,0,-1,None,-3,-4,-5,2]]
for baseline,w in [(-273,255),(0,512),(320,256)]:
    cases = []
    for ds in patterns:
        blocks = rng.normal(size=(len(ds),w))
        b = np.concatenate([np.roll(x,d) if d is not None else np.zeros(w) for x,d in zip(blocks,ds)])
        cases.append(dict(a=np.pad(blocks.ravel(),(max(0,-baseline),0)).tolist(),
                          b=np.pad(b,(max(0,baseline),0)).tolist(),limit=32))
    for ds,r in zip(patterns,batch(cases,"--drift",str(w),str(baseline))):
        ys = {i:baseline+d for i,d in enumerate(ds) if d is not None}
        xs = {i:max(0,-baseline)+i*w+Fraction(w-1,2) for i in ys}
        slope = median((ys[i]-ys[j])/(xs[i]-xs[j]) for i in ys for j in ys if i>j)
        offset = median(ys[i]-xs[i]*slope for i in ys)
        good = [i for i in ys if abs(ys[i]-xs[i]*slope-offset)<=1]
        if 2*len(good)<=len(ds) or 3*len(good)<2*len(ys):
            assert r is None
            continue
        assert r["inliers"]==len(good) and r["outlier_windows"]==[i for i in ys if i not in good],r
        # A whole-track shift must satisfy every trusted window, including
        # observations the trend discarded as edits. Check both closed ends.
        shifts=[s for s in range(min(ys.values())-1,max(ys.values())+2)
                if all(abs(s-y)<=1 for y in ys.values())]
        assert r.get("shift_range")==([shifts[0],shifts[-1]] if shifts else None),(ds,r.get("shift_range"),shifts)
        assert r["first_center"]==xs[good[0]] and r["last_center"]==xs[good[-1]],r
        assert abs(r["offset"]-offset)<1e-9 and abs(r["ppm"]-slope*1000000)<1e-9,r
        # Each vertex is a line through two corners of the tolerance strips.
        # Keep it only when every other inlier strip contains the same line.
        slopes, alternatives = [], []
        for i in ys:
            for j in ys:
                if j<=i: continue
                for di in [-1,1]:
                    for dj in [-1,1]:
                        s=(ys[j]+dj-ys[i]-di)/(xs[j]-xs[i])
                        c=ys[i]+di-s*xs[i]
                        if sum(abs(ys[k]-c-s*xs[k])<=1 for k in ys)>=len(good):
                            alternatives.append(s*1000000)
                        if all(abs(ys[k]-c-s*xs[k])<=1 for k in good):
                            slopes.append(s*1000000)
        np.testing.assert_allclose([r["min_ppm"],r["max_ppm"]],
                                   [float(min(slopes)),float(max(slopes))],atol=1e-9,rtol=0)
        assert (r["min_ppm"]<=0<=r["max_ppm"]) == (max(ys[i] for i in good)-min(ys[i] for i in good)<=2)
        np.testing.assert_allclose([r["consensus_min_ppm"],r["consensus_max_ppm"]],
                                   [float(min(alternatives)),float(max(alternatives))],atol=1e-9,rtol=0)
        def votes(c):
            return sum(abs(v-c)<=1 for v in ys.values())
        support=max(votes(y+1) for y in ys.values())
        assert support==r["static_inliers"]==votes(r["static_offset"])
        verdict=("static_possible" if support>=len(good) else "positive" if min(alternatives)>0
                 else "negative" if max(alternatives)<0 else "ambiguous")
        assert r["direction"]==verdict
        # Find maximal runs without using the production interval scan.
        starts = [i for i in good if i-1 not in good and i+1 in good]
        ends = [i for i in good if i+1 not in good and i-1 in good]
        assert len(starts)==len(ends)==len(r["spans"])
        for i,j,span in zip(starts,ends,r["spans"]):
            assert (span["a_start"],span["a_end"])==(xs[i],xs[j])
            assert abs(span["b_start"]-(xs[i]*(1+slope)+offset))<1e-9
            assert abs(span["b_end"]-(xs[j]*(1+slope)+offset))<1e-9
print("PASS",3*len(patterns),"drift cases vs exact line intersections, fixed offsets and spans")

# Independently calculate a normalized windowed-sinc matrix for both signs.
# Consecutive blocks give exact integer lags at the centers.
drifts = []
for direction in [-1,0,1]:
    blocks = np.random.default_rng(923).normal(size=(9,512))
    data = np.concatenate([np.roll(x,13+direction*i) for i,x in enumerate(blocks)])
    drifts.append(dict(a=blocks.ravel().tolist(), b=data.tolist(), limit=64))
aligned = batch(drifts,"--align","512","0","1280","1536")
for direction,case,y in zip([-1,0,1],drifts,aligned):
    scale = 1 + direction/512
    target = np.arange(1280,2816)
    positions = target + 13 + direction*(target-255.5)/512
    indices = np.floor(positions).astype(int)[:,None] + np.arange(-7,9)
    distances = positions[:,None] - indices
    weights = np.sinc(distances / max(1,scale)) * np.cos(np.pi*distances/16)**2
    expected = (np.asarray(case["b"])[indices]*weights).sum(axis=1)/weights.sum(axis=1)
    np.testing.assert_allclose(y,expected,rtol=0,atol=2e-11)
for start,count in [(256,1),(0,4),(4000,512)]:
    assert batch([drifts[0]],"--align","512","0",str(start),str(count))==[None]
bad = dict(drifts[1],b=drifts[1]["b"].copy())
bad["b"][2048:2560] = [0.0]*512
assert batch([bad],"--align","512","0","1280","2048")==[None]
for tail in [["1280"],["0","0"],["2147483648","4"],["-1","4"],["0","262145"],["0","4","5"]]:
    job = subprocess.run(["node","cli.cjs","--align","512","0",*tail],input=json.dumps(drifts[0]),capture_output=True,text=True)
    assert job.returncode == 2 and not job.stdout,tail
print("PASS 4608 resampled points vs NumPy, gaps, kernel edges and invalid CLI ranges")

# A loud opening cut can dominate the PHAT peak yet contradict the rest.
noise = np.random.default_rng(1213).integers(-320,321,(6,2048))
noise[0] *= 8
cases = []
for steps in [[200]*6,[200]+[199]*5,[200]+[198]*5,[200]+[-80]*5,[200]*3+[-80]*3]:
    b = np.concatenate([np.roll(row,d) for row,d in zip(noise,steps)])
    cases.append(dict(a=noise.ravel().tolist(),b=b.tolist(),limit=4000))
# Rolling individual windows also moves their last 199/200 samples to
# the front. Keep these real splices and test tolerance without wraparound.
for steps in [[200]*6,[200]+[199]*5]:
    b = np.concatenate([np.pad(row[:-d], (d, 0)) for row,d in zip(noise,steps)])
    cases.append(dict(a=noise.ravel().tolist(),b=b.tolist(),limit=4000))
job = subprocess.run(["node","cli.cjs","--review"],input="".join(json.dumps(x)+"\n" for x in cases),
                     capture_output=True,text=True)
assert job.returncode == 1, job.stderr
reviews = list(map(json.loads,job.stdout.splitlines()))
assert [r["advice"] for r in reviews] == ["window_conflict","window_conflict","offset_conflict","offset_conflict","inconsistent","shift","shift"],reviews
for r,delay in zip(reviews,[200,199]):
    c = r["conflict"]
    assert c["lag"] == delay - 2048 and (c["start_a"] + c["lag"]) % 2048 <= delay - 128, c
assert all(r["result"]["lag"]==200 and r["result"]["reliable"] for r in reviews)
print("PASS whole-track vs local shifts, inclusive tolerance and equal-length edits")

# An edit inside a single 2048-sample interval, aligned to the seam of
# two whole windows, or flush with a non-aligned end. Generate B from the
# original coordinates, so neither the expected delay nor crop uses review().
edits = []
expected = []
for coarse in [0, 500, -500]:
    normal = coarse or 100
    for extra in [0, 1536]:
        shared = 7*2048 + extra
        a = np.random.default_rng(6701).integers(-3000,3001,shared+abs(coarse))
        a[:2048] *= 4
        cut = shared-2048 if extra else 3*2048+1024
        t = np.arange(len(a))
        inside = (t >= cut+max(coarse,0)) & (t < cut+max(coarse,0)+2048)
        for other in [normal, coarse-80]:
            pos = t - np.where(inside,other,normal)
            valid = (pos >= 0) & (pos < len(a))
            b = np.zeros_like(a)
            b[valid] = a[pos[valid]]
            edits.append(dict(a=a.tolist(),b=b.tolist(),limit=4000))
            expected.append((normal,other,cut+max(-coarse,0)))
job = subprocess.run(["node","cli.cjs","--review"],input="".join(json.dumps(x)+"\n" for x in edits),
                     capture_output=True,text=True)
assert job.returncode == 1,job.stderr
rows = list(map(json.loads,job.stdout.splitlines()))
assert len(rows)==len(expected)
for r,(normal,other,cut) in zip(rows,expected):
    assert r["result"]["lag"] == normal and r["result"]["reliable"]
    assert (r["advice"] == "shift") == (normal == other),r
    if r["advice"] == "window_conflict":
        c = r["conflict"]
        assert c["lag"]==other and abs(c["start_a"]-cut)<1024,c
assert any(r["advice"] == "window_conflict" for r in rows)
print("PASS 12 split/tail edits and controls with signed coarse offsets")

# 15/16/17 identical adjacent-slope windows precede the source clip.
# The independent edit list supplies the expected position and polarity.
import random
rows=[]
for seed in range(3):
 rng=random.Random(seed)
 a=[rng.randrange(-30000,30001) for _ in range(32768)]
 for x,size in [(0,2062+seed),(4608,2048)]:
  for i in range(size):a[x+i]=(-1)**i*rng.randrange(5,30000)
 b=a.copy()
 for x in [2560,6656,10752]:
  b[x:x+2048]=[.01*rng.randrange(-30000,30001) for _ in range(2048)]
 for delay in [0,20480]:
  y=b.copy()
  y[25088:27136]=[-.01*t for t in a[25088-delay:27136-delay]]
  rows.append(dict(a=a,b=y,limit=256))
job = subprocess.run(["node", "cli.cjs", "--review"], text=True, capture_output=True,
                     input="".join(json.dumps(x)+"\n" for x in rows))
assert job.returncode == 1 and len(job.stdout.splitlines()) == len(rows), job.stderr
for i, result in enumerate(map(json.loads, job.stdout.splitlines())):
    if i % 2:
        assert result["advice"] == "window_conflict", result
        assert result["conflict"]["lag"] == 20480
        assert result["conflict"]["start_a"] == 4608
    else:
        assert result["advice"] == "polarity_conflict" and result["conflict"]["lag"] == 0, result
print("PASS 3 alternating splices and 3 in-place polarity inversions")

# A later attenuation must not turn earlier cycles into displaced edits.
rows = []
for seed in [1, 2, 7, 9, 18]:
    period = seed + 15
    rng = random.Random(seed)
    a = [rng.randrange(-30000, 30001) for _ in range(32768)]
    for x, size in [(0, 3190), (4608, 2048)]:
        for i in range(size):
            a[x+i] = ((i % period + 0.85*rng.random()) / period - 0.5)*56000
    b = a.copy()
    for x in [2560, 6656, 10752]:
        b[x:x+2048] = [0.01*rng.randrange(-30000, 30001) for _ in range(2048)]
    for delay in [0, 20480]:
        y = b.copy()
        y[25088:27136] = [-0.01*t for t in a[25088-delay:27136-delay]]
        rows.extend([dict(a=a, b=y, limit=256), dict(a=y, b=a, limit=256)])
def check_periodic(rows):
    job = subprocess.run(["node", "cli.cjs", "--review"], text=True, capture_output=True,
                         input="".join(json.dumps(x)+"\n" for x in rows))
    assert job.returncode == 1 and len(job.stdout.splitlines()) == len(rows)
    for i, report in enumerate(map(json.loads, job.stdout.splitlines())):
        if i % 4 >= 2:
            assert report["advice"] == "window_conflict", report
            hit = report["conflict"]
            assert hit["start_a"] == (25088 if i%2 else 4608), hit
            assert hit["lag"] == (-20480 if i%2 else 20480), hit
        else:
            assert report["advice"] == "polarity_conflict", report
            assert report["conflict"]["lag"] == 0, report

check_periodic(rows)
print("PASS 20 periodic alias, dropout and shifted-copy checks")

# Quantizing only the replaced region can disturb whole-window hashes.
# Repeat the original edit list without changing the expected coordinates.
for i, row in enumerate(rows):
    track = row["a" if i % 2 else "b"]
    track[25088:27136] = [round(v) for v in track[25088:27136]]
check_periodic(rows)
print("PASS 20 quantized periodic controls and edits")

# Clicks at the edges and inside an inverted quiet splice.
import random
clicks = []
for seed, offsets in enumerate(((0,), (1018,), (1776,), (2047,), (0, 1018, 1776, 2047, 505))):
    gen = random.Random(seed)
    a = [gen.randrange(-30000, 30001) for _ in range(32768)]
    b = a.copy()
    for x in (2560, 6656, 10752):
        b[x:x+2048] = [.01*gen.randrange(-30000, 30001) for _ in range(2048)]
    for delay in (0, 20480):
        y = b.copy()
        y[25088:27136] = [-.01*t for t in a[25088-delay:27136-delay]]
        for offset in offsets:
            y[25088+offset] = 1200
        clicks.extend([dict(a=a, b=y, limit=256), dict(a=y, b=a, limit=256)])
check_periodic(clicks)
print("PASS 20 impulse noise controls and displaced copies")

# Independent RIFF writer/reader, including an odd metadata chunk and
# a second channel that would cancel the first if downmixed.
def verify_pcm():
    import io, struct, wave, base64
    generator=np.random.default_rng(1403)
    cases=[]
    for rate in (8000,44100,48000,96000):
        samples=generator.integers(-30000,30001,size=2*rate+1,dtype=np.int16)
        samples[:3]=[-32768,0,32767]
        buf=io.BytesIO()
        with wave.open(buf,"wb") as w:
            w.setparams((2,2,rate,len(samples),"NONE",""))
            w.writeframes(np.column_stack((samples,-samples)).astype("<i2").tobytes())
        raw=buf.getvalue()
        padded=raw[:4]+struct.pack("<I",len(raw)+2)+raw[8:12]+b"JUNK\x01\0\0\0x\0"+raw[12:]
        cases.append(dict(rate=rate,source=base64.b64encode(padded).decode()))
    script="""
const api=require('./_build/js/release/build/bridge/bridge.js')
for(const job of JSON.parse(require('fs').readFileSync(0,'utf8'))){
  const raw=Buffer.from(job.source,'base64')
  const clip=JSON.parse(api.preview(raw))
  if(clip.rate!==job.rate||clip.frames!==2*job.rate+1||clip.samples.length!==2*job.rate)throw Error('duration')
  clip.samples.forEach((x,i)=>{if(x*32768!==raw.readInt16LE(54+i*4))throw Error('PCM mismatch')})
  if(api.preview(raw.subarray(0,raw.length-1))!=='false')throw Error('truncated')
  const a=clip.samples.slice(0,4096)
  const b=a.map((_,i)=>i<31?0:a[i-31])
  console.log(Buffer.from(api.wav(JSON.stringify({a,b,limit:256}),job.rate)).toString('base64'))
}
"""
    lines=subprocess.check_output(["node","-e",script],input=json.dumps(cases),text=True).splitlines()
    assert len(lines)==len(cases)
    for case,line in zip(cases,lines):
        with wave.open(io.BytesIO(base64.b64decode(line)),"rb") as w:
            assert (w.getframerate(),w.getnchannels(),w.getsampwidth(),w.getnframes())==(case["rate"],1,2,4096)
            expected=np.frombuffer(base64.b64decode(case["source"]),dtype="<i2",offset=54)[::2]
            assert w.readframes(4096)==expected[:4065].tobytes()+bytes(62)
    print("PASS 4 stereo PCM16 imports, preview bounds and WAV exports vs Python wave")

verify_pcm()
