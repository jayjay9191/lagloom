"""Replay recorded FSDD speech. Pass a local recordings directory or use gh api."""
import hashlib, io, json, subprocess, sys, wave
from pathlib import Path
import numpy as np

revision = "26eb9aaf76e81b692f806f9140c2d2777410d7a1"
base = "repos/Jakobovski/free-spoken-digit-dataset/contents/recordings/"
rng = np.random.default_rng(20261213)

fingerprint = hashlib.sha256()

def read(name):
    buf = ((Path(sys.argv[1])/name).read_bytes() if len(sys.argv)>1 else
           subprocess.check_output(["gh","api",base+name+"?ref="+revision,
                                    "-H","Accept: application/vnd.github.raw"]))
    fingerprint.update(buf)
    with wave.open(io.BytesIO(buf)) as w:
        assert (w.getnchannels(), w.getframerate(), w.getsampwidth())==(1,8000,2)
        x = np.frombuffer(w.readframes(w.getnframes()),dtype="<i2").astype(float)
        return x / abs(x).max()

def shift(x,k):
    y = np.roll(x,k)
    if k>0: y[:k]=0
    if k<0: y[k:]=0
    return y

voices = ["george","jackson","lucas","nicolas","theo","yweweler"]
clips = [read(f"{d}_{v}_0.wav") for d in [0,3,7] for v in voices]
assert fingerprint.hexdigest()=="31ede96cc6e0c26ea8b69c586a35f8893c05b70b6e6a4817cfc09c25d3b5ad3a", "recording snapshot mismatch"

def run(cases,limit=256):
    text = "".join(json.dumps(dict(a=a.tolist(),b=b.tolist(),limit=limit))+"\n" for a,b in cases)
    output = subprocess.run(["node","cli.cjs"],input=text,capture_output=True,text=True,check=True)
    rows = list(map(json.loads,output.stdout.splitlines()))
    assert len(rows)==len(cases)
    return rows

for kind, lag in [("direct",137),("inverted",-89),("echo",41),("noise",118)]:
    cases=[]
    for a in clips:
        b = shift(a,lag)
        if kind=="inverted": b = -0.48*b+0.12
        if kind=="echo": b += 0.35*shift(b,56)
        if kind=="noise": b += rng.normal(0,0.05*np.std(b),len(b))
        cases.append((a,b))
    rows = run(cases)
    exact = sum(r["lag"]==lag for r in rows)
    trusted = [r for r in rows if r["reliable"]]
    print(kind, "exact",exact,"trusted",len(trusted),"of",len(rows))
    assert all(r["lag"]==lag and (r["rho"]<0)==(kind=="inverted") for r in trusted)
    assert exact==len(rows) and len(trusted)>=len(rows)*.75

different = []
for i,a in enumerate(clips):
    b=clips[(i+1)%len(clips)]
    n=min(len(a),len(b))
    different.append((a[:n],b[:n]))
rows=run(different)
assert not any(r["reliable"] for r in rows)
print("PASS unrelated speech pairs",len(rows))

# Stress real speech under clipping, time-local loss and a second voice.
for kind,lag in [("clip",-53),("dropout",71),("crosstalk",-29)]:
    cases=[]
    for i,a in enumerate(clips):
        b=shift(a,lag)
        if kind=="clip":
            b=np.clip(b,-0.28,0.28)
        elif kind=="dropout":
            b[len(a)//3:len(a)//3+len(a)//10]=0
        else:
            other=np.resize(clips[(i+1)%len(clips)],len(a))
            b += other*(0.3*np.std(b)/np.std(other))
        cases.append((a,b))
    rows=run(cases)
    trusted=[r for r in rows if r["reliable"]]
    print(kind,"exact",sum(r["lag"]==lag for r in rows),"trusted",len(trusted),"of",len(rows))
    assert all(r["lag"]==lag and r["rho"]>0 for r in trusted)
    assert len(trusted)>=12

# All three repetitions differ only in gain. Both one-cycle offsets
# match perfectly even though the loudest cycle dominates raw products.
echoes = []
for clip in clips:
    for gain in (0.04, 0.15, 0.40):
        x = np.concatenate([clip, clip*gain, clip*gain**2]).tolist()
        echoes.append(dict(a=x, b=x, limit=len(clip)))
job = subprocess.run(["node","cli.cjs","--check"],text=True,capture_output=True,
                     input="".join(json.dumps(c)+"\n" for c in echoes))
rows = list(map(json.loads,job.stdout.splitlines()))
assert job.returncode==1 and len(rows)==len(echoes)
for case,r in zip(echoes,rows):
    assert not r["reliable"] and abs(r["rival_lag"])==case["limit"] and r["rival"]>0.99999,r
print("PASS",len(rows),"ambiguous fading speech loops sent to review")

# Concatenated speech with known displacement, not simultaneous devices.
for delay in (-600,600):
    cases = []
    for k in range(6):
        a = np.concatenate(clips[k::6])
        cases.append(dict(a=a.tolist(),b=shift(a,delay).tolist(),limit=64))
    text = "".join(json.dumps(case)+"\n" for case in cases)
    job = subprocess.run(["node","cli.cjs","--drift","512",str(delay+8)],input=text,
                         capture_output=True,text=True,check=True)
    rows = list(map(json.loads,job.stdout.splitlines()))
    assert len(rows)==6 and all(r["offset"]==delay and r["ppm"]==0 for r in rows),rows
    print("PASS 6 speech sequences, injected lag",delay,"and imperfect seed")

# Strong direct sound outside the configured search. A zero-lag leak can
# otherwise pass both PHAT prominence and time-domain similarity checks.
leaks, controls, delays = [], [], []
for a in clips:
    for d in (-320,320):
        shifted = shift(a,d)
        leaks.append((a,shifted+0.85*a))
        controls.append((a,a+0.25*shifted))
        delays.append(d)
narrow = run(leaks)
wide = run(leaks,512)
weak = run(controls)
false_accepts = sum(r["reliable"] for r in narrow)
found = sum(r["lag"]==d for r,d in zip(wide,delays))
trusted = sum(r["reliable"] for r in wide)
stable = sum(r["reliable"] and r["lag"]==0 for r in weak)
print("speech leakage: false accepts",false_accepts,"wide peaks",found,
      "wide trusted",trusted,"weak controls",stable,"of",len(leaks))
assert not false_accepts and stable==len(leaks)
assert all(abs(r["lag"])<=256 and r.get("outside_lag")==d for r,d in zip(narrow,delays))
assert trusted>=len(leaks)//2
assert all(r.get("outside_lag") is None and (not r["reliable"] or r["lag"]==d)
           for r,d in zip(wide,delays))

# Embed each short utterance in a longer track beyond the old common prefix.
# A second copy is ambiguous even though one occurrence is louder.
for repeated in (False, True):
    cases, expected = [], []
    for i,x in enumerate(clips):
        delay = len(x)+23
        if repeated:
            y = np.r_[np.zeros(87),x,np.zeros(113),0.8*x]
        else:
            y = np.r_[np.zeros(delay),-0.6*x,np.zeros(127)]+0.06
            y += 0.12*np.resize(clips[(i+1)%len(clips)],len(y))
        for a,b,d in [(x,y,delay),(y,x,-delay)]:
            cases.append(dict(a=a.tolist(),b=b.tolist(),limit=len(y)-len(x)))
            expected.append((d,len(x)))
    text = "".join(json.dumps(c)+"\n" for c in cases)
    job = subprocess.run(["node","cli.cjs","--clip"],input=text,text=True,
                         capture_output=True,check=True)
    rows = list(map(json.loads,job.stdout.splitlines()))
    assert len(rows)==len(cases)
    for r,(d,n) in zip(rows,expected):
        if repeated:
            assert not r["reliable"] and r["rival"]>0.9999,r
        else:
            assert r["reliable"] and r["lag"]==d and r["overlap"]==n and r["rho"]<0,r
    print("PASS",len(rows),"unequal speech pairs", "repeated: review" if repeated else "unique: located")

# A shared broadband transient can mask a one-sample delay. A single-channel
# transient is the positive control. All delays are injected, not inferred.
noise = np.random.default_rng(1111)
for d in [1,2]:
    shared, controls, expected = [], [], []
    for clip in clips:
        x = clip/np.std(clip)
        y = shift(x,d)
        for gain in [.03,.10,.20]:
            v = noise.normal(size=len(x))*gain
            shared.extend([(x+v,y+v),(y+v,x+v)])
            controls.extend([(x+v,y),(y,x+v)])
            expected.extend([d,-d])
    matches = run(shared)
    assert all(not r["reliable"] or r["lag"]==k for k,r in zip(expected,matches))
    assert sum(r["reliable"] for r in matches)>=len(expected)//2
    assert all(r["reliable"] and r["lag"]==k for k,r in zip(expected,run(controls)))
    print("PASS shared and isolated interference",d,len(shared),len(controls))

# A quieter second copy straddles the closed search boundary. A different
# speaker at the same offset must not invalidate a unique match.
trials, positions = [], []
background = np.random.default_rng(1391)
for i,clip in enumerate(clips):
    x = clip/np.std(clip)
    other = np.resize(clips[(i+1)%len(clips)],len(x))
    other = other/np.std(other)
    d = len(x)+128
    noisy = x + 0.09*background.normal(size=len(x))
    for gain in [0.04,0.15,-0.15]:
        for playback,limit in [(x,d-1),(x,d),(other,d-1),(noisy,d-1),(noisy,d)]:
            repeated = playback is not other
            y = np.r_[x,np.zeros(128),gain*playback]
            for a,b,k in [(x,y,d),(y,x,-d)]:
                trials.append(dict(a=a.tolist(),b=b.tolist(),limit=limit))
                positions.append((k,repeated))
out = subprocess.run(["node","cli.cjs","--clip"],text=True,capture_output=True,
                     input="\n".join(map(json.dumps,trials)),check=True)
results=list(map(json.loads,out.stdout.splitlines()))
assert len(results)==len(trials)
for c,(k,repeated),r in zip(trials,positions,results):
    assert r["lag"]==0 and r["reliable"]!=repeated,r
    if repeated:
        field="rival_lag" if abs(k)==c["limit"] else "outside_lag"
        assert r.get(field)==k,r
assert len(results)==540
print("PASS",len(results),"quiet and noisy copies vs unrelated speech, on and beyond the boundary")


def check_short_inversions():
    # NumPy chooses the high-energy region independently of review's grid.
    jobs = []
    for clip in clips:
        a = np.pad(clip, (256,256))
        start = int(np.argmax(np.convolve(a*a, np.ones(512), 'valid')))
        for lag, sign in [(-71,-1),(113,1)]:
            for edited in (False, True):
                b = sign*a.copy()
                if edited:
                    b[start:start+256] *= -1
                jobs.append((edited,lag,sign,dict(a=a.tolist(),b=shift(b,lag).tolist(),limit=256)))
    result = subprocess.run(['node','cli.cjs','--review'],text=True,capture_output=True,
        input=''.join(json.dumps(row)+'\n' for _,_,_,row in jobs))
    assert result.returncode==1,result.stderr
    for (edited,lag,sign,_),line in zip(jobs,result.stdout.splitlines(),strict=True):
        r=json.loads(line)
        if edited:
            assert r['advice'] in ('weak','polarity_conflict'),r
        else:
            assert r['advice']=='shift' and r['result']['lag']==lag and sign*r['result']['rho']>0,r
    print('PASS 36 speech controls and 36 short inversions with known timing')

check_short_inversions()

# Rotate the pinned recordings to vary the energy and speech at the cut.
# Check only strong, unambiguous copies and the unedited controls.
def check_noisy_edits():
    checked = 0
    for delay in (97, 3072):
        gen = np.random.default_rng(177792)
        for width in (0, 512, 1024, 1536, 2048):
            cases = []
            for i in range(len(clips)):
                a = np.concatenate([clips[(i+j) % len(clips)] for j in range(7)])[:16000] * .65
                b = a.copy()
                x = 5504
                ref = a[x-delay:x-delay+width]
                b[x:x+width] = ref
                b += gen.normal(0, .002, len(a))
                if width:
                    edit = b[x:x+width]
                    if not (np.corrcoef(ref, edit)[0,1] > .99 and
                            abs(np.corrcoef(a[x:x+width], edit)[0,1]) < .3):
                        continue
                cases.append(dict(a=a.tolist(), b=b.tolist(), limit=128))
            out = subprocess.run(["node", "cli.cjs", "--review"], text=True,
                input="".join(json.dumps(c)+"\n" for c in cases), capture_output=True)
            rows = list(map(json.loads, out.stdout.splitlines()))
            assert len(rows) == len(cases) and out.returncode in (0, 1), out.stderr
            for r in rows:
                if width:
                    assert r["advice"] in ("window_conflict", "offset_conflict"), r
                    checked += 1
                else:
                    assert r["advice"] == "shift" and r["result"]["lag"] == 0, r
    assert checked == 109, checked
    print("PASS noisy speech edits", checked, "and clean timing controls", 2*len(clips))

check_noisy_edits()

def check_displaced_speech():
    # A clean source stays in place while a noisy copy replaces 64 ms.
    # The delay is correct globally, but cannot be applied across the splice.
    a = np.concatenate([0.65 * clips[i] for i in (1, 15, 4, 8, 5, 17, 0, 16)])[:16000]
    cases = []
    for seed in (0, 1, 6, 14):
        b = shift(a, -58) + np.random.default_rng(seed).normal(0, 0.002, len(a))
        cases.append(dict(a=a.tolist(), b=b.tolist(), limit=128))
        b[9162:9674] += a[6649:7161] - a[9220:9732]
        cases.append(dict(a=a.tolist(), b=b.tolist(), limit=128))
    out = subprocess.run(["node", "cli.cjs", "--review"], text=True,
                         input="".join(json.dumps(c)+"\n" for c in cases),
                         capture_output=True)
    rows = list(map(json.loads, out.stdout.splitlines()))
    assert len(rows) == len(cases) and out.returncode in (0, 1), out.stderr
    for i, row in enumerate(rows):
        assert row["result"]["lag"] == -58, row
        if i % 2:
            assert row["advice"] == "window_conflict" and row["conflict"]["lag"] == 2513, row
        else:
            assert row["advice"] == "shift", row
    print("PASS displaced speech and paired controls", len(rows))

check_displaced_speech()
