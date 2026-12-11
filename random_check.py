import numpy as np, subprocess, random
N=3_000_000
s=np.zeros(N+1,dtype=np.int64)
for d in range(1,N+1):
    s[d::d]+=d
n=np.arange(N+1)
pref={c:np.concatenate([[0],np.cumsum((s[1:]>c*n[1:]).astype(np.int64))]) for c in (2,3,4,5)}
random.seed(7)
bad=0;tot=0
xs=[random.randint(1,N) for _ in range(400)]+list(range(1,200))
for x in xs:
    for c in (2,3,4,5):
        out=subprocess.run(['./abundant_counting',str(x),f'{c}:0'],capture_output=True,text=True).stdout
        got=int(out.split('count=')[1].split()[0])
        tot+=1
        if got!=pref[c][x]:
            bad+=1; print('BAD',x,c,got,pref[c][x])
print('tests',tot,'bad',bad)
