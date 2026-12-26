import csv,math,sys
rows=list(csv.DictReader(open(sys.argv[1])))
for r in rows:
    for k in r: r[k]=int(r[k])
KS=('n_c0','n_c0.1','n_c0.25','n_c0.5','n_c1','n_c2')
print('d range | min proportion #{a: p(a,d) > (1+c) phi(d) log d}/phi(d) (d attaining), c = 0,0.1,0.25,0.5,1,2')
ranges=[(1000,10000),(10000,50000),(50000,100000),(100001,200000),(200001,500000),(500001,1000000),(100001,1000000)]
for lo,hi in ranges:
    R=[r for r in rows if lo<=r['d']<=hi]
    out=[]
    for k in KS:
        m=min(R,key=lambda r:(r[k]/r['phi'],r['d']))
        out.append(f"{m[k]/m['phi']:.4f} ({m['d']})")
    mean=[sum(r[k]/r['phi'] for r in R)/len(R) for k in KS]
    print(f"[{lo},{hi}] min:", ' | '.join(out))
    print(f"   mean:", ' '.join(f"{x:.3f}" for x in mean))
# largest ratio
for lo,hi in ((1000,100000),(100001,1000000)):
    R=[r for r in rows if lo<=r['d']<=hi]
    b=max(R,key=lambda r:r['maxp']/(r['phi']*math.log(r['d'])))
    print(f"largest max_a p(a,d)/(phi log d) on [{lo},{hi}]: {b['maxp']/(b['phi']*math.log(b['d'])):.4f} at d={b['d']} p={b['maxp']}")
# max overall p
b=max(rows,key=lambda r:r['maxp']); print('largest p(a,d) overall:',b['maxp'],'d=',b['d'])
# smallest margin to thresholds (double-precision safety)
mm=1e9;arg=None
for r in rows:
    d=r['d'];L=r['phi']*math.log(d)
    for c,_ in zip((0,0.1,0.25,0.5,1,2),KS):
        pass
print('rows',len(rows))
