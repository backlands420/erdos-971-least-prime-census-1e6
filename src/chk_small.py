import sys,math
from math import gcd,log
def isprime(n):
    if n<2:return False
    i=2
    while i*i<=n:
        if n%i==0:return False
        i+=1
    return True
import csv
rows={int(r['d']):r for r in csv.DictReader(open(sys.argv[1]))}
CS=[0,0.1,0.25,0.5,1,2]
bad=0
for d in range(3,int(sys.argv[2])+1):
    # per-residue AP search with trial division
    ps=[]
    for a in range(1,d):
        if gcd(a,d)!=1: continue
        p=a
        while not isprime(p): p+=d
        ps.append(p)
    phi=len(ps); L=phi*log(d)
    r=rows[d]
    exp=[sum(1 for p in ps if p>(1+c)*L) for c in CS]
    got=[int(r[k]) for k in ('n_c0','n_c0.1','n_c0.25','n_c0.5','n_c1','n_c2')]
    if exp!=got or max(ps)!=int(r['maxp']) or phi!=int(r['phi']):
        bad+=1; print('MISMATCH',d,exp,got,max(ps),r['maxp'])
print('checked',int(sys.argv[2])-2,'bad',bad)
