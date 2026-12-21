"""Exhaust every spin of every reported successful repair at order 14."""
import csv
from itertools import combinations
from math import comb
import numpy as np
from repair_targets import inputs

def score(a):
    k=len(a)
    x=(1-2*((np.arange(1<<k)[:,None]>>np.arange(k))&1)).astype(np.int16)
    return np.abs((x@a*x).sum(axis=1)).max()//2

boards={}
for n,f,a,t in inputs():
    assert score(a)==f
    boards[n]=a
    assert t[14]==21 and 23**2*n**3<=f*f*14**3<25**2*n**3
edges=list(combinations(range(14),2))
seen={}
hits=0
with open("layer14.csv") as file:
    for ns,ms,gs,ds,es in csv.reader(file):
        n,m,g,d=map(int,(ns,ms,gs,ds))
        assert m.bit_count()==14 and 0<m<1<<n and g in (21,23)
        assert (n,m,g) not in seen and -1<=d<=6
        seen[n,m,g]=7 if d==-1 else d
        if d==-1:
            assert not es
            continue
        ix=[i for i in range(n) if m>>i&1]
        b=boards[n][np.ix_(ix,ix)].copy()
        edit=list(map(int,es.split("-"))) if es else []
        assert len(edit)==d and edit==sorted(set(edit))
        for e in edit:
            assert 0<=e<91
            i,j=edges[e]
            b[i,j]*=-1
            b[j,i]*=-1
        assert score(b)<=g
        hits+=1
assert len(seen)==2*sum(comb(n,14) for n in boards)
with open("cases.csv") as file:
    for r in csv.DictReader(file):
        if int(r["k"])!=14:continue
        n,m=int(r["n"]),int(r["mask"])
        assert seen[n,m,23]<=seen[n,m,21]
        for g,name in [(21,"table"),(23,"normalized")]:
            d=seen[n,m,g]
            assert int(r[name])==(d if d<=3 else -1)
print(len(seen),"distances,",hits,"witnesses verified, radius 3 agrees")
