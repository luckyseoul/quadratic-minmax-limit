"""Prepare the two source signings or verify reported hits independently."""
from itertools import combinations
from math import comb, isqrt
import csv, json, sys
from pathlib import Path
import numpy as np

def inputs():
    table=json.loads(Path("exact_m_table.json").read_text())
    for name in ["K15_exact_minimizer_20260911","m16_phi30_witness_20260911"]:
        doc=json.loads(Path(name+".json").read_text())
        a=np.asarray(doc["A"],dtype=np.int16)
        n=len(a)
        assert a.shape==(n,n) and np.array_equal(a.T,a)
        assert np.array_equal(abs(a),1-np.eye(n,dtype=int))
        yield n,doc["Phi"],a,{k:table[str(k)]["m"] for k in range(8,n)}

def write():
    for n,f,a,t in inputs():
        rows=[sum(1<<j for j,x in enumerate(row) if x<0) for row in a]
        print(n,f,*rows,*t.values())

def verify():
    boards={n:(f,a,t) for n,f,a,t in inputs()}
    seen=set()
    result={}
    for r in csv.DictReader(sys.stdin):
        n,k,mask=(int(r[i]) for i in ("n","k","mask"))
        f,a,t=boards[n]
        assert 8<=k<n and mask.bit_count()==k and 0<mask<1<<n
        assert (n,mask) not in seen
        seen.add((n,mask))
        sel=[j for j in range(n) if mask>>j&1]
        edges=list(combinations(range(k),2))
        hist=result.setdefault(f"{n}-{k}",{})
        for col,cap in zip(("table","normalized","tangent"),
                           (t[k],isqrt(f*f*k**3//n**3),f*(3*k-n)//(2*n))):
            d=int(r[col])
            assert -1<=d<=3
            h=hist.setdefault(col,[0]*5)
            h[4 if d<0 else d]+=1
            if d<0:continue
            edits=[int(x) for x in r[col+"_edit"].split("-") if x]
            assert len(edits)==d and edits==sorted(set(edits))
            # Check one hit per distance and target per layer with all spins.
            if h[d]==1:
                b=a[np.ix_(sel,sel)].copy()
                for idx in edits:
                    i,j=edges[idx]
                    b[i,j]*=-1;b[j,i]*=-1
                x=(1-2*((np.arange(1<<k)[:,None]>>np.arange(k))&1)).astype(np.int16)
                assert np.abs((x@b*x).sum(axis=1)).max()<=2*cap
        table,norm,tan=map(int,(r["table"],r["normalized"],r["tangent"]))
        assert (norm if norm>=0 else 4)<=(tan if tan>=0 else 4)
        if norm>=0 and table>=0 and norm<table:hist["strict_both"]=hist.get("strict_both",0)+1
        if norm>=0 and table==-1:hist["strict_censored"]=hist.get("strict_censored",0)+1
    assert len(seen)==sum(comb(n,k) for n in boards for k in range(8,n))
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    if sys.argv[1]=="prepare":write()
    elif sys.argv[1]=="verify":verify()
    else:raise ValueError(sys.argv[1])
