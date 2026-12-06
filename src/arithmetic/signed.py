"""Integral relation index and squareclass saturation of the ordinary S-units."""
from collections import Counter
from functools import lru_cache
import gzip,json
from math import gcd
import numpy as np
from flint import fmpz_mat,nmod_mat
from finite import C,DATA,PRIME,roots,need
from ordinary_generators import factors
from compact import label
from unit import INDEX_FACTORS,read_unit

def verify():
    seed=[label(*map(int,line.split())) for line in (DATA/'ordinary_seed.txt').read_text().splitlines()]
    s=len(seed);need(s==1082,'seed size')
    iv={label(p,p):-e for p,e in INDEX_FACTORS.items()}
    tests=[]
    for p in range(8000001,8050000,4):
        if PRIME[p]:
            tests.extend((p,r) for r,e in roots(p) if e==1 and r<p)
        if len(tests)>=40: break
    tests=tests[:40];need(len(tests)==40,'40 degree-one characters trivial on signs')
    @lru_cache(None)
    def raw(spec):
        vals=Counter(factors(spec))
        if spec.startswith('f:'):
            a,b=int(spec[2:]),0
        else:
            a,b=map(int,spec.split(':')[0].split(','));vals.update(iv)
        bits=0
        for j,(p,r) in enumerate(tests):
            h=pow((a-b*r)%p,(p-1)//2,p)
            need(h in (1,p-1),'nonzero unramified squareclass specialization')
            bits|=(h!=1)<<j
        return {p:e for p,e in vals.items() if e},bits
    reps=dict(zip(seed,np.eye(s,dtype=np.int64))); signs=dict.fromkeys(seed,0)
    def project(row,sub):
        d,bits=raw(row)
        coeff=np.zeros(s,dtype=np.int64)
        for p,e in d.items():
            if p==sub: continue
            need(p in reps and max(abs(int(reps[p].min())),abs(int(reps[p].max())))<
                 2**61//(1+sum(map(abs,d.values()))),'known bounded integral substitution')
            coeff+=e*reps[p]
            if e%2: bits^=signs[p]
        return coeff,bits
    with gzip.open(DATA/'ordinary_reductions.gz','rt') as f:
        for line in f:
            row=line.strip();v,_=raw(row)
            ext=[(p,e) for p,e in v.items() if p not in reps]
            need(len(ext)==1 and ext[0][1]==1,'signed triangular reduction')
            p=ext[0][0];c,b=project(row,p);reps[p]=-c;signs[p]=b
    rows=[];chars=[]
    with gzip.open(DATA/'signed_rows.txt.gz','rt') as f:
        for line in f:
            v,b=project(line.strip(),None);rows.append(v);chars.append(b)
    V=np.stack(rows);del rows
    MM=json.loads((DATA/'signed_minors.json').read_text())
    determinants=[]
    for k,m in enumerate(MM):
        ix=m['rows']
        need(len(ix)==s and len(set(ix))==s and min(ix)>=0 and max(ix)<len(V),'integral minor indices')
        det=int(fmpz_mat(V[ix].tolist()).det())
        need(det==int(m['determinant']),'exact signed determinant')
        determinants.append(abs(det))
    need(gcd(*determinants)==2**20,'ordinary presentation index upper bound')
    Vm=nmod_mat((V%2).tolist(),2)
    ker,k=Vm.nullspace();need(k==19,'mod-two nullity')
    X=np.array([[int(ker[i,j]) for j in range(k)] for i in range(s)],dtype=np.int64)
    Y=V@X
    need(np.max(np.abs(V))*s<2**60 and not np.any(Y%2),'integral Bockstein lift')
    aug=np.concatenate((V%2,(Y//2)%2),axis=1)
    rank=nmod_mat(aug.tolist(),2).rank()
    need(rank-(s-k)==18,'there are 18 order-two Smith factors and one divisible by four')
    def bitsvec(b):return [(b>>j)&1 for j in range(len(tests))]
    use=read_unit();ubits=0
    for spec,e in use:
        if e%2:ubits^=raw(spec)[1]
    w=np.asarray([bitsvec(b) for b in chars],dtype=np.int64)
    Y=np.concatenate((V%2,w),axis=1).tolist();Y.append([0]*s+bitsvec(ubits))
    sat=nmod_mat(Y,2).rank()
    print('signed diagnostics',s,len(V),[i.bit_length() for i in determinants],k,rank-(s-k),sat,flush=True)
    need(sat==s+1,'S-unit saturation modulo rational signs at two')
    print('The ordinary subgroup has type (Z/2)^18 x Z/4 and order 1048576.',flush=True)
    return 2**20
if __name__=='__main__':verify()
