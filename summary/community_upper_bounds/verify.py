#!/usr/bin/env python3
"""Recheck every scheme in this folder: python3 verify.py   (stdlib only, ~1 s).
Each file is a list of rank-one terms (a, b, c). Product of a(x)*b(x) in the quotient ring must equal
sum_t (a_t . x)(b_t . y) c_t for ALL basis pairs (i,j), which proves the bilinear identity.
gf2_*.txt: 'a b c' hex masks, ring F2[x]/(x^n) (T).   f3_*.txt: 'a|b|c' or 'abc' digit vectors, k-th entry = coeff of x^k;
name prefix T = mod x^n, C = mod x^n-1, N = mod x^n+1 (over F3).
Existing rows are compared with Wang arXiv 2603.07280 v11 tables (see upper_bounds.csv)."""
import glob,os,re,sys
def gf2(f,n):
    T=[tuple(int(x,16) for x in l.split()) for l in open(f) if l.strip()]
    for i in range(n):
        for j in range(n):
            acc=0
            for u,v,w in T:
                if (u>>i)&1 and (v>>j)&1: acc^=w
            if acc!=((1<<(i+j)) if i+j<n else 0): return len(T),False
    return len(T),True
def f3(f,n,k):
    P=lambda t:[int(c) for c in (t.split(',') if ',' in t else t)]
    T=[tuple(P(t) for t in (l.split('|') if '|' in l else l.split())) for l in open(f) if l.strip()]
    for i in range(n):
        for j in range(n):
            acc=[0]*n
            for u,v,w in T:
                c=u[i]*v[j]
                if c:
                    for m in range(n): acc[m]=(acc[m]+c*w[m])%3
            want=[0]*n;s=i+j
            if s<n: want[s]=1
            elif k=='C': want[s-n]=1
            elif k=='N': want[s-n]=2
            if acc!=want: return len(T),False
    return len(T),True
here=os.path.dirname(os.path.abspath(__file__))+'/witnesses';bad=0
for f in sorted(glob.glob(here+'/gf2_*.txt')+glob.glob(here+'/f3_*.txt')):
    b=os.path.basename(f);m=re.match(r'(?:gf2|f3)_([TCN])(\d+)_r(\d+)',b);k,n,r=m[1],int(m[2]),int(m[3])
    t,ok=gf2(f,n) if '/gf2_' in f else f3(f,n,k)
    ok=ok and t==r;bad+=not ok
    print(("OK  " if ok else "FAIL"),('F2' if '/gf2_' in f else 'F3'),k+str(n),"rank",t,b)
sys.exit(1 if bad else 0)
