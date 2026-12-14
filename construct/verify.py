"""Independently check the four graph6 files. No imports from the construction."""
from pathlib import Path
from collections import Counter

ROOT = Path(__file__).resolve().parent.parent / 'graphs'

def read_g6(path):
    b=path.read_bytes()
    assert b.endswith(b'\n')
    d=[c-63 for c in b[:-1]]
    assert all(0<=c<64 for c in d)
    assert d[0]==63 and 4096*d[1]+64*d[2]+d[3]==868
    n=868
    A=[0]*n
    p=0
    for j in range(n):
        for i in range(j):
            if (d[4+p//6]>>(5-p%6))&1:
                A[i]|=1<<j
                A[j]|=1<<i
            p+=1
    assert len(d)==4+(p+5)//6 and (not p%6 or d[-1]%(1<<(6-p%6))==0)
    return A

def bits(x):
    while x:
        k=x&-x
        yield k.bit_length()-1
        x-=k

def check(A,k,l,m):
    assert len(A)==868
    pairs=Counter()
    for i,x in enumerate(A):
        assert x.bit_count()==k and not (x>>i)&1
        for j in range(i):
            adj=x>>j&1
            assert adj==(A[j]>>i&1)
            c=(x&A[j]).bit_count()
            assert c==(l if adj else m),(i,j,c)
            pairs[c]+=1
    print(k,'regular, number of pairs by common-neighbor count',dict(sorted(pairs.items())))

def k4(A):
    # K4s containing i are triangles in the neighborhood of i.
    freq=Counter()
    for x in A:
        s=0
        for j in bits(x):
            y=x&A[j]&((1<<j)-1)
            for k in bits(y):
                s+=(y&A[k]).bit_count()
        assert s%2==0
        freq[s//2]+=1
    count=sum(u*v for u,v in freq.items())
    assert count%4==0
    print('K4 total',count//4,'local frequencies',dict(sorted(freq.items())))
    return freq

def color(A,i,j):
    assert (A[i]>>j)&1
    x=A[i]&A[j]
    g={v:A[v]&x for v in bits(x)}
    z={v:0 for v in g}
    classes=[]
    while z:
        v=max(z,key=lambda v:(z[v].bit_count(),g[v].bit_count(),-v))
        s=z.pop(v)
        c=(~s & (s+1)).bit_length()-1
        if c==len(classes):classes.append(0)
        classes[c]|=1<<v
        for u in bits(g[v]):
            if u in z:z[u]|=1<<c
    left=x
    for C in classes:
        assert C & left==C
        assert all(A[v]&C==0 for v in bits(C))
        left^=C
    assert not left
    return classes

def main():
    hist=[]
    for name in 'AB':
        print('Graph',name)
        A=read_g6(ROOT/f'srg868_300_{name}.g6')
        B=read_g6(ROOT/f'srg868_567_{name}.g6')
        assert all(x^y^1<<i==(1<<868)-1 for i,(x,y) in enumerate(zip(A,B)))
        check(A,300,110,100)
        check(B,567,366,378)
        C=color(A,0,5)
        assert len(C)<29
        print('edge 0 5, common neighborhood colored in',len(C),'colors')
        hist.append(k4(A))
    assert hist[0]!=hist[1]
    print('All checks passed.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable assertions')
    main()
