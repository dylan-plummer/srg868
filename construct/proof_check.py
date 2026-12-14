"""Exact small-matrix checks and the count for the switching family."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from construct import contacts,adjacency
from collections import Counter,defaultdict
from itertools import combinations

def indices(n):
    while n:
        h=n&-n
        yield h.bit_length()-1
        n-=h

def clique(N,S,m):
    # Look for m pairwise adjacent vertices inside S. The first c
    # greedy independent sets cannot contain more than c clique points.
    if not m:return True
    if S.bit_count()<m:return False
    order=[]
    Q=S
    c=0
    while Q:
        c+=1
        P=Q
        while P:
            b=P&-P
            v=b.bit_length()-1
            order.append((v,c))
            P &= ~N[v]
            P ^= b
            Q ^= b
    for v,k in reversed(order):
        if k<m:return False
        if clique(N,S&N[v],m-1):return True
        S ^= 1<<v
    return False

def matrices(name):
    C=contacts(name)
    Q=[0]*217
    S=[{} for _ in range(651)]
    for (i,j,d),(a,b,s) in C.items():
        for x in range(31):
            u=31*i+x
            v=31*j+(x+d)%31
            Q[u]|=1<<v
            S[3*u+a][3*v+b]=s
    for i,x in enumerate(Q):
        assert x.bit_count()==150 and not x>>i&1
        for j,y in enumerate(Q):
            bit=x>>j&1
            assert y>>i&1==bit and (x&y).bit_count()==100+50*(i==j)+5*bit
    for i,row in enumerate(S):
        assert len(row)==50 and i not in row
        v=[0]*651
        for j,s in row.items():
            assert S[j][i]==s
            for k,t in S[j].items():v[k]+=s*t
        assert all(y==50*(i==k)+5*row.get(k,0)for k,y in enumerate(v))
    print(name,'quotient and signed identities verified')
    return Q,S

def components(S):
    hue={}
    for i in range(651):
        if i in hue:continue
        T=[i]
        hue[i]=i
        for j in T:
            for k in S[j]:
                if k not in hue:
                    hue[k]=i
                    T.append(k)
    freq=Counter(hue.values())
    assert sorted(freq.values())==[93,279,279]
    short=next(i for i in freq if freq[i]==93)
    assert {j//3 for j in hue if hue[j]==short}==set(range(31,124))
    rows={tuple(Counter(hue[i]for i in range(3*j,3*j+3))[c]%2 for c in freq) for j in range(217)}
    assert len(rows)==2
    print('signed support component orders',sorted(freq.values()),'parities',sorted(rows))

def shadows(Q):
    # A vertex signature stores its row modulo constant vectors in each site.
    # Vertex labels in construct.py have the four distinct sign triples.
    A=adjacency()
    W=[]
    for row in A[::4]:
        W.append(int.from_bytes(bytes(x^row[j//4*4]for j,x in enumerate(row)),'little'))
    # All four vertices at a site have the same signature. For two occupied
    # sites with even multiplicities, use the full row differences instead.
    R=[int.from_bytes(r,'little') for r in A]
    assert len({R[4*i]^R[4*i+z]for i in range(217)for z in (1,2,3)})==651
    # Each repeated pair has one of these differences. A triple plus a singleton,
    # or a pair plus two singletons, would require equal site signatures.
    assert len(set(W))==217
    pairs=defaultdict(list)
    for i,j in combinations(range(217),2):
        pairs[W[i]^W[j]].append((i,j))
    cnt=Counter()
    for L in pairs.values():
        for (i,j),(k,l) in combinations(L,2):
            if j<k:cnt[(Q[i]^Q[j]^Q[k]^Q[l]).bit_count()]+=1
    print('four-site dependencies by weight',dict(cnt))
    assert cnt=={120:217}
    bad=217*256*(1<<(217-116))
    assert (2**217-bad)>2**206*(465*4)
    print('more than 2^206 isomorphism classes')

def quotient_bound(Q):
    U=set(range(31,124))
    outside=set(range(217))-U
    def mask(X):return sum(1<<i for i in X)
    for perm in ([31*(i//31)+(i+1)%31 for i in range(217)],
                 [31*(0,2,3,1,5,6,4)[i//31]+7*i%31 for i in range(217)]):
        assert {perm[i]for i in U}==U
        assert all(Q[perm[i]]==mask(perm[j]for j in indices(x))for i,x in enumerate(Q))
    def signature(y):
        P=[1<<31,1<<y,mask(U-{31,y}),mask(outside)]
        sig=[]
        for _ in range(3):
            new=[]
            for p in P:
                groups=defaultdict(int)
                for i in indices(p):
                    a=tuple((c&Q[i]).bit_count()for c in P)
                    groups[a]|=1<<i
                part=[]
                for a in sorted(groups):
                    new.append(groups[a])
                    part.append((a,groups[a].bit_count()))
                sig.append(part)
            P=new
            if len(P)==217:break
        return sig,len(P)
    s,n=signature(32)
    assert n==217
    choices=[y for y in sorted(U-{31})if signature(y)[0]==s]
    print('images of 32 after fixing 31',choices)
    assert choices==[32,33,35,39,47]

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable assertions')
    Q,S=matrices('A')
    R,T=matrices('B')
    assert R==Q
    components(S)
    assert all(s.keys()==t.keys()for s,t in zip(S,T))
    assert Q[0]>>32&1
    assert not clique(Q,Q[0]&Q[32],29)
    print('no 31-clique through quotient edge 0,32')
    quotient_bound(Q)
    shadows(Q)
