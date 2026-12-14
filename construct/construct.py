"""Two small starters for SRG(868,300,110,100), and arbitrary site switches.
Python 3.10+, standard library only. Index (i,x,a) by 4*(31*i+x)+a.
"""
from pathlib import Path

# (row, column): {coset representative: signed pair of forms}.
SEEDS = {
    (0, 0): {1:31},
    (0, 1): {1:21, 3:11, 7:-21, 11:-11},
    (0, 4): {1:11, 3:31, 7:-11, 11:-31},
    (1, 1): {3:-33, 5:33},
    (1, 3): {1:33, 3:11, 5:-33, 11:33, 15:22},
    (1, 4): {1:22, 5:-22, 11:-11, 15:11},
    (1, 5): {1:23, 3:-22, 7:-23, 11:22},
    (1, 6): {1:-11, 7:11, 11:23, 15:-23},
    (4, 4): {3:23, 5:-32},
    (4, 6): {1:-23, 3:33, 5:23, 11:11, 15:22},
}
PI = (0, 2, 3, 1, 5, 6, 4)
H = ((1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1))
OUT = Path(__file__).resolve().parent.parent / 'graphs'

def contacts(variant='A'):
    if variant not in ('A','B'):
        raise ValueError(variant)
    ans = {}
    def put(i,j,d,a,b,s):
        key = (i,j,d)
        if key in ans:
            raise ValueError(('duplicate',key))
        ans[key] = (a,b,s)

    for (i0,j0),row in SEEDS.items():
        for d0,u in row.items():
            i,j,d = i0,j0,d0
            a,b = divmod(abs(u),10)
            s = 1 if u>0 else -1
            if variant == 'B' and abs(u) in (23,32):
                s = -s
            a -= 1
            b -= 1
            for _ in range(3):
                for m in (1,2,4,8,16):
                    put(i,j,d*m%31,a,b,s)
                    put(j,i,-d*m%31,b,a,s)
                if i==0:
                    a = (a+1)%3
                if j==0:
                    b = (b+1)%3
                i,j,d = PI[i],PI[j],7*d%31
    if len(ans) != 1050:
        raise ValueError(len(ans))
    return ans

def adjacency(variant='A', switch=()):
    """switch is an iterable of site numbers in 0..216."""
    chosen = set(switch)
    if not chosen <= set(range(217)):
        raise ValueError('site out of range')
    A = [bytearray(868) for _ in range(868)]
    for (i,j,d),(a,b,s) in contacts(variant).items():
        for x in range(31):
            p,q = 31*i+x,31*j+(x+d)%31
            sign = -s if (p in chosen) != (q in chosen) else s
            for u,h in enumerate(H):
                for v,k in enumerate(H):
                    if h[a]*k[b] == sign:
                        A[4*p+u][4*q+v] = 1
    return A

def graph6(A, complement=False):
    n = len(A)
    if not 63 <= n <= 258047:
        raise ValueError(n)
    data = bytearray([126,63+(n>>12),63+((n>>6)&63),63+(n&63)])
    x = k = 0
    for j in range(1,n):
        for i in range(j):
            x = (x<<1) | (A[j][i]^int(complement))
            k += 1
            if k == 6:
                data.append(63+x)
                x = k = 0
    if k:
        data.append(63+(x<<(6-k)))
    return bytes(data)+b'\n'

if __name__=='__main__':
    import sys
    if len(sys.argv) > 1:
        OUT = Path(sys.argv[1])
    for v in ('A','B'):
        A = adjacency(v)
        for degree in (300,567):
            path = OUT / f'srg868_{degree}_{v}.g6'
            path.write_bytes(graph6(A,degree==567))
            print(path.name)
