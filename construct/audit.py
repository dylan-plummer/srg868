"""Optional third-party cross-check. Requires networkx and pynauty.
An optional argument is the path to Kovaľ's graph6 file on 217 vertices.
"""
import sys
from collections import Counter
from pathlib import Path
import networkx as nx
import pynauty as pn
sys.path.insert(0, str(Path(__file__).resolve().parent))
from construct import OUT, adjacency

def read(path):
    return nx.from_graph6_bytes(path.read_bytes().strip())

def naut(g):
    return pn.Graph(len(g),adjacency_dict={v:list(g[v])for v in g})

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable assertions')
    for name in 'AB':
        G=read(OUT/f'srg868_300_{name}.g6')
        A=adjacency(name)
        assert all(set(G[v])=={i for i,x in enumerate(row)if x}for v,row in enumerate(A))
        H=read(OUT/f'srg868_567_{name}.g6')
        assert nx.utils.graphs_equal(H,nx.complement(G))
        Q=nx.Graph()
        Q.add_nodes_from(range(217))
        Q.add_edges_from((x//4,y//4) for x,y in G.edges)
        aut=pn.autgrp(naut(G))
        assert aut[2]==0
        print(name,'automorphism order',int(aut[1]),'vertex orbit sizes',sorted(Counter(aut[3]).values()))
        if len(sys.argv)>1:
            donor=read(Path(sys.argv[1]))
            assert pn.isomorphic(naut(nx.complement(Q)),naut(donor))
            print(name,'quotient complement matches supplied donor')
