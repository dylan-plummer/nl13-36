"""Compute the automorphism order of the graph6 witness with two implementations."""
from collections import Counter
from pathlib import Path
import igraph as ig
import networkx as nx
import pynauty
path=Path(__file__).with_name('srg1296_481_172_182.g6')
G=nx.read_graph6(path)
_,mantissa,exponent,orbits,count=pynauty.autgrp(pynauty.Graph(len(G),adjacency_dict={v:list(G[v]) for v in G}))
order=round(mantissa*10**exponent)
print('nauty order',order,'vertex orbit lengths',sorted(Counter(orbits).values()),flush=True)
B=ig.Graph(n=len(G),edges=list(G.edges))
check=B.count_automorphisms(sh='flm')
print('bliss order',check,flush=True)
assert check==order and len(set(orbits))==count
