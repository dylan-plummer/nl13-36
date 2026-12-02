"""Verify nonisomorphism of the 38 large graphs by counting K4s through vertices."""
from collections import Counter
from pathlib import Path
import json
import numpy as np
from audit_catalog import decode

HERE = Path(__file__).resolve().parent

def vertex_histogram(path):
    masks = decode(path.read_bytes())
    n = len(masks)
    adjacency = np.unpackbits(np.frombuffer(
        b''.join(m.to_bytes(n // 8, 'little') for m in masks),
        dtype=np.uint8).reshape(n, -1), axis=1, bitorder='little')
    # These two checked automorphisms are transitive on the nine marks
    # above any given cell, so one representative counts all nine.
    vertices = np.arange(n)
    for dx, dy in ((1, 0), (0, 1)):
        perm = 9*(vertices//9) + 3*((vertices//3+dx)%3) + (vertices+dy)%3
        assert np.array_equal(adjacency, adjacency[np.ix_(perm, perm)])
    counts = Counter()
    for v in range(0, n, 9):
        neighbors = np.flatnonzero(adjacency[v])
        link = adjacency[np.ix_(neighbors, neighbors)].astype(np.float64)
        # Each triangle in the neighborhood is counted six times.
        ordered = int(np.sum((link @ link) * link))
        assert ordered % 6 == 0
        counts[ordered // 6] += 9
    return tuple(sorted(counts.items()))

def main():
    saved = json.loads((HERE / 'clique_invariants.json').read_text())
    seen = set()
    for r in saved:
        counts = vertex_histogram(HERE / 'graphs' / r['file'])
        assert counts == tuple(map(tuple, r['vertex_histogram']))
        assert counts not in seen
        seen.add(counts)
    assert len(seen) == 38
    print('All 38 vertex histograms are different. Every recorded count agrees with triangles in the vertex neighborhoods.')

if __name__ == '__main__':
    main()
