"""Replay the modular seed and every catalogued graph with NumPy, without a graph search."""
import argparse
import hashlib
import json
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
if not (HERE / 'construct.py').exists():
    sys.path.insert(0, str(HERE.parent / 'srg1296_nl13_20261124'))
from construct import local, write_g6

def read(name):
    return json.loads((HERE / name).read_text())

def spread_matrix(spread):
    assert sorted(v for block in spread for v in block) == list(range(144))
    relation = np.zeros((144, 144), dtype=np.int32)
    for block in spread:
        assert len(block) == 12
        relation[np.ix_(block, block)] = 1
    np.fill_diagonal(relation, 0)
    return relation

@lru_cache(None)
def constituents(label, index):
    seed = local()[1 if label == 'X' else 2]
    net = read(f'net_orbits_{label}.json')[index]['spreads']
    lines = [spread_matrix(spread) for spread in net]
    net_graph = sum(lines)
    residual = 1 - np.eye(144, dtype=np.int32) - net_graph - seed
    assert np.min(residual) == 0 and net_graph.max() == 1
    return net_graph, [*lines, seed, residual]

def graphs():
    marks = np.arange(9)
    line_ids = (marks % 3, marks // 3, (marks // 3 + marks) % 3, (marks // 3 - marks) % 3)
    eye = np.eye(9, dtype=np.int32)
    directions = [(row[:, None] == row).astype(np.int32) - eye for row in line_ids]
    for item in read('lift_recipes.json'):
        net_graph = None
        layers = []
        for layer in item['layers']:
            F, parts = constituents(layer['host'], layer['net'])
            perm = layer['permutation']
            assert sorted(perm) == list(range(144))
            cells = np.ix_(perm, perm)
            if net_graph is None:
                net_graph = F[cells]
            else:
                assert np.array_equal(net_graph, F[cells])
            layers.append(parts[3 + layer['side']][cells])
        identity = np.eye(144, dtype=np.int32)
        assert np.array_equal(sum(layers), 2 * (1 - identity - net_graph))
        A = np.kron(net_graph, eye)
        for layer, direction in zip(layers, directions):
            A += np.kron(layer + identity, direction)
        yield item['file'], A
    for item in read('local_fusions.json'):
        label, index, mask = item['source']
        _, parts = constituents(label, index)
        yield item['file'], sum(part for bit, part in zip(mask, parts) if bit)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='directory for the reconstructed graph6 files')
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    expected = {}
    for line in (HERE / 'SHA256SUMS').read_text().splitlines():
        digest, filename = line.split()
        expected[Path(filename).name] = digest
    rebuilt = set()
    for filename, graph in graphs():
        path = args.directory / filename
        write_g6(graph, path)
        assert hashlib.sha256(path.read_bytes()).hexdigest() == expected[filename], filename
        rebuilt.add(filename)
    assert rebuilt == set(expected)
    print(f'Rebuilt all {len(rebuilt)} witnesses with the recorded graph6 hashes.')

if __name__ == '__main__':
    main()
