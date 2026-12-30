"""Compare spatial-tree and direct pair searches without timing file I/O."""

from time import perf_counter

import numpy as np

from molecular_dynamic import Box


def benchmark(count, seed=11):
    rng = np.random.default_rng(seed)
    box = Box([count ** (1 / 3) * 1.8] * 3)
    positions = rng.uniform(0, 1, (count, 3)) * box.lengths
    start = perf_counter()
    pairs, _, _ = box.pairs(positions, 2.5)
    tree_time = perf_counter() - start

    start = perf_counter()
    i, j = np.triu_indices(count, 1)
    distance = np.linalg.norm(box.displacement(positions[i] - positions[j]), axis=1)
    inside = distance < 2.5
    direct_time = perf_counter() - start
    assert len(pairs) == np.count_nonzero(inside)
    return len(pairs), tree_time, direct_time


if __name__ == "__main__":
    print("particles | neighbors | tree (ms) | direct (ms)")
    for count in [200, 1000, 2000]:
        pairs, tree, direct = benchmark(count)
        print(f"{count:9} | {pairs:9} | {tree * 1000:9.3f} | {direct * 1000:11.3f}")
