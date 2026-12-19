"""A finite check of the phase and dimension argument for distinct roots.

Python 3.10+. Prepared with OpenAI Codex assistance.
"""

from itertools import permutations, product
from math import factorial


def check(lines, points):
    # Vertices of the component of the symmetric difference, with roots 0 and 1.
    columns = [v for v in product((-1, 0, 1), repeat=lines) if any(v) and sum(v) % 3 == 0]

    def connected(edges):
        seen = {0}
        while True:
            new = seen.copy()
            for q in edges:
                if any(q[i] for i in seen):
                    new.update(j for j, x in enumerate(q) if x)
            if new == seen:
                return len(seen) == lines
            seen = new

    phases = 0
    good = set()
    for equations in product(columns, repeat=points):
        if not all(
            (sum(r) - int(j == 0) + int(j == 1)) % 3 == 0 for j, r in enumerate(zip(*equations))
        ):
            continue
        if not connected(equations):
            continue
        phases += 1
        if max(sum(row.count(u) for row in equations) for u in (-1, 1)) > min(points, lines - 1):
            continue
        good.add(equations)
    paths = set()
    if lines == points + 1:
        for internal in permutations(range(2, lines)):
            walk = (0, *internal, 1)
            pairs = [
                tuple(int(l == i) - int(l == j) for l in range(lines))
                for i, j in zip(walk, walk[1:])
            ]
            paths.update(permutations(pairs))
        assert len(paths) == factorial(points) * factorial(lines - 2)
    assert paths == good
    print(lines, points, phases, len(good))
    return phases, len(good)


if __name__ == "__main__":
    for lines, points in [(2, 1), (2, 2), (3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (4, 4)]:
        check(lines, points)
