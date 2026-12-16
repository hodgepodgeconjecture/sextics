"""Mixed terms required at a contributing join. OpenAI Codex assisted."""

from itertools import combinations

from small_denominator_bound import polynomial


Z = "uvTxyw"
ALL = frozenset(range(6))
WORDS = "TTTuuu TTTuyw TTTvxy uuuvxy uuxyww uvyyyw".split()
MIXED = [tuple(word.count(a) for a in Z) for word in WORDS]
FERMAT = {tuple(6*int(i == j) for j in ALL): 7 for i in ALL}


def rep(I):
    return I if 0 in I else ALL - I


def name(I):
    return "".join(Z[i] for i in sorted(I))


def obstructions(I, possible):
    for k, m in enumerate(MIXED, start=1):
        if sum(m[i] for i in I) not in (2, 3, 4):
            continue
        neighbors = {rep(I ^ {i, j}) for i in I for j in ALL - I if m[i]+m[j] >= 4}
        if not (neighbors & possible):
            yield k


def main():
    assert dict(polynomial) == FERMAT | dict.fromkeys(MIXED, 5)
    possible = {rep(frozenset(I)) for I in combinations(ALL, 3)}
    assert len(possible) == 10
    while possible:
        deleted = {I: tuple(obstructions(I, possible)) for I in possible}
        deleted = {I: bad for I, bad in deleted.items() if bad}
        assert deleted
        print(sorted((name(I), bad) for I, bad in deleted.items()))
        possible.difference_update(deleted)


if __name__ == "__main__":
    main()
