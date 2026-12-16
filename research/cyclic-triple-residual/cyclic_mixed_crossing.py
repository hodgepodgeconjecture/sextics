"""A mixed degree-eighteen node and its smoothing on the pinned sextic."""
import numpy as np

from cyclic_genus_four import kernel, rank
from cyclic_genus_four_node import E, multiply
from cyclic_mixed_eighteen import SPLIT, exponents, frame, image_span, map_type
from cyclic_mixed_deformations import moving_blocks
from small_denominator_bound import echelon, polynomial, source

# V, P, X_1, Y, L, U, B, C and the coefficient c of E in 7F.
SEED = np.array([
    3, 4, 0, 3, 0, 3, 1,  2, 2, 0, 0, 0, 4, 4,
    3, 3, 0, 1, 0, 0, 1,  4, 0, 0, 3, 0, 2, 3,
    1, 0, 0, 1,  1, 0, 0, 2,  1, 0, 0, 1,  1, 0, 0, 2,  0], dtype=np.int64)
FIXED = [32, 35, 36, 40, 41, 42]
SLICE = [i for i in range(44) if i not in FIXED]
ROWS = [i for i in range(37) if i != 24] + [24]


def factors(f, t):
    return [v for v, n in zip(f, exponents(t)) for _ in range(n)]


def restriction(x, modulus):
    f = np.split(x[:44], SPLIT)
    value = np.zeros(37, dtype=np.int64)
    jac = np.zeros((37, 44), dtype=np.int64)
    for t, c in (polynomial | {E: int(x[-1])}).items():
        parts = factors(f, t)
        value += c*multiply(parts, modulus)
        k = 0
        for start, v, d in zip((0, *SPLIT), f, exponents(t)):
            if d:
                df = c*d*multiply(parts[:k]+parts[k+1:], modulus) % modulus
                for i in range(len(v)):
                    jac[i:i+len(df), start+i] += df
            k += d
    return value % modulus, jac % modulus


def critical(x, modulus):
    value, jac = restriction(x, modulus)
    # Last two entries of the Schur complement are the two residual derivatives.
    m = jac[np.ix_(ROWS, SLICE)]
    for j in range(36):
        k = next(i for i in range(j, 36) if m[i, j] % 5)
        m[[j, k]] = m[[k, j]]
        m[j] = m[j]*pow(int(m[j, j]), -1, modulus) % modulus
        m[j+1:] = (m[j+1:]-m[j+1:, j, None]*m[j]) % modulus
    return np.concatenate([value, m[36, 36:]])


def check():
    assert polynomial[E] == 5 and source == (3, 0, 0, 3, 0, 0)
    f = np.split(SEED[:44], SPLIT)
    assert [a.tolist() for a in f[4:]] == [[1, 0, 0, 1], [1, 0, 0, 2]]*2
    assert map_type(f) == 'embedded' and image_span(f, 4) == 25
    assert rank(frame(f)[:, FIXED]) == 6 and SLICE[-2:] == [39, 43]
    value, jac = restriction(SEED, 5)
    assert not np.any(value) and rank(jac) == 36
    twisted = np.delete(jac[:-1], np.cumsum(list(map(len, f)))-1, axis=1)
    assert twisted.shape == (36, 36) and rank(twisted) == 34
    assert list(map(rank, moving_blocks(f))) == [32, 32]
    left = kernel(jac.T)[0]
    assert np.flatnonzero(left).tolist() == [12, 24] and list(left[[12, 24]]) == [1, 1]
    assert [left @ multiply(factors(f, t), 5) % 5 for t in (source, E)] == [1, 3]
    print('Embedded, ranks 36,32,32. Twisted kernel dimension two. A and E raise rank.')

    eq = critical(SEED, 25)
    assert not np.any(eq % 5)
    active = SLICE + [44]
    unit = np.eye(45, dtype=np.int64)
    diff = np.column_stack([((critical(SEED+5*unit[i], 25)-eq)//5) % 5 for i in active])
    assert diff.shape == (39, 39) and rank(diff) == 39
    hess = diff[-2:, :-1] @ kernel(jac[:, SLICE]).T % 5
    assert hess.tolist() == [[0, 1], [1, 4]]
    x = SEED.copy()
    modulus = 5
    for _ in range(7):
        err = critical(x, 5*modulus)
        assert not np.any(err % modulus)
        correction = echelon(np.column_stack([diff, -(err//modulus)]), True, 5)[0][:, -1]
        x[active] += modulus*correction
        modulus *= 5
        assert not np.any(critical(x, modulus))
    assert x[-1] == 5+2*5**7
    print('Split Hessian', hess.tolist(), 'and critical c =', x[-1], 'modulo', modulus)
    # On the fixed target instead, impose the two critical derivatives and
    # the 36 pivot rows. Only the last digit needs to be changed.
    fixed = x.copy()
    fixed[-1] = polynomial[E]
    keep = ROWS[:36] + [37, 38]
    minor = diff[keep, :-1]
    assert rank(minor) == 38
    err = critical(fixed, modulus)[keep]
    assert not np.any(err % 5**7)
    corr = echelon(np.column_stack([minor, -(err//5**7)]), True, 5)[0][:, -1]
    fixed[SLICE] += 5**7*corr
    value = critical(fixed, modulus)
    assert not np.any(value[keep]) and value[24] == 4*5**7
    print('At c=5 the critical value is 4 * 5^7 modulo 5^8.')
    return x, jac


def smoothing(x, jac):
    # Keep the two free displacements 125 and 125*z. Solve the other 36 rows
    # at c=5, digit by digit, and check the first possible residual coefficient.
    rows, cols = ROWS[:36], SLICE[:36]
    pivot = jac[np.ix_(rows, cols)]
    assert rank(pivot) == 36
    residuals = []
    for z in range(5):
        point = x.copy()
        point[-1] = polynomial[E]
        point[SLICE[-2:]] += 125*np.array([1, z])
        for i in range(3, 7):
            err = restriction(point, 5**(i+1))[0][rows]
            assert not np.any(err % 5**i)
            corr = echelon(np.column_stack([pivot, -(err//5**i)]), True, 5)[0][:, -1]
            point[cols] += 5**i*corr
        value = restriction(point, 5**7)[0]
        assert not np.any(value[rows]) and value[24] % 5**6 == 0
        residuals.append(int(value[24]//5**6))
    assert residuals == [(z+2*z*z) % 5 for z in range(5)]
    print('At c=5 the scaled residual reduces to z + 2z^2, with values', residuals)


if __name__ == '__main__':
    smoothing(*check())
