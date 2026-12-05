"""Truncated local polynomial quotients over the integers modulo four."""

from functools import lru_cache
import time
import numpy as np
from scipy.sparse import csr_matrix
from nonic_binary_macaulay import monomials


def bits(x):
    while x:
        b = x & -x
        x ^= b
        yield b.bit_length() - 1


def add(a, b):
    x, h = a
    y, k = b
    return x ^ y, h ^ k ^ (x & y)


def negative(a):
    x, h = a
    return x, h ^ x


def act(m, a):
    """Apply a Z/4-linear map given by the images of its generators."""
    lo, hi = a
    r = (0, 0)
    for j in bits(lo):
        r = add(r, m[j])
    v = r[1]
    for j in bits(hi):
        v ^= m[j][0]
    return r[0], v


def translate(gens, mask):
    p = [(mask >> j) & 1 for j in range(25)]
    anchor = p.index(1)

    @lru_cache(None)
    def image(term):
        if not term:
            return {(): 1}
        j = term[-1]
        out = {}
        for m, c in image(term[:-1]).items():
            if p[j]:
                out[m] = out.get(m, 0) + c
            if j != anchor:
                key = m + (j - int(j > anchor),)
                out[key] = out.get(key, 0) + c
        return out

    out = []
    for d, C in gens:
        mt = monomials(25, d)
        ims = [image(t) for t in mt]
        terms = sorted(set().union(*(set(im) for im in ims)))
        idx = {m: j for j, m in enumerate(terms)}
        ptr = [0]
        col = []
        val = []
        for im in ims:
            for m, c in im.items():
                col.append(idx[m])
                val.append(c)
            ptr.append(len(col))
        vals = C @ csr_matrix((np.array(val, np.uint8), col, ptr), shape=(len(mt), len(terms)))
        for row in vals & 3:
            out.append([(terms[i], int(row[i])) for i in np.flatnonzero(row)])
    return out


class LiftedEchelon:
    """Echelon relations over Z/4 using a low and high bit plane per row."""

    def __init__(self):
        self.unit = {}
        self.even = {}

    def insert(self, lo, hi):
        while lo:
            j = lo.bit_length() - 1
            if j not in self.unit:
                self.unit[j] = (lo, hi)
                return
            p, q = self.unit[j]
            hi ^= q ^ (lo & p)
            lo ^= p
        while hi:
            j = hi.bit_length() - 1
            if j in self.unit:
                hi ^= self.unit[j][0]
                continue
            if j not in self.even:
                self.even[j] = hi
                return
            hi ^= self.even[j]

    def finish(self, width):
        # Even relations inserted before the final odd pivots can acquire new leaders.
        E = {}
        for w in self.even.values():
            while w:
                j = w.bit_length() - 1
                if j in self.unit:
                    w ^= self.unit[j][0]
                    continue
                if j not in E:
                    E[j] = w
                    break
                w ^= E[j]
        free = [j for j in range(width) if j not in self.unit]
        apos = {v: i for i, v in enumerate(free)}
        # For each original coordinate, the image modulo the odd equations reduced over F2.
        # Below these images also reduce even pivots when the coefficient is doubled.
        double = []
        unitimage = []
        e_rows = []
        for j in range(width):
            if j in self.unit:
                v = self.unit[j][0] ^ (1 << j)
            elif j in E:
                v = E[j] ^ (1 << j)
            else:
                double.append(1 << apos[j])
                continue
            r = 0
            for b in bits(v):
                r ^= double[b]
            double.append(r)
        for j in sorted(E):
            r = 1 << apos[j]
            for b in bits(E[j] ^ (1 << j)):
                r ^= double[b]
            e_rows.append(r)
        for j in range(width):
            if j not in self.unit:
                unitimage.append((1 << apos[j], 0))
                continue
            lo, hi = self.unit[j]
            p = (0, 0)
            for b in bits(lo ^ (1 << j)):
                p = add(p, unitimage[b])
            # e_j = -(sum of other odd terms + twice all high bits).
            x, h = negative(p)
            for b in bits(hi):
                h ^= double[b]
            unitimage.append((x, h))
        return unitimage, e_rows, len(free)


def border(F, n, limit):
    """Return (special dimension, doubled dimension) at each displacement order."""
    history = []
    maps = []
    sizes = []
    even = []
    unit = []
    tic = time.monotonic()
    for d in range(limit + 1):
        s = sizes[-1] if d else 0
        width = 1 + n * s
        B = LiftedEchelon()
        if d:
            for i in range(n):
                offset = 1 + i * s
                for w in even:
                    B.insert(0, w << offset)
        if d >= 2:
            M = maps[-1]
            for i in range(n):
                oi = 1 + i * s
                for j in range(i):
                    oj = 1 + j * s
                    for (a, b), (e, f) in zip(M[j], M[i]):
                        B.insert((a << oi) ^ (e << oj), (b << oi) ^ ((f ^ e) << oj))

        @lru_cache(None)
        def ev(term, level):
            if not term:
                return unit[level]
            if len(term) > level:
                return (0, 0)
            return act(maps[level][term[0]], ev(term[1:], level - 1))

        for eq in F:
            z = (0, 0)
            for m, c in eq:
                if len(m) > d:
                    continue
                if m:
                    a, h = ev(m[1:], d - 1)
                    shift = 1 + m[0] * s
                    v = (a << shift, h << shift)
                else:
                    v = (1, 0)
                if c == 3:
                    v = negative(v)
                if c == 2:
                    v = (0, v[0])
                z = add(z, v)
            B.insert(*z)
        U, even, b = B.finish(width)
        a = b - len(even)
        length = a + b
        print(
            d,
            "special",
            b,
            "double",
            a,
            "length",
            length,
            "sec",
            round(time.monotonic() - tic, 2),
            flush=True,
        )
        sizes.append(b)
        unit.append(U[0])
        maps.append([U[1 + i * s : 1 + (i + 1) * s] for i in range(n)])
        ev.cache_clear()
        history.append((b, a))
        if d and length == last:
            return history
        last = length
    return history
