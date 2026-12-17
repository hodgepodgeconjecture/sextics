"""Reconstruct inputs from derivatives of the summed moving output.

Python 3.10+, python-flint and the target and transport replay dependencies.
Prepared with OpenAI Codex assistance.
"""
from functools import lru_cache

from flint import nmod_mat, nmod_mpoly_ctx

from cyclic_prym_wave_targets import labels, jet
from cyclic_prym_wave_transport import Level, basis, inv, mon as space_mon, p

C = nmod_mpoly_ctx.get(("u", "x", "s", "t"), p, "deglex")
u, x, s, t = C.gens()
zero, one = C.constant(0), C.constant(1)
o = (0, 0)
z, a = 8+s, 1+t
k = 5*inv(7) % p
w = z*z-4
D = w-4*a*k*k


def trim(f, n):
    return C.from_dict({e: int(b) for e, b in f.terms() if sum(e[2:]) <= n})


def rec(f, n):
    h = inv(f[o+o])
    g = 1-f*h
    r = one
    for _ in range(n):
        r = 1+trim(g*r, n)
    assert trim(f*r*h, n) == one
    return h*r


@lru_cache(None)
def mon(n):
    return [(j, q-j) for q in range(n+1) for j in range(q+1)]


@lru_cache(None)
def split(i):
    return [((j, k0), (i[0]-j, i[1]-k0)) for j in range(i[0]+1)
            for k0 in range(i[1]+1)]


def original(n):
    v = rec(D, n)
    m = trim(k*x+a*k*k*w*v, n)
    b = trim(k+2*a*k*k*(w+2*k)*x*v, n)
    c = trim(k*k*(1+a*(w+4*k))*x*x*v, n)
    return m, b, c, v


def matrices(n, d):
    # Take one more term of I,J before differentiation.
    m, b, c, v = original(n+1)
    I = trim(m*m+3*z*b*u, n+1)
    J = trim(2*m**3+9*z*m*b*u+27*z*z*(u**6+x**6+1+c*u*u), n+1)
    Qz = trim(6*z*v-2*rec(z, n), n)
    Qa = trim(4*rec(a, n)+20*rec(1+4*a, n)-12*k*k*v, n)
    L = 4-d*d
    M = rec(L, n)
    Lz, La = L.derivative(2), L.derivative(3)
    # Entries for each column block in (1), then (2), then (3), left minus right.
    di = [I.derivative(i) for i in range(4)]
    dj = [J.derivative(i) for i in range(4)]
    first = [(f, g, zero) for f, g in zip(di, dj)]
    first += [(zero, -3*inv(2)*I*f, g) for f, g in zip(di, dj)]
    first += [(-2*I, -3*J, zero), (J, 6*I**2, zero), (zero, -J, 4*I),
              (zero, I**2, -J), (zero, 3*inv(2)*I**2, zero), (zero, zero, -I)]
    levels = [(zero, zero)]*14
    levels[2], levels[3] = (Lz, zero), (La, zero)
    levels[6], levels[7] = (zero, Lz), (zero, La)
    levels[10], levels[13] = (-2*L, zero), (2*one, zero)
    levels[12], levels[9] = (zero, -3*(4-L)), (zero, -3*(4-L)*L)
    flux = [(zero, zero)]*14
    flux[2], flux[3] = (-Qz*inv(6), zero), (-Qa*inv(6), zero)
    flux[6], flux[7] = (zero, -Qz*inv(6)), (zero, -Qa*inv(6))
    flux[8], flux[10], flux[13] = (-4*one, zero), (2*inv(3)*one, zero), (-5*inv(3)*M, zero)
    flux[11], flux[9], flux[12] = (zero, -one), (zero, 6*one), (zero, 10*M-1)
    bounds = [7, 11, 10, 5, 3, 5, 4]
    rows = {(i, f): j for j, (i, f) in enumerate(
        (i, f) for i, h in enumerate(bounds) for f in mon(h))}
    blocks = [mon(6)[:-1], mon(6)[:-1], mon(4), mon(4), mon(5), mon(5)[:-1],
              mon(3), mon(3), mon(5), mon(1), mon(5), mon(4), mon(3), mon(5)]
    cols = [(i, f) for i in range(14) if i not in (2, 6) for f in blocks[i]]
    cols += [(i, f) for i in (2, 6) for f in blocks[i]]
    mat = {e: nmod_mat(len(rows), len(cols), p) for e in mon(n)}
    for j, (i, f) in enumerate(cols):
        for l, g in enumerate(first[i]+levels[i]+flux[i]):
            for e, coeff in g.terms():
                if sum(e[2:]) <= n:
                    mat[e[2:]][rows[l, (f[0]+e[0], f[1]+e[1])], j] = int(coeff)
        # Plane divergence in (3). Base divergence is applied in evolution().
        if i in (0, 1, 4, 5) and f[i % 2]:
            h = i % 2
            ix = rows[5+i//4, (f[0]-1+h, f[1]-h)]
            mat[o][ix, j] += f[h]
    return mat, cols


def take(rows, subset):
    return nmod_mat([rows[i] for i in subset], p)


def eye(n):
    return nmod_mat([[int(i == j) for j in range(n)] for i in range(n)], p)


def stack(A, B):
    return nmod_mat(A.tolist()+B.tolist(), p)


def series(n, d, det):
    mat, cols = matrices(n, d)
    assert len(cols) == 236
    eq = {v: nmod_mat(m.tolist()[:211], p) for v, m in mat.items()}
    extra = {v: nmod_mat(m.tolist()[211:], p) for v, m in mat.items()}
    M = nmod_mat([r[:211] for r in eq[o].tolist()], p)
    assert M.det() == det
    N = M.inv()
    ix = [i for i, (j, _) in enumerate(cols) if j in (12, 13)]
    ia = [i for i, (j, _) in enumerate(cols) if j in (3, 7)]
    keep = list(range(15))+list(range(21, 31))
    skip = [i for i in range(36) if i not in keep]
    lift, out, act, low = {}, {}, {}, {}
    for v in mon(n):
        init = eye(25) if v == o else nmod_mat(25, 25, p)
        rem = eq[o]*stack(nmod_mat(211, 25, p), init)
        for i, j in split(v):
            if i != o:
                rem += eq[i]*lift[j]
        lift[v] = stack(-N*rem, init)
        values = lift[v].tolist()
        out[v] = take(values, ix)
        act[v] = take(values, ia)
        H = nmod_mat(36, 25, p)
        check = nmod_mat(211, 25, p)
        for i, j in split(v):
            check += eq[i]*lift[j]
            H += extra[i]*lift[j]
        assert not check.rank() and not take(H.tolist(), skip).rank()
        low[v] = take(H.tolist(), keep)
    return out, act, low


def evolution(n, out, act, low):
    # f_z = -partial_a(act*f)-low*f. Free columns are pure a coefficients.
    f = {(0, i): nmod_mat([[int(j == l+25*i) for j in range(25*(n+1))]
                           for l in range(25)], p) for i in range(n+1)}
    outputs = {}
    for i, j in mon(n):
        if i:
            M = nmod_mat(25, (n+1)*25, p)
            for v, w0 in split((i-1, j+1)):
                M -= (act[v]*f[w0])*(j+1)
            for v, w0 in split((i-1, j)):
                M -= low[v]*f[w0]
            f[i, j] = M*inv(i)
        H = nmod_mat(out[o].nrows(), (n+1)*25, p)
        for v, w0 in split((i, j)):
            H += out[v]*f[w0]
        outputs[i, j] = H
    return outputs


def combined(groups, h):
    blocks = []
    for v in mon(h):
        pieces = [g[v].tolist() for g in groups]
        blocks.extend([sum((r[:25*(h+1)] for r in strip), []) for strip in zip(*pieces)])
    return nmod_mat(blocks, p)


def targets(n):
    m, b, _, v = original(n)
    result = []
    for e in labels:
        H = [zero]*3
        for (i, j, l, r, f, g), c in jet(e).items():
            assert r <= 2 and g == 0
            H[r] += int(c.numerator)*inv(c.denominator)*x**i*z**j*a**l*u**f
        h0, h1, h2 = [trim(y*v, n) for y in H]
        A = trim(2*m*h2+3*z*h1, n)
        B = trim((6*m*m+9*z*b*u)*h2+9*z*m*h1+27*z**2*h0, n)
        result.append((A, B))
    return result


def projection(n):
    m, b, c, _ = original(n)
    r, q = rec(3*z, n), rec(27*z*z, n)

    def reduced(A, B):
        H, R = trim((B-3*m*A)*q, n), trim(A*r, n)

        def co(f, j):
            return C.from_dict({(0, h, l, y): int(c0) for (i, h, l, y), c0 in f.terms()
                                if i == j})

        y = [co(H, j) for j in range(6)]
        l = [co(R, j) for j in range(4)]
        h1 = m*b*y[1]+y[5]*(b*b-4*c*m)*b*inv(12)-b*b*inv(2)*l[0]-2*m*(x**6+1)*l[2]
        h3 = y[3]*b-4*c*l[2]*inv(3)
        return h1, h3, y[4], l[3]

    columns = [reduced(*([u**i*x**j, zero] if l == 0 else [zero, u**i*x**j]))
               for l in range(2) for i, j in mon(3+2*l)]
    return {v: nmod_mat([[int(f[(0, j)+v]) for f in polys]
                         for polys, bound in zip(zip(*columns), [9, 4, 2, 1])
                         for j in range(bound)], p) for v in mon(n)}


def check_level(O, B):
    # Independently compare all 25 columns and the scalar cyclic determinant.
    level = Level(3)
    for j, e in enumerate(mon(4)+mon(3)):
        m = (int(j >= 15),)+e
        assert m in basis(4)
        vz = space_mon(m)*(4-9)
        if j >= 15:
            vz *= inv(3)
        assert level.solve(vz, 1) == [int(c) for c in O.transpose().tolist()[j]]
    row = nmod_mat([O.tolist()[9]], p)
    rows = []
    for _ in range(25):
        rows += row.tolist()
        row = row*B
    assert nmod_mat(rows, p).det() == 595
    print("25 tangent comparisons OK, scalar determinant 595")


def main():
    data = targets(4)
    proj = projection(6)
    assert proj[o].rank() == 14
    groups, mixed = [], []
    for i, (d, det, n) in enumerate(((3+s, 93, 6), (4+3*s, 701, 6), (5+2*s+6*t, 345, 4))):
        O, B, L = series(n, d, det)
        if i == 0:
            check_level(O[o], B[o])
        groups.append(evolution(4, O, B, L))
        for h in ([0, 1], [1, 2], [2, 3, 4])[i]:
            M = combined(groups, h)
            assert M.rank() == min(M.nrows(), M.ncols())
            K = nmod_mat([[int(q[l][w0+v]) for q in data]
                          for v in mon(h) for l in range(2) for w0 in mon(3+2*l)], p)
            both = stack(M.transpose(), K.transpose())
            assert both.rank() == min(M.nrows(), M.ncols()+26)
            print("levels", i+1, "order", h, "rank", M.rank(), "augmented", both.rank())
        if i < 2:
            P = {}
            for v in mon(n):
                P[v] = nmod_mat(16, 25, p)
                for j, l in split(v):
                    P[v] += proj[j]*O[l]
            mixed.append(evolution(n, P, B, L))
            for h in ([1, 2], [5, 6])[i]:
                M = combined(mixed, h)
                assert M.rank() == min(14*len(mon(h)), M.ncols())
                print("reduced levels", i+1, "order", h, "rank", M.rank())


if __name__ == "__main__":
    main()
