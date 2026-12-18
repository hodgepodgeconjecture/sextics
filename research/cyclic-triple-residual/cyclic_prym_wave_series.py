"""Linear equations for sums of moving contributions.

Python 3.10+, SymPy and python-flint. Prepared with OpenAI Codex assistance.
"""
import sympy as s
from flint import nmod_mat

from cyclic_prym_wave_transport import (
    I, J, Iz, Jz, Ia, Ja, Level, basis, inv, mon, p, parts, zero,
)


def plane(n):
    return [(0, j, t-j) for t in range(n+1) for j in range(t+1)]


def plane6():
    return [t for t in plane(6) if t[1] <= 5]


def level_free(I=I, J=J, Iz=Iz, Jz=Jz, Ia=Ia, Ja=Ja, det=350):
    # Block order p_u,p_x,p_z,p_a, q_u,q_x,q_z,q_a, s,b,C,h, A,B.
    polynomials = [plane6(), plane6(), plane(4), plane(4),
                   plane(5), plane(5)[:-1], plane(3), plane(3),
                   plane(5), plane(1), plane(5), plane(4), plane(3), plane(5)]
    di = [I.derivative(1), I.derivative(2), Iz, Ia]
    dj = [J.derivative(1), J.derivative(2), Jz, Ja]
    columns = [(v, w, zero) for v, w in zip(di, dj)]
    columns += [(zero, -3*inv(2)*I*v, w) for v, w in zip(di, dj)]
    columns += [
        (-2*I, -3*J, zero), (J, 6*I**2, zero), (zero, -J, 4*I),
        (zero, I**2, -J), (zero, 3*inv(2)*I**2, zero), (zero, zero, -I),
    ]
    free = (2, 6, 12, 13)
    inputs = [(i, t) for i in free for t in polynomials[i]]
    unknowns = [(i, t) for i in range(14) if i not in free for t in polynomials[i]]

    def column(i, t):
        values = [f*mon(t) for f in columns[i]]
        degrees = [7, 11, 10]
        assert all(f.total_degree() <= n for f, n in zip(values, degrees))
        return [int(f[j]) for f, n in zip(values, degrees) for j in plane(n)]

    M = nmod_mat([column(i, t) for i, t in unknowns], p).transpose()
    N = nmod_mat([column(i, t) for i, t in inputs], p).transpose()
    assert M.nrows() == M.ncols() == 180 and M.det() == det != 0
    T = -M.inv()*N
    assert M*T == -N
    positions = {t: i for i, t in enumerate(unknowns)}
    cap = nmod_mat([T.tolist()[positions[10, (0, j, 5-j)]] for j in range(6)], p)
    if det == 350:
        assert nmod_mat([v[25:31] for v in cap.tolist()], p).det() == 17
        print("linear system 180, determinant 350, first six output columns 17")
    return T, cap, positions


def motion(T, cap, positions):
    ident = nmod_mat([[int(i == j) for i in range(6)] for j in range(6)], p)
    rows = []
    for d, determinant in ((3, 370), (4, 20)):
        L = 4-d*d
        level = Level(d)
        last = nmod_mat([v[-6:] for v in cap.tolist()], p)
        assert (last*L-ident).det() == determinant
        group = []
        for t in basis(4):
            f = mon(t)
            a0 = level.solve(f, 0)
            a1 = level.solve(f, 1)
            row = [b-a for a, b in zip(a0, a1)]
            data = nmod_mat([[0]*25+row], p).transpose()
            c = (T*data).entries()

            def poly(i):
                return sum((mon(j)*int(c[k]) for (l, j), k in positions.items()
                            if i == l), zero)

            A, B = [sum(mon(j)*int(v) for j, v in zip(plane(n), values))
                    for n, values in ((3, row[:10]), (5, row[10:]))]
            C, b = poly(10), poly(9)
            f0, f1 = parts(f)
            assert (L*C-B)*L == -d*f0
            assert 3*L*(A+L*b) == -2*f1
            group.append(row)
        assert nmod_mat(group, p).rank() == 25
        rows.extend(group if d == 3 else group[:6])
    assert nmod_mat(rows, p).det() == 967
    print("two 25-dimensional images, pencil determinants 370 and 20, sum minor 967")


def telescope():
    # Contract once before imposing the two divergence recurrences.
    i, j, a, b, h, v, c, n, q_i = s.symbols("i j A b h s C n qI")
    B, b1, a0, B0 = s.symbols("B b_next A_prev B_prev")
    P = 4*i**3-j**2
    rho = i**3/P
    p_i = 2*i*v-b*j
    p_j = 3*i*q_i/2+(3*v+c)*j-(6*b+h+3*a/2)*i**2
    q_j = h*j+i*(B-4*c)
    y_i = j*p_i+i**2*q_i
    y_j = j*p_j+i**2*q_j
    y_P = 12*i**2*y_i-2*j*y_j
    dp = 4*v+(2*n-s.Rational(2, 3))*c+(s.Rational(5, 3)-2*n)*B0
    dq = h+(12*n-6)*b-3*n*b1+(1-3*n)*a+(12*n-10)*a0
    dy = j*dp+p_j+i**2*dq+2*i*q_i
    # Divide the identity for -rho^n Y/I^3 by rho^(n-1).
    value = -(y_P/P-6*dy-6*(n*(3*y_i/i-y_P/P)-3*y_i/i))
    current = (6*n+1)*rho*(12*i**2*a-2*j*B)+18*n*i**2*b1
    previous = (6*n-5)*(12*i**2*a0-2*j*B0)+18*(n-1)*i**2*b/rho
    assert s.cancel(value-previous+current) == 0
    print("consecutive terms telescope for symbolic n")


def example():
    z, t, i, j, U, c = s.symbols("z t i j u c")
    P = 4*z**6*i**3-j**2
    Q = t/(4*z**6-c**2)
    F = j**2-c**2*i**3
    A = 2*c*z*U**3/(4*z**6-c**2)
    v = c*i**2*U**3/F
    assert s.cancel(v*(P.diff(z)+P*Q.diff(z)/Q)-12*(z**2*i)**2*A) == 0
    print("varying model gives a rational primitive")


if __name__ == "__main__":
    motion(*level_free())
    telescope()
    example()
