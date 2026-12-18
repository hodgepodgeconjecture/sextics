"""Exact checks for cyclic-prym-ladder.md.

Python 3.10+ and SymPy. Prepared with OpenAI Codex assistance.
"""

from itertools import product

import sympy as sy


def zero(value):
    assert sy.expand(value) == 0, value


def operators():
    M, L, mu = sy.symbols("M L mu")
    P, Q = 4*M, 4*M-L**2
    f = sy.Function("f")(M, L)

    def X(g):
        return g.diff(L)

    def D(g):
        return g.diff(M)

    def Y(g):
        return X(g)+L*D(g)/2

    def p(g):
        return D(g)/4+X(g)/(2*L)

    def q(g):
        return -X(g)/(2*L)

    def R(g):
        return Y(X(g))+mu*D(g)

    def E(g):
        return M*D(g)+L*X(g)/2

    def J(g):
        return P**2*p(g)+Q**2*q(g)+((sy.S.Half-mu)*P+mu*Q)*g

    def K(g):
        return J(g)+(P+Q)*g

    zero(R(f)-X(Y(f))+(sy.S.Half-mu)*D(f))
    zero(-R(f)/4-(P-Q)*p(q(f))+mu*p(f)-(sy.S.Half-mu)*q(f))
    zero(R(J(f))-K(R(f)))
    zero(D(R(f))-R(D(f)))
    zero(K(D(f))/4+R(L**2*f)/4-E(E(f))-3*E(f)/2-f/2)
    zero(D(J(f))/4-J(D(f))/4-2*E(f)-f/2)
    zero(D(K(f))/4-K(D(f))/4-2*E(f)-5*f/2)

    # Check the coefficient of T^(j+3) after using the Euler relation.
    delta = 1/(2*(mu+1))
    change = ((4*M-L**2)*X(f)-(2*mu+1)*L*f)/(4*(mu+1))
    weight = E(f)-(mu-sy.S.Half)*f
    zero(sy.cancel(X(f)-delta*R(L*f)-D(change)+2*delta*X(weight)))

    # The two conditions for mixed strict fields.
    A, B, h = (sy.Function(name)(M, L) for name in ("A", "B", "h"))
    c = D(h)/2
    rho = 1-2*mu
    a1, a2 = Y(h)+B, X(h)+B
    common = R(h)+D(A)+X(B)
    zero(a1-a2-L*c)
    zero(X(a1)+D(A)-rho*c-common)
    zero(Y(a2)+D(A-L*B/2)-(rho-1)*c-common)
    print("Two ordered products, raising and lowering, mixed source")


def split():
    M, L, mu = sy.symbols("M L mu")
    # Coefficients are relative to B. The X and D below act on densities.
    def X(f):
        return sy.diff(f, L)+(2*mu-1)*f/L

    def D(f):
        return sy.diff(f, M)

    def R(f):
        return X(X(f))+L*D(X(f))/2+mu*D(f)

    source = ((4*M-L**2)*X(1)-(2*mu+1)*L)/(4*(mu+1))
    H = M*L/(2*mu*(mu+1))-L**3/(2*(mu+1)*(2*mu+1))
    zero(sy.cancel(R(H)-source))
    zero(sy.cancel(D(source)-(2*mu-1)/((mu+1)*L)))
    zero(D(D(source)))
    h = -D(H)-L/(2*(mu+1))
    zero(sy.cancel(X(h)+1))
    zero(D(h))

    u, v, T, x, y, w = sy.symbols("u v T x y w")
    spatial = v, x, y, w
    N = sum(t**6 for t in spatial)
    F = T**6+u**3*T**3+u**6+N
    for j, B in enumerate((u*v*w, v*x)):
        A = T**(j+3)*B
        U = [t*A/(6*N) for t in spatial]
        zero(sy.cancel(sum(b*F.diff(t) for b, t in zip(U, spatial))-A))
        zero(sy.cancel(sum(b.diff(t) for b, t in zip(U, spatial))))
    print("Split members, two nonconstant source terms and strict fields")


def weight(s):
    u, _, x, y, w = s
    return (2*u+3*x+3*y+w) % 6


def box(d, h=3):
    return [s for s in product(range(5), repeat=5)
            if sum(s) == d and weight(s) == h]


def labels():
    u, v, x, y, w = spatial = sy.symbols("u v x y w")
    L = u**3+u*y*w+v*x*y
    M = u**3*v*x*y+u**2*w**2*x*y+u*v*y**3*w
    grad = [L.diff(t) for t in spatial]
    ideal = sy.groebner(grad, *spatial, domain=sy.QQ)
    for t in spatial:
        assert ideal.reduce(M.diff(t))[1] == 0

    # Exact degree-by-degree dimensions after setting all fifth powers to zero.
    answers = []
    for d in (6, 5, 12, 11, 18, 17):
        low = box(d-3)
        data = []
        for i, f in enumerate(grad):
            mon = sy.Poly(f, *spatial).terms()
            wi = (2, 0, 3, 3, 1)[i]
            for m in box(d-5, (3+wi) % 6):
                row = [0]*len(low)
                for a, val in mon:
                    target = tuple(j+k for j, k in zip(a, m))
                    if target in low:
                        row[low.index(target)] += val
                if any(row):
                    data.append(row)
        rank = sy.Matrix(data).rank() if data else 0
        total = len(box(d))+len(low)
        missed = len(low)-rank
        answers.append((total, total-missed))
        print("Degree", d, "total", total, "spatial", total-missed)
    assert answers == [(41, 37), (26, 25), (119, 119), (119, 118),
                       (26, 26), (41, 41)]


if __name__ == "__main__":
    operators()
    split()
    labels()
