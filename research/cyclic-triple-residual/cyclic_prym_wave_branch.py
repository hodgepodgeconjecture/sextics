"""The cover over Q(-3,t) = 0 and a tangency test.

Python 3.10+, SymPy and python-flint. Prepared with OpenAI Codex assistance.
"""
import sympy as s
from flint import nmod_mat, nmod_mpoly_ctx, nmod_poly


def forms(S, x, V, y, k, e):
    d = -3*S**2-k*x*y
    n = x**6+y**6
    L = -2*S**3
    M = L+k*x*y*V
    U = L+(k-2)*x*y*V
    B = d*U-k*y**4*V
    F = M**2-4*(V**6+n)
    C = d*F-k**2*y**6*V**2
    E = d*U**2-2*k*y**4*V*U+(y**2-e*d)*F+e*k**2*y**6*V**2
    J = (B**2-d*C)*S**6
    H = B*M-C
    X = 2*S**3*H+4*B*(n-2*V**6)
    D = (-J+2*S**3*B*H-4*B**2*V**6)**2-16*B**2*n*(J-4*B**2*V**6)
    return C, E, X, D


def identities():
    # Polynomial identities with the cubic and linear forms kept independent.
    B, C, d, T, L, n, V, r = s.symbols("B C d T L n V r")
    W = T*(1-r)+L*r
    G = B**2*(W**2+(C/d+4*(n+V)-L**2)*r**2-4*(V+n*r**3))
    G -= C/d*(d*T*(1-r)+B*r)**2
    J = (B**2-d*C)*T**2
    H = B*L-C
    M = J*(1-r)+2*T*B*H*r+4*B**2*(n*r**2-V*(r+1))
    assert s.cancel(G-(1-r)*M) == 0
    X = 2*T*H+4*B*(n-2*V)
    D = (-J+2*T*B*H-4*B**2*V)**2-16*B**2*n*(J-4*B**2*V)
    assert (M.subs(r, 1)-B*X).expand() == 0
    assert (s.discriminant(M, r)-D).expand() == 0
    F, y, e, k, U, u = s.symbols("F y e k U u")
    E = d*U**2-2*k*y**4*u*U+(y**2-e*d)*F+e*k**2*y**6*u**2
    assert (d*E-(d*U-k*y**4*u)**2+(e*d-y**2)*(d*F-k**2*y**6*u**2)).expand() == 0
    print("Cubic factor, two discriminant factors and twist cancellation OK")


def plane():
    prime = 1009
    k = 5*pow(7, -1, prime) % prime
    e = (1-4*pow(k*k, -1, prime)) % prime
    context = nmod_mpoly_ctx.get(("S", "x", "V", "y"), prime)
    S, x, V, y = context.gens()
    C, E, X, D = forms(S, x, V, y, k, e)
    assert [int(f.total_degree()) for f in (C, E, X, D)] == [8, 8, 11, 32]
    z = nmod_poly([0, 1], prime)
    line = forms(z, 3*z+1, z+6, z+2*(3*z+1)+3*(z+6), k, e)
    h = line[0]*line[1]*line[2]*line[3]
    assert h.degree() == 59 and h.gcd(h.derivative()) == 1

    def mons(n):
        return [(i, j) for i in range(n+1) for j in range(n+1-i)]

    H = {ij: i for i, ij in enumerate(mons(49))}
    rows = []
    for j in range(4):
        g = D.derivative(j)
        f = sum(int(val)*S**a*x**b*V**c*(S+2*x+3*V)**d
                for (a, b, c, d), val in g.to_dict().items())
        terms = [(a, b, int(val)) for (a, b, _, _), val in f.to_dict().items()]
        for u, w in mons(18):
            row = [0]*len(H)
            for a, b, val in terms:
                row[H[u+a, w+b]] = val
            rows.append(row)
    M = nmod_mat(rows, prime)
    assert (M.nrows(), M.ncols(), M.rank()) == (760, 1275, 760)
    print("Squarefree line degree 59 and gradient rank 760 on the plane OK")


if __name__ == "__main__":
    identities()
    plane()
