"""A record-based check for nodes on the characteristic-five line surface.

Uses SymPy, PyYAML and python-flint. Prepared with OpenAI Codex assistance.
"""
from itertools import product
from math import comb

from flint import nmod_mat
import sympy as sp

from cyclic_prym_contact_pair import labels
from cyclic_prym_line_trace import arc, coefficients


def compositions(d, n=4):
    if n == 1:
        yield (d,)
        return
    for j in range(d+1):
        for rest in compositions(d-j, n-1):
            yield (j,)+rest


def seed():
    a, b, tangent = arc()
    A = tuple(int(x[0]) for x in a)
    B = tuple(int(x[0]) for x in b)
    A = A[:2]+(1,A[2],0,A[3])
    B = B[:2]+(0,B[2],1,B[3])
    assert A == (0,2,1,1,0,2) and B == (3,3,0,4,1,0)
    db = [tuple(int(x[0]) for x in col[4:8]) for col in tangent]
    db = [r[:2]+(0,r[2],0,r[3]) for r in db]
    assert db == [(1,1,0,1,0,1), (0,3,0,4,0,0)]
    u, v, _, x, y, w = B
    assert (u**3+u*y*w+v*x*y) % 5 == 4
    M = nmod_mat([A,B,(0,0,1,0,0,0)], 5)
    N = nmod_mat([B]+db, 5)
    assert M.rank() == N.rank() == 3 and (M*N.transpose()).rank() == 0
    s = sp.Symbol("s")
    D = sum(int(z[0])*s**j for j,z in enumerate(coefficients(a,b,tangent)))
    assert D == 1+4*s+s**2
    # A possible moving point on a rotated line in a plane of directions
    # with zero Grassmannian differential must be a simple root of D.
    assert sp.discriminant(D,s) % 5 == 2
    dA = tuple(int(z[0]) for z in tangent[0][:4])
    dB = tuple(int(z[0]) for z in tangent[0][4:8])
    dA = dA[:2]+(0,dA[2],0,dA[3])
    dB = dB[:2]+(0,dB[2],0,dB[3])
    P = [b+s*a for a,b in zip(dA,dB)]
    assert all(sum(x*y for x,y in zip(q,A)) % 5 == 0 for q in [dA,dB])
    length = sp.Poly(sum(x**6 for x in P),s,modulus=5)
    assert length.rem(sp.Poly(D,s,modulus=5)).as_expr() == -1
    print("focal discriminant 2, first velocity norm 4 on both roots")
    trace = sp.expand((u+s*A[0])**3*(x+s*A[3])**3*D).coeff(s, 4)
    assert trace % 5 == 2
    print("endpoint rank 3, annihilator rank 3, L_*(B) = 4, source trace 2")
    return A, B


def equations(A, B):
    # Generate divided coefficients directly by binomial convolution.
    terms = labels()
    v, t, x, w = coords = sp.symbols("v t x w")
    C = (-(B[1]*v+B[3]*x+B[5]*w)*pow(B[0], -1, 5), v, t, x, 0, w)

    def reduce(f):
        return sp.Poly(f, *coords, modulus=5)

    def H(P,Q):
        return sum(p**5*q for p,q in zip(P,Q))

    def divided(P,j):
        u = (comb(6,j)//5)*sum(p**(6-j)*b**j for p,b in zip(P,B))
        for m in terms:
            for ex in product(*(range(k+1) for k in m)):
                if sum(ex) == j:
                    u += 3*sp.prod(comb(k,h)*a**(k-h)*b**h
                                   for a,b,k,h in zip(P,B,m,ex))
        return reduce(u).as_expr()

    assert not reduce(H(B,C)) and not reduce(H(C,B))
    assert [divided(A,j) for j in range(2,5)] == [1,0,0]
    eq = [reduce(f) for f in (H(C,C), divided(C,3), divided(C,4),
                          H(C,A)-H(A,C)*divided(C,2))]
    assert [f.total_degree() for f in eq] == [6,3,2,5]
    assert all(f.is_homogeneous and not f.eval(dict(zip(coords,(2,1,1,2)))) for f in eq)
    return eq


def macaulay(eq,d):
    cols = {e:i for i,e in enumerate(compositions(d))}
    rows = []
    for f in eq:
        for m in compositions(d-f.total_degree()):
            row = [0]*len(cols)
            for e,k in f.terms():
                row[cols[tuple(a+b for a,b in zip(m,e))]] = int(k) % 5
            rows.append(row)
    N = nmod_mat(rows,5)
    sizes = (N.nrows(), N.ncols(), N.rank())
    print("degree", d, "rows, columns, rank", sizes)
    return sizes


def chain():
    # Binary change C = a R + b B on the middle line, T(R) = z.
    # Q = e U^2 + h UV/2 on R,B. Transform using det^2.
    a,b,z,e,h = sp.symbols("a b z e h")
    U,V = sp.symbols("U V")
    Q = e*U**2 + h*U*V/2
    transformed = a**2*Q.xreplace({V:b*U+V, U:a*U})
    assert sp.expand(transformed-(a**4*e+a**3*b*h/2)*U**2-a**3*h*U*V/2) == 0
    g = sp.gcd(sp.Poly(z**3-1,z,modulus=5),sp.Poly(z**5-z,z,modulus=5))
    assert g.as_expr() == z-1
    # For arbitrary integer cover multiplicities of the rotated line.
    for k in range(5):
        f = sp.Poly(z**2+z+1,z,modulus=5)
        assert sp.gcd(f,sp.Poly(z**5-1-k*(z-1),z,modulus=5)).degree() == 0
    print("middle shift and five possible cover multiplicities checked")


if __name__ == "__main__":
    eq = equations(*seed())
    assert macaulay(eq,10) == (376,286,277)
    assert macaulay(eq,11) == (525,364,360)
    assert macaulay(eq,12) == (710,455,454)
    chain()
