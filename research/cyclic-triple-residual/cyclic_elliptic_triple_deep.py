"""Exact checks for cyclic-elliptic-triple-deep.md. Keep assertions enabled."""
import os
from pathlib import Path
import subprocess
import tempfile

import sympy as sp
from sympy.polys.rings import ring

from cyclic_elliptic_triple_infinity import original, A, B, C, e, j, k, q, u, v
from cyclic_elliptic_triple_branched import minimum_order, top, next_coefficients


def weights():
    F = original()  # twice Psi
    H = sp.cancel((F-F.subs(q, 0))/q)
    lead = (v**2*(u**3+3*(u+e*A)**3)+q**3*(v*u-q*B)
            + e*v*u*q**2*B-15*e**3*q*B**4-21*e**4*B**5)
    diff = H-2*lead
    # Vertices of 2p <= w <= min(4/9+p,(1-p)/2), plus p=1/7.
    # Include the extra precision on each of the two upper edges.
    for i, z, extra, den in [(0, 0, 0, 1), (0, 4, 1, 9), (1, 13, 0, 27),
                              (1, 2, 0, 5), (1, 3, 3, 7)]:
        p, w, n = [sp.Rational(t, den) for t in (i, z, extra)]
        h = 4*w+p
        wt = {u: h, q: 3*w, A: h-1, B: 3*p, C: 3, e: 1, v: 0, j: 0, k: 0}
        assert minimum_order(diff, wt) >= 3*h
        value = minimum_order(diff.subs({j: 2, k: 3}), wt)
        assert value > 3*h+n if w else value == 0
        assert 5*h-3*w >= 3*h+n and 7 > 3*h+n
        assert 4+12*p+3*w >= 3*h  # the linear Q term
        alpha = w-2*p
        for bound in (4+15*p+1+2*alpha, 4+15*p+5*alpha,
                      4+1+2*w, 4+5*w, 5+2*w):
            # Use just the leading order on the polygon and the B edge.
            if den != 7:
                assert bound > 3*h+n
        if 2*w+p == 1:
            # On the A edge the degree-two coefficient of the global
            # quotient needs the extra vanishing proved in the note.
            assert 5+2*w == 3*h+2*p
            assert min(4+15*p+1+2*alpha, 4+15*p+5*alpha) > 3*h+2*p
            assert 4+5*w > 3*h+2*p
            assert 5+3*w > 3*h+3*min(alpha, p)
    print("Original divisible terms and weights on both edges verified.")


def eliminate(P, Z, xs):
    R = P.ring
    for degree, x in zip(range(11, 7, -1), xs):
        row = P.coeff_wrt(Z, degree)
        assert row.degree(x) == 1 and row.diff(x) in (R.one, -R.one, R(2), -R(2))
        P = P.compose(x, x-row.exquo(row.diff(x)))
        assert not P.coeff_wrt(Z, degree)
    return P


def unit(exe, eqs, xs):
    # Polynomial rows are exported with a checked ordered variable list.
    assert len(set(xs)) == len(xs)
    lines = [f"{len(xs)} {len(eqs)}"]
    for row in eqs:
        assert row
        lines.append(str(len(row)))
        for m, c in row.terms():
            exps = [m[row.ring.gens.index(x)] for x in xs]
            assert sum(m) == sum(exps)
            lines.append(" ".join(map(str, [int(c) % 5]+exps)))
    answer = subprocess.run([exe], input="\n".join(lines)+"\n", text=True,
                            capture_output=True, check=True)
    assert answer.stdout == "1\n"


def transition():
    R, Z, r, d, b, g, h, w, a, l, J, x = ring("Z,r,d,b,g,h,w,a,l,J,x", sp.GF(5))
    Q = Z**3+r*Z**2+d*Z+b
    U, L = Z**4+g*Z**2+h*Z+w, J*Z**2+a*Z+l
    phi = U**3+3*(U+L)**3
    P = phi+(U-(Z+x)*Q)*Q**3
    assert P.coeff_wrt(Z, 12) == -1-r-x and P.degree(Z) == 12
    P = eliminate(P.compose(x, -1-r), Z, [g, h, w, b])
    rows = [P.coeff_wrt(Z, i) for i in range(7, 0, -1)]
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"unit"
        subprocess.run([os.getenv("CXX", "c++"), "-O3", "-std=c++17",
                        Path(__file__).with_suffix(".cpp"), "-o", exe], check=True)
        unit(exe, rows[:-1]+[J*x-1], [r, d, a, l, J, x])
        for var in [r, d, a, l]:
            unit(exe, [p.compose(J, R.zero) for p in rows]+[var*x-1],
                 [r, d, a, l, x])
    assert (phi+(U-(Z-1)*Q)*Q**3).compose(
        {z: R.zero for z in (r, d, b, g, h, w, a, l, J)}) == R.zero
    print("Five unit ideals at the transition verified.")

    # Quadratic correction normalized to one. Omit the row in degree
    # three so this applies even when the two upper edges coincide.
    P = eliminate((phi+Q**4-x*Q).compose(J, R.one), Z, [r, g, h, w])
    polynomials = [P.coeff_wrt(Z, i).as_expr() for i in (7, 6, 5, 4, 2)]
    G = sp.groebner(polynomials, *[z.as_expr() for z in (a, l, b, d)],
                    order="grevlex", modulus=5)
    assert set(G) == {z.as_expr() for z in (d**2, a, d+l+2, b)}
    assert P.compose({a: R.zero, d: R.zero, b: R.zero, l: R(3)}) == 3-x*Z**3
    print("Quadratic endpoint and vanishing of the Q coefficient verified.")


def last_rows():
    # Formal grading for each input to the implicit equations. The
    # parameter f has strictly higher order than its nominal grade.
    R, Z, X, m, r, g, h, w, a, b, l, d, t, P, y, f, H, K, N = ring(
        "Z,X,m,r,g,h,w,a,b,l,d,t,P,y,f,H,K,N", sp.GF(5))
    Q = Z**3+X*d*Z+b
    U = Z**4+r*Z**3+g*Z**2+h*Z+w+X**2*y*Z**5
    L = Z**2+a*Z+l+X**3*K*Z**3
    phi = U**3+3*(U+L)**3
    G = ((1+2*X**3*H*Z)*phi + m*Q**4 + X*t*(U-Z*Q)*Q**3
         + X*f*Z*Q**4 - X**2*P*U*Q**2 + X**3*P*t*U*Z*Q**2
         + X**3*N*Z**2*Q**4)
    xs = [m, r, g, h, w, a, b, l]
    sol = dict(zip(xs, map(R, (1, 0, 3, 0, 1, 0, 0, 3))))
    idx = range(12, 4, -1)
    deriv = [G.diff(x).compose(sol).compose(X, R.zero) for x in xs]
    jac = sp.Matrix([[int(p.coeff_wrt(Z, i).as_expr()) for p in deriv] for i in idx])
    assert jac.det() % 5
    inv = jac.inv_mod(5).tolist()

    def coeff(n):
        # Do not truncate terms with unspecialized unit coefficients.
        return G.compose(sol).coeff_wrt(X, n)

    assert coeff(0) == R(3)
    for grade in range(1, 4):
        first = coeff(grade)
        for x, row in zip(xs, inv):
            sol[x] -= X**grade*sum(first.coeff_wrt(Z, i)*int(c)
                                   for i, c in zip(idx, row))
        A0 = coeff(grade)
        assert all(not A0.coeff_wrt(Z, i) for i in idx)
        c4, c3, c2 = [A0.coeff_wrt(Z, i) for i in (4, 3, 2)]
        if grade == 1:
            assert not (c4 or c3 or c2)
            assert sol[m] == R.one
        if grade == 2:
            assert c4 == -2*d**2+t**2 and not c3
            assert c2 == 2*d**2+t**2+2*P
        if grade == 3:
            c3 = c3.compose(f, R.zero)
            assert c3 == 4*P*t-2*d**2*t-t**3
            assert c3.compose(P, -t**2) % (2*d**2-t**2) == -t**3
    print("The last cubic coefficient is minus the cube of a unit.")


if __name__ == "__main__":
    weights()
    transition()
    top()
    next_coefficients()
    last_rows()
