"""Check the worked certificates of the tutorial with exact polynomial arithmetic.

For a candidate (F, q, A, D, N) we form the cleared defect

    E = A*D^2 - q*D*sum_i N_i dF/dZ_i + F*(D*sum_i dN_i/dZ_i - sum_i N_i dD/dZ_i)

and check that F^(q+1) divides E, i.e. that A - q*dF(v) + F*div(v) has no pole
along F for the rational vector field v = N/D.  This is exactly the condition
in formal/lean/HodgeComputer/Verify.lean.

usage: python3 check_certificates.py        (needs: pip install sympy)
"""
import sympy as sp

X0, X1, X2, Y0, Y1, Y2 = Z = sp.symbols('X0 X1 X2 Y0 Y1 Y2')


def defect(F, A, q, D, N):
    dF = sum(Ni * sp.diff(F, z) for Ni, z in zip(N, Z))
    div = sum(sp.diff(Ni, z) for Ni, z in zip(N, Z))
    dD = sum(Ni * sp.diff(D, z) for Ni, z in zip(N, Z))
    return sp.expand(A * D**2 - q * D * dF + F * (D * div - dD))


def report(name, F, A, q, D, N):
    E = defect(F, A, q, D, N)
    quotient, remainder = sp.div(E, sp.expand(F**(q + 1)), *Z)
    degrees = {sp.Poly(n, *Z).total_degree() for n in N if n != 0}
    print(f'{name}:')
    print(f'  deg A = {sp.Poly(A, *Z).total_degree()} (should be 6q = {6*q}), '
          f'deg D = {sp.Poly(D, *Z).total_degree()}, numerator degrees {degrees} '
          f'(should be deg D + 6q - 5)')
    print(f'  defect is zero (strict certificate): {E == 0}')
    print(f'  F^{q+1} divides the defect: {remainder == 0}\n')


fermat = sum(z**6 for z in Z)

# Example 1 (q = 1, a "trivial" target): A = X0^5*Y0 lies in the Jacobian ideal,
# A = (Y0/6) * dF/dX0, so the polynomial field v = (Y0/6, 0, ..., 0) works with D = 1.
report('Example 1: Fermat, q=1, A = X0^5 Y0, D = 1',
       fermat, X0**5 * Y0, 1, sp.Integer(1),
       [Y0 / 6, 0, 0, 0, 0, 0])

# Example 2 (q = 2, a genuine class): A = X0^3 X1^3 X2^3 Y0 Y1 Y2, supported on
# D = X0^6 + X1^6 + X2^6.  The field is v = A*(F*eps_X - D*eps_Y)/(12*D^2), where
# eps_X, eps_Y are the Euler fields of the X- and Y-blocks (book, Chapter 1).
DX = X0**6 + X1**6 + X2**6
A2 = X0**3 * X1**3 * X2**3 * Y0 * Y1 * Y2
N2 = [A2 * fermat * x / 12 for x in (X0, X1, X2)] + [-A2 * DX * y / 12 for y in (Y0, Y1, Y2)]
report('Example 2: Fermat, q=2, A = X0^3 X1^3 X2^3 Y0 Y1 Y2, denominator D^2',
       fermat, A2, 2, DX**2, N2)

# Example 3 (a non-certificate, for contrast): the same target with denominator D
# alone and the only numerator allowed by symmetry, N_i = A*Z_i/12 for the X block.
N3 = [A2 * x / 12 for x in (X0, X1, X2)] + [0, 0, 0]
report('Example 3: same target, denominator D (fails)', fermat, A2, 2, DX, N3)
