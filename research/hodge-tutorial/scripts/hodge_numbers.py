"""Primitive Hodge numbers of a smooth degree-d hypersurface in P^n, by Griffiths' theorem.

Griffiths: h^{n-1-q, q}_prim = dim of the degree (q+1)*d - n - 1 piece of the Jacobian
ring S/J(F).  For a smooth hypersurface this Hilbert function does not depend on F, so we
may use the Fermat polynomial sum Z_i^d, whose Jacobian ideal (Z_0^{d-1}, ..., Z_n^{d-1})
has the monomial basis "all exponents <= d-2".

usage: python3 hodge_numbers.py              # curves, K3 surfaces, and the sextic fourfold
       python3 hodge_numbers.py <n> <d>      # any smooth hypersurface of degree d in P^n
"""
import itertools
import sys


def basis(nvars, d, deg):
    """Monomial basis of the Fermat Jacobian ring in a given degree."""
    return [e for e in itertools.product(range(d - 1), repeat=nvars) if sum(e) == deg]


def hodge(n, d):
    dim = n - 1
    return {(dim - q, q): len(basis(n + 1, d, (q + 1) * d - n - 1)) for q in range(dim + 1)}


if len(sys.argv) == 3:
    n, d = map(int, sys.argv[1:])
    print(f'smooth degree-{d} hypersurface in P^{n}:', hodge(n, d))
    sys.exit()

for d in (3, 4, 5):
    h = hodge(2, d)
    print(f'plane curve of degree {d}: h^(1,0) = {h[(1, 0)]}  (genus formula (d-1)(d-2)/2 = {(d-1)*(d-2)//2})')
print('quartic K3 surface in P^3:', hodge(3, 4), ' (h^(1,1) = 19 primitive + 1 hyperplane class = 20)')

print('\nsextic fourfold in P^5 and its tau-invariant part (tau: Y -> -Y, numerators A odd in Y):')
print('  (p,q)   h^(p,q)_prim   tau-invariant')
for q in range(5):
    monomials = basis(6, 6, 6 * q)
    odd = [e for e in monomials if (e[3] + e[4] + e[5]) % 2 == 1]
    print(f'  ({4 - q},{q})   {len(monomials):6d}        {len(odd):6d}')
total = sum(len(basis(6, 6, 6 * q)) for q in range(5))
print(f'  b_4 = {total + 1} (primitive part plus the hyperplane class h^2)')
