"""Exact formal smoothing and evaluation audit for conics on u^3=C6.

Requires python-flint. All series arithmetic is in F_13[t]/(t^precision).
This is a geometric research calculation, not a HasCertificate proof.
"""
import argparse
import json
from pathlib import Path
from flint import nmod_poly
from line_exactness import inverse, mv, rank

P = 13
PREC = 64
ZERO = (0, 0, 0)
LIN = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
QUAD = [(2, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1), (0, 0, 2)]
BASIS = [(6-i, 0, i) for i in range(7)] + [(5-i, 1, i) for i in range(6)]

def exact_seed_audit():
    """Characteristic-zero identities behind the modular formal recursion."""
    import sympy as s
    a, b, c, lam, h0, h1, h2 = s.symbols('a b c lam h0 h1 h2')
    q = s.expand((b-a)*(b-c))
    u = a*a+a*c+c*c-b*(a+c)
    G, remainder = s.div(s.expand(u**3-a**6+b**6-c**6), q, b)
    assert remainder == 0
    monomials = [a**i*b**j*c**k for i, j, k in BASIS]
    quad = [a**i*b**j*c**k for i, j, k in QUAD]
    def coeff(f):
        pol = s.Poly(s.rem(s.expand(f), q, b), a, b, c)
        return [s.factor(pol.coeff_monomial(m)) for m in monomials]
    cols = [coeff(-lam*a*a*b*c*c*l) for l in [a, b, c]]
    cols += [coeff(3*u*u*v) for v in quad]+[coeff(-G*v) for v in quad]
    J = s.Matrix.hstack(*map(s.Matrix, cols))
    tangent = s.Matrix([-6/lam, 0, -6/lam]+[1]*5+[1, -1, 1, -1, 1])
    ell = s.Matrix([[0, 0, -1, 0, 1, 0, 0]+[0]*6])
    assert J*tangent == s.zeros(13, 1)
    assert ell*J == s.zeros(1, 13)
    du = sum(quad)
    dq = a*a-a*b+a*c-b*c+c*c
    dy = -6*(a+c)/lam
    first = s.expand(3*u*u*du-lam*a*a*b*c*c*dy-dq*G)
    dG, remainder = s.div(first, q, b)
    assert remainder == 0
    second = coeff(3*u*du**2-lam*a**3*(h0*a+h1*b+h2*c)*b*dy-dq*dG)
    assert s.factor((ell*s.Matrix(second))[0]) == 6*h1
    K = s.Matrix(coeff(6*a**3*b*b*(a+c)))
    lift_det = s.factor(J[:, :12].row_join(K).det())
    assert lift_det != 0
    return {'kernel_identity': True, 'cokernel_identity': True,
            'second_order_obstruction': '6*h1',
            'lift_determinant_with_lambda_kappa_eta': str(lift_det)}

def series(x=0):
    return nmod_poly(x if isinstance(x, list) else [x], P)

def smul(x, y):
    return (x*y).truncate(PREC)

def add(*polys):
    out = {}
    for poly in polys:
        for e, v in poly.items():
            out[e] = out.get(e, series()) + v
    return {e: v for e, v in out.items() if v}

def scale(poly, value):
    return {e: smul(v, value) for e, v in poly.items() if smul(v, value)}

def mul(x, y):
    out = {}
    for e, v in x.items():
        for f, w in y.items():
            k = tuple(a+b for a, b in zip(e, f))
            out[k] = out.get(k, series()) + smul(v, w)
    return {e: v for e, v in out.items() if v}

def power(x, n):
    out = {ZERO: series(1)}
    for _ in range(n):
        out = mul(out, x)
    return out

def section(coeffs, monomials):
    return {e: v for e, v in zip(monomials, coeffs) if v}

def divide(poly, q):
    """Division by the monic b^2 conic, over the truncated series ring."""
    rest = dict(poly)
    quotient = {}
    while True:
        candidates = [e for e in rest if e[1] >= 2]
        if not candidates:
            return quotient, rest
        e = max(candidates, key=lambda e: e[1])
        v = rest[e]
        f = (e[0], e[1]-2, e[2])
        quotient[f] = quotient.get(f, series()) + v
        rest = add(rest, scale(mul({f: series(1)}, q), -v))

def vector(poly):
    assert set(poly).issubset(BASIS)
    return [poly.get(e, series()) for e in BASIS]

def model(params, jacobian=False):
    a, b, c = [{e: series(1)} for e in LIN]
    x = section(params[:3], LIN)
    y = section(params[3:6], LIN)
    u = section(params[6:11], QUAD)
    q = add({(0, 2, 0): series(1)}, section(params[11:], QUAD))
    # eta=2, eta^6=-1 mod 13; kappa=5/7=10; kappa*eta=7.
    C = add(power(a, 6), power(x, 6), scale(power(b, 6), series(-1)),
            power(y, 6), power(c, 6),
            scale(mul(mul(power(a, 3), x), mul(b, y)), series(7)),
            scale(mul(mul(power(a, 2), b), mul(y, power(c, 2))), series(7)),
            scale(mul(mul(a, x), mul(power(y, 3), c)), series(10)))
    G, remainder = divide(add(power(u, 3), scale(C, series(-1))), q)
    if not jacobian:
        return vector(remainder)
    Cx = add(scale(power(x, 5), series(6)),
             scale(mul(power(a, 3), mul(b, y)), series(7)),
             scale(mul(a, mul(power(y, 3), c)), series(10)))
    Cy = add(scale(power(y, 5), series(6)),
             scale(mul(power(a, 3), mul(x, b)), series(7)),
             scale(mul(power(a, 2), mul(b, power(c, 2))), series(7)),
             scale(mul(mul(a, x), mul(power(y, 2), c)), series(30)))
    columns = []
    for pol, monomials in [(scale(Cx, series(-1)), LIN),
                            (scale(Cy, series(-1)), LIN),
                            (scale(power(u, 2), series(3)), QUAD),
                            (scale(G, series(-1)), QUAD)]:
        columns.extend(vector(divide(mul(pol, {e: series(1)}), q)[1])
                       for e in monomials)
    return vector(remainder), [list(row) for row in zip(*columns)], q, x, y

def evaluate(poly, bvalue, cvalue):
    out = series()
    for (ae, be, ce), value in poly.items():
        out += smul(value, smul(bvalue.pow_trunc(be, PREC),
                               cvalue.pow_trunc(ce, PREC)))
    return out

def valuation(x):
    return next((i for i in range(PREC) if x[i]), PREC)

def low_determinant(matrix, degree=2):
    """Independent division-free determinant, retaining degrees <= degree."""
    n = len(matrix)
    entries = [[[int(v[d]) for d in range(degree+1)] for v in row]
               for row in matrix]
    states = {0: [1]+[0]*degree}
    for row in entries:
        updated = {}
        for mask, value in states.items():
            for j, entry in enumerate(row):
                if mask & (1 << j) or not any(entry):
                    continue
                sign = -1 if (mask >> (j+1)).bit_count() % 2 else 1
                key = mask | (1 << j)
                acc = updated.setdefault(key, [0]*(degree+1))
                for d in range(degree+1):
                    acc[d] = (acc[d]+sign*sum(value[k]*entry[d-k]
                                             for k in range(d+1))) % P
        states = updated
    return states.get((1 << n)-1, [0]*(degree+1))

def substitute(poly, values):
    out = {}
    for ex, coeff in poly.items():
        term = {ZERO: coeff}
        for x, degree in zip(values, ex):
            term = mul(term, power(x, degree))
        out = add(out, term)
    return out

def branch_discriminant(params, bv):
    """Parametrize the pointed conic, then audit its degree-12 branch form."""
    A, B, C, D, E = params[11:]
    # a=M, b=bv*M-r*L, c=2*M-L; line b-bv*a=r*(c-2*a).
    M = {(2, 0, 0): series(1), (1, 0, 0): D, ZERO: E}
    L = {(1, 0, 0): 2*bv+B+2*D, ZERO: C+smul(D, bv)+4*E}
    abc = [M, add(scale(M, bv), scale(mul({(1, 0, 0): series(1)}, L), series(-1))),
           add(scale(M, series(2)), scale(L, series(-1)))]
    a, b, c = abc
    x = substitute(section(params[:3], LIN), abc)
    y = substitute(section(params[3:6], LIN), abc)
    u = substitute(section(params[6:11], QUAD), abc)
    B6 = add(power(a, 3), mul(a, mul(y, c)), scale(mul(x, mul(b, y)), series(2)))
    disc = add(scale(power(B6, 2), series(100)), scale(power(u, 3), series(-4)))
    assert all(e[1:] == (0, 0) and e[0] <= 12 for e in disc)
    f = [disc.get((i, 0, 0), series()) for i in range(13)]
    g = [f[i+1]*(i+1) for i in range(12)]
    matrix = []
    for j in range(11):
        matrix.append([series()]*j+f+[series()]*(10-j))
    for j in range(12):
        matrix.append([series()]*j+g+[series()]*(11-j))
    return {'resultant': determinant_leading(matrix),
            'degree_12_coefficient_order': valuation(f[12])}

def determinant_leading(matrix):
    """Series elimination with explicit loss of precision under division.

    A pivot of order r loses r known coefficients. The final leading term
    is reported only when it remains inside the resulting precision.
    """
    m = [[v for v in row] for row in matrix]
    precision = PREC
    order = 0
    leading = 1
    pivots = []
    n = len(m)
    for k in range(n):
        i, j = min(((i, j) for i in range(k, n) for j in range(k, n)),
                   key=lambda ij: valuation(m[ij[0]][ij[1]]))
        v = valuation(m[i][j])
        if v >= precision:
            return {'certified': False, 'known_order_at_least': order+precision,
                    'pivots': pivots}
        if i != k:
            m[k], m[i] = m[i], m[k]
            leading = -leading
        if j != k:
            for row in m:
                row[k], row[j] = row[j], row[k]
            leading = -leading
        pivot = m[k][k]
        leading = leading*int(pivot[v]) % P
        order += v
        pivots.append(v)
        precision -= v
        unit = series([int(pivot[d+v]) for d in range(precision)])
        inv = unit.inverse_series_trunc(precision)
        for i in range(k+1, n):
            assert all(m[i][k][d] == 0 for d in range(v))
            factor = smul(series([int(m[i][k][d+v]) for d in range(precision)]), inv)
            for j in range(k+1, n):
                m[i][j] = (m[i][j]-smul(factor, m[k][j])).truncate(precision)
            m[i][k] = series()
    return {'certified': True, 'order': order, 'coefficient': leading,
            'remaining_precision': precision, 'pivots': pivots}

def run(precision, output):
    global PREC
    PREC = precision
    exact_seed = exact_seed_audit()
    seed = [0]*6 + [1, -1, 1, -1, 1] + [0, -1, 1, -1, 0]
    params = [series(x) for x in seed]
    residual, J, _, _, _ = model(params, True)
    assert not any(residual)
    J0 = [[int(x[0]) for x in row] for row in J]
    assert rank(J0, P) == 12
    # q_c^2=t fixes the smoothing scale. X1_a=t, X1_c=0.
    tangent = [1, 0, 0, 1, 0, 1] + [1]*5 + [1, -1, 1, -1, 1]
    for i, v in enumerate(tangent):
        params[i] += series([0, v])
    dep = list(range(3, 15))
    # X1_b at order n-1 first enters order n through -kappa*a^3*X1*eta*b*Y1.
    _, _, q0, _, _ = model([series(x) for x in seed], True)
    K = vector(divide({(4, 2, 0): series(-7), (3, 2, 1): series(-7)}, q0)[1])
    lift = [[row[j] for j in dep]+[int(K[i][0])] for i, row in enumerate(J0)]
    lift_inverse = inverse(lift, P)
    residual_orders = []
    for n in range(2, PREC):
        remainder = model(params)
        assert all(not r.truncate(n) for r in remainder)
        correction = mv(lift_inverse, [-int(r[n]) % P for r in remainder], P)
        for j, value in zip(dep, correction[:12]):
            params[j] += series([0]*n+[value])
        params[1] += series([0]*(n-1)+[correction[-1]])
        remainder = model(params)
        assert all(not r.truncate(n+1) for r in remainder)
        residual_orders.append(n+1)
    residual, jac, q, x, y = model(params, True)
    assert not any(residual)
    # Point on first component: a=1, b=c=2. Follow its unique root in t.
    bv, cv = series(2), series(2)
    qb = {(ae, be-1, ce): value*be for (ae, be, ce), value in q.items() if be}
    for _ in range(PREC.bit_length()+1):
        bv -= smul(evaluate(q, bv, cv), evaluate(qb, bv, cv).inverse_series_trunc(PREC))
    assert not evaluate(q, bv, cv)
    # At fixed (a,b,c), add q(point), X1(point), Y1(point) constraints.
    at = lambda ex: evaluate({ex: series(1)}, bv, cv)
    qrow = [series()]*11 + [at(e) for e in QUAD]
    xrow = [at(e) for e in LIN] + [series()]*13
    yrow = [series()]*3 + [at(e) for e in LIN] + [series()]*10
    determinant = determinant_leading(jac+[qrow, xrow, yrow])
    independent = low_determinant(jac+[qrow, xrow, yrow])
    assert independent == [0, 0, 12]
    # Perturb each parameter by t^ceil(PREC/2): quadratic errors vanish.
    shift = (PREC+1)//2
    for j in range(16):
        perturbed = list(params)
        perturbed[j] += series([0]*shift+[1])
        differences = model(perturbed)
        for i in range(13):
            assert differences[i] == smul(jac[i][j], series([0]*shift+[1]))
    branch = branch_discriminant(params, bv)
    # Conic matrix determinant: use 2q to avoid halves.
    A, B, C, D, E = params[11:]
    conic_det = determinant_leading([[2*A, B, C], [B, series(2), D], [C, D, 2*E]])
    report = {'prime': P, 'precision': PREC,
              'characteristic_zero_seed_audit': exact_seed,
              'seed_incidence_rank': 12, 'second_order_lift_rank': rank(lift, P),
              'second_order_obstruction': '6*h1 for X1=t*(h0*a+h1*b+h2*c)',
              'all_incidence_coefficients_zero': True,
              'conic_determinant': conic_det,
              'pointed_evaluation_determinant': determinant,
              'independent_determinant_coefficients_through_degree_2': independent,
              'all_16_jacobian_columns_perturbation_checked': True,
              'lift_branch_audit': branch,
              'parameters': [[int(v[i]) for i in range(PREC)] for v in params],
              'point_b': [int(bv[i]) for i in range(PREC)],
              'parameter_order': ['X1_a', 'X1_b', 'X1_c', 'Y1_a', 'Y1_b', 'Y1_c',
                                  'u_a2', 'u_ab', 'u_ac', 'u_bc', 'u_c2',
                                  'q_a2', 'q_ab', 'q_ac', 'q_bc', 'q_c2'],
              'scope': 'Exact finite-field formal conic computation; no target primitive or Lean certificate.'}
    if output:
        Path(output).write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({k: v for k, v in report.items() if k not in ('parameters', 'point_b')}, indent=2))

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--precision', type=int, default=64)
    parser.add_argument('--output')
    args = parser.parse_args()
    run(args.precision, args.output)
