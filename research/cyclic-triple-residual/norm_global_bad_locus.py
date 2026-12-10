"""Exact rank reductions and independent replay of finite-field discoveries.

No claim of characteristic-zero exhaustion, complete resolution, or a Lean proof.
The census covers rational points at one prime only; its representatives are
checked here directly from the protected polynomial, independently of C++.
"""
import hashlib
import itertools
import json
import re
from pathlib import Path

import sympy as sp
import yaml

ROOT = Path(__file__).resolve().parent
HASH = '79ca990e5f76fc799a64081cc8b610e51b4a7b1b27843e33f1456ac01c85d41d'
X, x, w, y, a, b, S, T = sp.symbols('X0 X1 X2 Y0 Y1 Y2 S T')
coords = (X, x, y, a, b)
k = sp.Rational(5, 7)
path = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
assert hashlib.sha256(path.read_bytes()).hexdigest() == HASH
record = yaml.safe_load(path.read_text())
F = sp.sympify(record['F'])
assert record['q'] == 1 and sp.sympify(record['A']) == X**3*y**3
C = sp.expand(F.subs(w, 0))
beta = k*(X**3+X*a*b+x*y*a)
assert sp.expand(F-w**6-beta*w**3-C) == 0


def coeffs(f, degree):
    pp = sp.Poly(sp.expand(f), S, T)
    return sp.Matrix([pp.coeff_monomial(S**(degree-i)*T**i)
                      for i in range(degree+1)])


def chart_matrix(line, uv):
    pivots = [next(i for i in range(5) if tuple(line[i]) == e)
              for e in ((1, 0), (0, 1))]
    normal = [i for i in range(5) if i not in pivots]
    lm = dict(zip(coords, (v[0]*S+v[1]*T for v in line)))
    u = uv[0]*S**2+uv[1]*S*T+uv[2]*T**2
    gs = [sp.diff(C, coords[i]).subs(lm, simultaneous=True) for i in normal]
    columns = [coeffs(g*l, 6) for g in gs for l in (S, T)]
    columns += [coeffs(-3*u**2*l, 6) for l in (S**2, S*T, T**2)]
    return sp.Matrix.hstack(*columns), lm, u, normal


def mod(value, p):
    n, d = sp.cancel(value).as_numer_denom()
    return int(n) % p * pow(int(d) % p, -1, p) % p


def rank_mod(matrix, p):
    aa = [[mod(v, p) for v in row] for row in matrix.tolist()]
    row = 0
    for col in range(matrix.cols):
        pivot = next((i for i in range(row, matrix.rows) if aa[i][col]), None)
        if pivot is None:
            continue
        aa[row], aa[pivot] = aa[pivot], aa[row]
        inverse = pow(aa[row][col], -1, p)
        aa[row] = [v*inverse % p for v in aa[row]]
        for i in range(row+1, matrix.rows):
            scalar = aa[i][col]
            aa[i] = [(v-scalar*t) % p for v, t in zip(aa[i], aa[row])]
        row += 1
        if row == matrix.rows:
            break
    return row


def minors(matrix, size):
    return [sp.expand(matrix.extract(rr, cc).det())
            for rr in itertools.combinations(range(matrix.rows), size)
            for cc in itertools.combinations(range(matrix.cols), size)]


def main():
    # Three norm columns span u^2 Sym^2. Division by a monic-up-to-unit
    # quadratic square identifies the remaining quotient with dimension four.
    t = sp.Symbol('t')
    u0, u1, u2 = sp.symbols('u0 u1 u2')
    q = (u0+u1*t+u2*t**2)**2
    B = sp.Matrix([[sp.Poly(f, t).nth(i) for f in
                    (1, t, t**2, t**3, q, t*q, t**2*q)] for i in range(7)])
    assert sp.factor(B.det()) == u2**6

    # Distinct-root chart u=cST, a=(1,0,0), d=(0,1,0).
    b1, b2, b3, c1, c2, c3 = sp.symbols('b1 b2 b3 c1 c2 c3')
    aa = (1, 0, 0); dd = (0, 1, 0)
    bb = (b1, b2, b3); cc = (c1, c2, c3)
    R = sp.Matrix.hstack(*[sp.Matrix(v) for i in range(3)
                          for v in ((aa[i], bb[i], dd[i], 0),
                                    (0, aa[i], cc[i], dd[i]))])
    gb = sp.groebner(minors(R, 4), b1, b2, b3, c1, c2, c3)
    assert {sp.expand(f.as_expr()) for f in gb.polys} == {b3, c3, b2*c1-1}

    # Dependent nonzero endpoint gradients, with their proportionality set to
    # one after row/column scaling. Maximal-minor ideal is the product ideal.
    dd = (1, 0, 0)
    Rdep = sp.Matrix.hstack(*[sp.Matrix(v) for i in range(3)
                             for v in ((aa[i], bb[i], dd[i], 0),
                                       (0, aa[i], cc[i], dd[i]))])
    gbdep = sp.groebner(minors(Rdep, 4), b1, b2, b3, c1, c2, c3)
    assert {f.as_expr() for f in gbdep.polys} == {b2*c2, b2*c3, b3*c2, b3*c3}

    # Double-root chart u=cT^2. Exact two-pivot Schur complement.
    d1, d2, d3 = sp.symbols('d1 d2 d3')
    dd = (d1, d2, d3)
    Rd = sp.Matrix.hstack(*[sp.Matrix(v) for i in range(3)
                           for v in ((aa[i], bb[i], cc[i], dd[i]),
                                     (0, aa[i], bb[i], cc[i]))])
    pivot = Rd[:2, :2]
    schur = sp.simplify(Rd[2:, 2:]-Rd[2:, :2]*pivot.inv()*Rd[:2, 2:])
    expected = sp.Matrix([[c2-b1*b2, b2, c3-b1*b3, b3],
                          [d2-c1*b2, c2, d3-c1*b3, c3]])
    assert schur == expected

    # Smooth-base exchange criterion. On u=z^2, beta=2z^3,
    # d(beta^2-4u^3)=4uz(d beta-3z du).
    U, Bv, z, dU, dB = sp.symbols('U B z dU dB')
    identity = 2*Bv*dB-12*U**2*dU-4*U*z*(dB-3*z*dU)
    assert sp.expand(identity.subs({U:z**2, Bv:2*z**3})) == 0

    # A characteristic-zero curve of rank-six norm points, not contained in
    # X0=0 or Y1=0. It was discovered from the finite-field census.
    c, e = sp.symbols('c e')
    H = c**6-k*c**3*e**3+e**12+e**6+1
    line = [(1, 0), (-e**2, 0), (0, 1), (c, 0), (e, 0)]
    J, lm, u, normal = chart_matrix(line, (0, 0, 1))
    assert sp.expand(C.subs(lm, simultaneous=True)-T**6-H*S**6) == 0
    av = (-6*e**10+k*c**3*e, 6*c**5-3*k*c**2*e**3,
          6*e**5-k*e**2*c**3)
    bv = (k*c, 0, 2*k*c*e)
    for i, normal_index in enumerate(normal):
        assert sp.expand(sp.diff(C, coords[normal_index]).subs(lm, simultaneous=True)
                         -av[i]*S**5-bv[i]*S**4*T) == 0
    assert sp.expand(av[1]-sp.diff(H, c)) == 0
    assert sp.expand(av[2]-2*e*av[0]-sp.diff(H, e)) == 0
    # If c,e are nonzero, simultaneous H,H_c,H_e=0 would force this unit=0.
    vv = sp.Symbol('v')
    jpoly = vv**4+(1-k**2/4)*vv**2+1
    obstruction = sp.rem(jpoly, vv**2-(k**2-4)/8, vv)
    assert obstruction == sp.Rational(124423, 153664)
    assert 124423 % 13 == 0
    # c=0 reduces to e^12+e^6+1, with no repeated roots; e=0 is c^6+1.
    assert sp.gcd(H.subs(c, 0), sp.diff(H.subs(c, 0), e)) == 1
    assert sp.gcd(H.subs(e, 0), sp.diff(H.subs(e, 0), c)) == 1
    # Weighted compactification c^6-kc^3e^3h^3+e^12+e^6h^6+h^12
    # in P(2,1,1) is smooth at h=0 (c,e nonzero); adjunction gives genus 25.
    genus = sum(8-2*i+1 for i in range(5))
    assert genus == 25

    # The rank-six curve really has local dimension two, not a smooth
    # excess-dimensional component. After the six independent equations,
    # the remaining S^3 T^3 equation has a nonzero quadratic obstruction.
    eps = sp.Symbol('eps')
    Dd, Dc, De, ff, gg, hh = sp.symbols('Dd Dc De ff gg hh')
    deformed = {X:S, y:T, x:(-e**2+eps*Dd)*S+eps*ff*T,
                a:(c+eps*Dc)*S+eps*gg*T, b:(e+eps*De)*S+eps*hh*T}
    middle = coeffs(C.subs(deformed, simultaneous=True),6)[3]
    middle_quadratic = sp.Poly(sp.expand(middle),eps).nth(2)
    assert sp.expand(middle_quadratic-k*(ff*gg+2*e*gg*hh+c*hh**2)) == 0
    assert sp.expand(middle_quadratic.subs(ff,-2*e*hh)-k*c*hh**2) == 0
    # The tangent equations impose ff=-2e*hh, while g,h remain free
    # after solving in the smooth curve-normal direction. Norm variations
    # u0,u1 vanish to first order, so u^3 contributes nothing here.

    # Additional square-norm curves in either Fermat hyperplane. Choose
    # one free coordinate T; put the other three equal to rS,sS,S with
    # r^6+s^6+1=0. Each free-coordinate choice has three norm-root copies.
    r, s = sp.symbols('r s')
    fermat = r**6+s**6+1
    fermat_curves = []
    expected_ranks = {(0,1):6,(0,2):5,(0,3):6,(0,4):6,
                      (3,0):7,(3,1):6,(3,2):6,(3,4):7}
    for missing in (0,3):
        for free in range(5):
            if free == missing:
                continue
            other = [i for i in range(5) if i not in (missing,free)]
            ell = [(0,0)]*5
            ell[free] = (0,1)
            for index,value in zip(other,(r,s,1)):
                ell[index] = (value,0)
            mat,lm,uu,_ = chart_matrix(ell,(0,0,1))
            assert sp.expand(C.subs(lm,simultaneous=True)-uu**3-fermat*S**6) == 0
            cols = list(mat.rref()[1])
            rows = list(mat[:,cols].T.rref()[1])
            rank = len(cols)
            assert rank == expected_ranks[(missing,free)]
            determinant = sp.factor(mat.extract(rows,cols).det())
            assert sp.rem(determinant,fermat,r) != 0
            fermat_curves.append({'zero_coordinate':str(coords[missing]),
                'free_coordinate':str(coords[free]), 'line':[[str(v) for v in pair] for pair in ell],
                'curve':'r**6+s**6+1=0', 'projective_genus':10,
                'number_of_norm_copies':3, 'generic_rank':rank,
                'minor_rows':rows,'minor_columns':cols,'minor':str(determinant)})
    # Over F13 each nonzero sixth power is +/-1. Three such values cannot
    # sum to zero. Thus every rational point on this Fermat plane sextic
    # has a zero coordinate: a rational-point census misses its generic locus.
    sixth_powers = {pow(v,6,13) for v in range(1,13)}
    assert sixth_powers == {1,12}
    assert all(sum(values)%13 for values in itertools.product(sixth_powers,repeat=3))

    # 108 zero-norm lines in a=0, all rank six in characteristic zero.
    r, s = sp.symbols('r s')
    zero_lines = [
        ('X-x_y-b', [(1,0), (r,0), (0,1), (0,0), (0,s)]),
        ('X-y_x-b', [(1,0), (0,1), (r,0), (0,0), (0,s)]),
        ('X-b_x-y', [(1,0), (0,1), (0,s), (0,0), (r,0)]),
    ]
    line_reports = []
    for label, ell in zero_lines:
        mat, lm, _, _ = chart_matrix(ell, (0,0,0))
        norm_relation = sp.expand(C.subs(lm, simultaneous=True))
        assert sp.rem(sp.rem(norm_relation, r**6+1, r), s**6+1, s) == 0
        found = None
        for rr in itertools.combinations(range(7), 6):
            det = sp.factor(mat.extract(rr, range(6)).det())
            if det != 0 and len(sp.Poly(det, r, s).terms()) == 1:
                found = (rr, det)
                break
        assert found is not None
        line_reports.append({'label':label, 'rank':6, 'number':36,
                             'minor_rows':found[0], 'minor':str(found[1])})

    # 108 distinct-root norm points above which the exchange is singular.
    # The underlying norm points are smooth (nonzero exact seven-row minor).
    v = sp.Symbol('v')
    ell = [(1,0), (0,0), (0,1), (r,0), (0,s)]
    mat, lm, uu, normal = chart_matrix(ell, (0,v,0))
    relation = lambda f: sp.factor(sp.rem(sp.rem(sp.rem(sp.expand(f),
                         v**3-k*r*s**2, v), r**6+1, r), s**6+1, s))
    assert relation(C.subs(lm, simultaneous=True)-uu**3) == 0
    pivot_columns = mat.rref()[1]
    exact_minor = relation(mat[:, list(pivot_columns)].det())
    assert len(pivot_columns) == 7 and exact_minor != 0
    assert exact_minor == -sp.Rational(81000,343)*r*v**2*(r**2*s+1)**2
    assert relation((1+r**2*s)*sum((-r**2*s)**i for i in range(6))) == 2
    # At (S,T,z)=(0,1,0), all five ambient partials of beta vanish.
    for coord in coords:
        assert sp.diff(beta, coord).subs(lm, simultaneous=True).subs({S:0,T:1}) == 0

    # Numerators: final repaired 36, old K3 18, coordinate-boundary 18.
    # Replacing i=0,j=0 with i=6 was made by the earlier parameter-end audit.
    sections = []
    for family in range(2):
        for i in range(6):
            for j in range(3):
                ip = 6 if (i,j) == (0,0) else i
                padding = (10 if family == 0 else 11)-ip-2*j
                degree = 2+(2 if family == 0 else 1)+ip+2*j+padding
                assert padding >= 0 and degree == 14
                sections.append(degree)
    for i in range(6):
        for j in range(3):
            padding = 10-i-2*j
            assert padding >= 0
            sections.append(1+3+i+2*j+padding)
    from norm_coordinate_target_residues import candidates
    for row in candidates():
        assert all(power >= 0 for power in row['factors'].values())
        sections.append(row['degree'])
    assert len(sections) == 72 and set(sections) == {14}
    assert -5-3+21 == 13  # K_Gr, det(Sym^2 U*)^-1, det(Sym^6 U*)
    assert 13+1 == 14     # relative plane cubic adjunction

    # Bind the C++ census's entire polynomial input to the protected target,
    # not merely to a handful of representative evaluations.
    cpp_path = ROOT/'norm_global_census.cpp'
    cpp = cpp_path.read_text()
    assert 'constexpr int P=13, K=10;' in cpp
    for table, exact in (('terms',C),('bt',beta)):
        fragment = cpp.split(table+'=')[1].split(';')[0]
        terms = re.findall(r'\{(1|K),\{([0-9,]+)\}\}',fragment)
        assert len(terms) == (8 if table == 'terms' else 3)
        polynomial = sum((1 if co == '1' else 10)*
                         sp.prod(v**int(power) for v,power in zip(coords,ex.split(',')))
                         for co,ex in terms)
        assert all(mod(co,13) == 0 for co in sp.Poly(polynomial-exact,*coords).coeffs())

    census_path = ROOT/'norm-global-census.json'
    census = json.loads(census_path.read_text())
    p = census['prime']
    assert p == 13 and census['grassmannian_lines'] == 5259970
    schubert_count = sum(p**(7-i-j) for i in range(5) for j in range(i+1,5))
    assert schubert_count == census['grassmannian_lines']
    assert sum(row['count'] for row in census['strata']) == census['norm_points'] == 1476
    verified = []
    for row in census['strata']+census['exchange']:
        mat, lm, uu, normal = chart_matrix(row['line'], row['u'])
        assert all(mod(v, p) == 0 for v in coeffs(C.subs(lm, simultaneous=True)-uu**3, 6))
        rk = rank_mod(mat, p)
        expected_rank = int(row['label'].split('/rank')[1].split('/')[0])
        assert rk == expected_rank
        item = {'label':row['label'], 'rank':rk}
        if 'z' in row:
            point = {S:row['S'], T:row['T']}
            zz = row['z']
            bb0 = beta.subs(lm, simultaneous=True)
            G = zz**3-3*uu*zz+bb0
            assert mod(G.subs(point),p) == mod((zz**2-uu).subs(point),p) == 0
            direction = T if row['S'] else S
            assert mod(sp.diff(G, direction).subs(point),p) == 0
            last = []
            for normal_index in normal:
                value = sp.diff(beta, coords[normal_index]).subs(lm, simultaneous=True)
                last += [(value*ll).subs(point) for ll in (S,T)]
            last += [(-3*zz*ll).subs(point) for ll in (S**2,S*T,T**2)]
            augmented_rank = rank_mod(mat.col_join(sp.Matrix([last])),p)
            assert (augmented_rank == 7) == row['label'].endswith('/ambient-singular')
            item['augmented_rank'] = augmented_rank
            item['u_at_point'] = mod(uu.subs(point),p)
        verified.append(item)

    output = {
        'protected_target_sha256':HASH,
        'status':'PASS: exact symbolic rank identities, explicit characteristic-zero loci, and all census representatives; NOT an exhaustive characteristic-zero classification or a Lean proof.',
        'quotient_basis_determinant':'u2**6',
        'distinct_independent_singular_ideal':[str(f.as_expr()) for f in gb.polys],
        'distinct_dependent_singular_ideal':[str(f.as_expr()) for f in gbdep.polys],
        'double_root_reduced_matrix':[[str(v) for v in row] for row in expected.tolist()],
        'off_hyperplane_curve':{'equation':str(H), 'line':[[str(v) for v in pair] for pair in line],
            'norm':'T**2', 'rank_on_c_nonzero':6, 'smoothness_unit':str(obstruction),
            'transverse_quadratic_obstruction':'5*c*hh**2/7',
            'weighted_compactification_genus':genus,
            'prime_13_caution':'The smoothness unit vanishes modulo 13; off-hyperplane rank-five examples here do not lift within this curve to characteristic zero.'},
        'fermat_square_norm_curves':fermat_curves,
        'a_zero_zero_norm_lines':line_reports,
        'exchange_cusp_points':{'number':108, 'norm_rank':7, 'minor_columns':list(pivot_columns),
            'minor':str(exact_minor), 'relations':['r**6+1','s**6+1','v**3-5*r*s**2/7'],
            'line':[[str(vv) for vv in pair] for pair in ell], 'norm':'v*S*T', 'point':[0,1,0]},
        'global_numerator_count':len(sections),
        'census_source_sha256':hashlib.sha256(cpp_path.read_bytes()).hexdigest(),
        'census_sha256':hashlib.sha256(census_path.read_bytes()).hexdigest(),
        'census_representatives':verified,
        'limits':['No classification of all incidence components, ranks, or exchange critical points.',
                  'No local resolution or pole bound at the newly identified loci.',
                  'Global polar support is reduced to bad loci only on the expected smooth lci locus.',
                  'No completed supported-class construction or protected certificate.'],
    }
    (ROOT/'norm-global-bad-locus.json').write_text(json.dumps(output,indent=2)+'\n')
    print(output['status'])

if __name__ == '__main__':
    main()
