"""Selected cubic: exact finite-field tangent, obstruction, and trace audit.

All 28 plane/factor coordinates are included. This computes a dualizing
cohomology pairing at a singular lci curve, NOT a cylinder from a family.
The nonzero second-order obstruction is part of the result.
"""
import hashlib
import itertools
import json
from pathlib import Path

import sympy as sp
import yaml

ROOT = Path(__file__).resolve().parent
HASH = '79ca990e5f76fc799a64081cc8b610e51b4a7b1b27843e33f1456ac01c85d41d'
S, Z, T = sp.symbols('S Z T')
p = 73
k, r = 32, 3


def red(f):
    return sp.Poly(sp.expand(f), S, Z, T, modulus=p).as_expr()


def monomials(n):
    return [S**i*Z**j*T**(n-i-j) for i in range(n,-1,-1)
            for j in range(n-i,-1,-1)]


def coefficients(f, basis):
    pp = sp.Poly(sp.expand(f), S, Z, T, modulus=p)
    return [int(pp.coeff_monomial(m)) % p for m in basis]


def rref(matrix):
    aa = [[int(x) % p for x in row] for row in matrix]
    pivots = []; row = 0
    for col in range(len(aa[0])):
        pivot = next((i for i in range(row, len(aa)) if aa[i][col]), None)
        if pivot is None:
            continue
        aa[row], aa[pivot] = aa[pivot], aa[row]
        inverse = pow(aa[row][col], -1, p)
        aa[row] = [v*inverse % p for v in aa[row]]
        for i in range(len(aa)):
            if i == row:
                continue
            scalar = aa[i][col]
            aa[i] = [(v-scalar*t) % p for v,t in zip(aa[i],aa[row])]
        pivots.append(col); row += 1
        if row == len(aa):
            break
    return aa,pivots


def kernel(matrix):
    aa,pivots = rref(matrix)
    free = [i for i in range(len(aa[0])) if i not in pivots]
    out = []
    for col in free:
        vector = [0]*len(aa[0]); vector[col] = 1
        for row, pivot in enumerate(pivots):
            vector[pivot] = -aa[row][col] % p
        out.append(vector)
    return out


def matrix(columns, basis):
    return [list(row) for row in zip(*(coefficients(f,basis) for f in columns))]


def mult(mat, vector):
    return [sum(a*b for a,b in zip(row,vector)) % p for row in mat]


def main():
    path = ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    assert hashlib.sha256(path.read_bytes()).hexdigest() == HASH
    rec = yaml.safe_load(path.read_text())
    X,x,w,y,a,b = sp.symbols('X0 X1 X2 Y0 Y1 Y2')
    F = sp.sympify(rec['F'])
    assert rec['q'] == 1 and sp.sympify(rec['A']) == X**3*y**3
    rational_k = sp.Rational(5,7)
    assert k == 5*pow(7,-1,p) % p and pow(r,6,p) == p-1
    seed = {X:S,w:Z,y:T,x:r*T,a:0,b:0}
    # Clear only the fixed rational denominator before reducing.
    scale = pow(7,-1,p)
    assert red(scale*(7*F).subs(seed,simultaneous=True)) == red(Z**6+k*S**3*Z**3+S**6)
    f = red(Z**6+k*S**3*Z**3+S**6)
    roots = [t for t in range(p) if (t**6+k*t**3+1) % p == 0]
    assert roots == [7,10,21,22,30,56]
    assert all((6*t**5+3*k*t**2) % p != 0 for t in roots)
    roots_g = [7,21,56]
    roots_h = [t for t in roots if t not in roots_g]
    g = red(sp.prod(Z-t*S for t in roots_g))
    h = red(sp.prod(Z-t*S for t in roots_h))
    assert red(g*h-f) == 0
    f1 = S**3+Z**3
    binary = lambda n: [S**(n-i)*Z**i for i in range(n+1)]
    relation_columns = [g*S,g*Z,h*S,h*Z,-f1*S,-f1*Z]
    relation_matrix = matrix(relation_columns,binary(4))
    ker = kernel(relation_matrix)
    assert len(ker) == 1
    vec = [v*pow(ker[0][4],-1,p) % p for v in ker[0]]
    qh = vec[0]*S+vec[1]*Z
    qg = vec[2]*S+vec[3]*Z
    ell = vec[4]*S+vec[5]*Z
    assert red(g*qh+h*qg-f1*ell) == 0
    assert vec == [13,64,56,18,1,9]

    # Complete 28x28 incidence differential for F|plane-g*h=0.
    # Fix coefficient Z^3 of g to remove the sole factor rescaling.
    one = [S,Z,T]
    cubic = monomials(3)
    g_basis = [m for m in cubic if m != Z**3]
    six = monomials(6)
    normal_x = red(6*r**5*T**5)
    normal_a = red(k*r*T**2*f1)
    normal_b = 0
    columns = [normal*m for normal in (normal_x,normal_a,normal_b) for m in one]
    columns += [-h*m for m in g_basis]+[-g*m for m in cubic]
    M = matrix(columns,six)
    _,pivots = rref(M)
    assert len(M) == len(M[0]) == 28 and len(pivots) == 24
    dg,dh = red(k*r*T**2*qg),red(k*r*T**2*qh)
    va = [0,0,0,1,9,0,0,0,0]+coefficients(dg,g_basis)+coefficients(dh,cubic)
    vbs = []
    for i in range(3):
        vv = [0]*28; vv[6+i] = 1; vbs.append(vv)
    assert mult(M,va) == [0]*28
    assert all(mult(M,vv) == [0]*28 for vv in vbs)
    assert len(rref(list(map(list,zip(va,*vbs))))[1]) == 4

    target = coefficients(S**3*T**3,six)
    augmented = [row+[val] for row,val in zip(M,target)]
    assert len(rref(augmented)[1]) == 25
    left = kernel(list(map(list,zip(*M))))
    assert len(left) == 4
    projection = lambda f: mult(left,coefficients(f,six))
    assert any(projection(S**3*T**3))

    # All mixed quadratic terms involving b have zero cokernel image;
    # the sole quadratic obstruction is -a_amplitude^2 * (kr)^2 qg qh T^4.
    Q = red((k*r)**2*qg*qh)
    qprojection = projection(-Q*T**4)
    assert any(qprojection)
    for bb in one:
        assert projection(k*S*Z**3*ell*bb) == [0]*4
    discriminant = int(sp.discriminant(Q.subs(S,1),Z)) % p
    assert discriminant == 4
    assert red(Q) == red(-36*S**2+31*S*Z+4*Z**2)
    # Independent coefficient extraction from the full protected sextic.
    eps = sp.Symbol('eps')
    for bb in [0]+one:
        deformation = {X:S,w:Z,y:T,x:r*T,a:eps*ell,b:eps*bb}
        expansion = sp.expand(scale*(7*F).subs(deformation,simultaneous=True)
                              -(g+eps*dg)*(h+eps*dh))
        linear = sp.Poly(expansion,eps).nth(1)
        quadratic = sp.Poly(expansion,eps).nth(2)
        assert red(linear) == 0
        assert red(quadratic-(k*S*Z**3*ell*bb-Q*T**4)) == 0
        assert projection(quadratic) == qprojection

    # Two independent finite algebra computations of the Serre trace:
    # root sum, and coefficient of Z^2 of ell/h modulo g on S=1.
    terms = []
    for theta in roots_g:
        numerator = int(ell.subs({S:1,Z:theta})) % p
        denominator = int((h*sp.diff(g,Z)).subs({S:1,Z:theta})) % p
        assert denominator != 0
        terms.append(numerator*pow(denominator,-1,p) % p)
    inverse_h = sp.invert(sp.Poly(h.subs(S,1),Z,modulus=p),
                         sp.Poly(g.subs(S,1),Z,modulus=p))
    remainder = (sp.Poly(ell.subs(S,1),Z,modulus=p)*inverse_h) % sp.Poly(g.subs(S,1),Z,modulus=p)
    trace = sum(terms) % p
    assert trace == int(remainder.nth(2)) % p
    pairing = trace*pow(6*pow(r,5,p),-1,p) % p
    assert pairing == 64
    # Degree-three annihilator gives the exact normal obstruction coordinate.
    annihilator = kernel([coefficients(v,binary(3)) for v in (g,h,f1)])[0]
    target_obstruction = mult([annihilator],coefficients(S**3,binary(3)))[0]
    assert target_obstruction == 72

    # Root-ring data needed for the characteristic-zero lifting argument.
    tt = sp.Symbol('t')
    fQ = tt**6+rational_k*tt**3+1
    discriminant_f = sp.factor(sp.discriminant(fQ,tt))
    num,den = discriminant_f.as_numer_denom()
    assert int(num) % p != 0 and int(den) % p != 0
    chosen_columns = rref(relation_matrix)[1]
    relation_minor = int(sp.Matrix(relation_matrix)[:,chosen_columns].det()) % p
    assert relation_minor != 0
    output = {
        'protected_target_sha256':HASH,
        'status':'PASS: complete tangent matrix, target obstruction, dualizing trace, and second-order obstruction. No integrating family or certificate.',
        'prime':p, 'r':r, 'k':k, 'roots':roots, 'selected_roots':roots_g,
        'g':str(g), 'h':str(h), 'ell':str(ell), 'qg':str(qg), 'qh':str(qh),
        'full_incidence_shape':[28,28], 'rank':24, 'tangent_dimension':4,
        'target_augmented_rank':25, 'target_obstruction_coordinate':target_obstruction,
        'tangent_a':va, 'tangent_b_indices':[6,7,8],
        'quadratic_obstruction':str(Q), 'quadratic_obstruction_projection':qprojection,
        'quadratic_discriminant':discriminant,
        'trace_root_terms':terms, 'trace_remainder':str(remainder.as_expr()),
        'pairing_a_bT':pairing,
        'characteristic_zero_lift':{'binary_sextic_discriminant':str(discriminant_f),
            'relation_minor_mod_73':relation_minor,
            'interpretation':'Finite etale root-ring and unit-minor argument in the accompanying note; not a numerical approximation and not Lean formalization.'},
        'limits':['The seed is three concurrent lines, not a smooth cubic.',
                  'The target-sensitive tangent is obstructed already at second order.',
                  'Higher-order arcs with zero first-order a component are not excluded.',
                  'The trace is a singular-curve dualizing pairing; no nonzero cylinder is claimed.',
                  'No exact target-membership or global support result.'],
    }
    (ROOT/'selected-cubic-seed-audit.json').write_text(json.dumps(output,indent=2)+'\n')
    print(output['status'])

if __name__ == '__main__':
    main()
