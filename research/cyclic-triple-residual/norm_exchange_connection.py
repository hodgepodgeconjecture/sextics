"""Universal exact connection for the trace-free cubic exchange field.

No numerical specialization, target exactness, or Lean proof is asserted.
"""
import json
from pathlib import Path
import sympy as s


def main():
    z, u, b, du, db, rho, drho = s.symbols('z u beta u_s beta_s rho rho_s')
    G = z**3-3*u*z+b
    Gz = s.diff(G, z)
    delta = b*b-4*u**3
    field = s.QQ.frac_field(u, b, du, db, rho, drho)

    def reduce(poly):
        return s.Poly(poly, z, domain=field).rem(s.Poly(G, z, domain=field)).as_expr()

    def simplify(expr):
        return s.cancel(expr)

    inverse = -(2*u*z*z+b*z-4*u*u)/(3*delta)
    assert simplify(reduce(Gz*inverse)-1) == 0
    assert simplify(reduce(z*inverse)+(2*u*u*z+b*(z*z-2*u))/(3*delta)) == 0
    Mu = s.Matrix([[-2*u*u, -2*u*b], [-b, -4*u*u]])/delta
    Mb = s.Matrix([[b, 4*u*u], [2*u, 2*b]])/(3*delta)
    matrix = du*Mu+db*Mb
    basis = s.Matrix([[z, z*z-2*u]])
    dz = reduce((3*du*z-db)*inverse)
    derivatives = s.Matrix([[dz, reduce(2*z*dz-2*du)]])
    assert (derivatives-basis*matrix).applyfunc(lambda e: simplify(reduce(e))) == s.zeros(1, 2)
    curvature = Mb.diff(u)-Mu.diff(b)+Mu*Mb-Mb*Mu
    assert curvature.applyfunc(simplify) == s.zeros(2, 2)
    assert simplify(s.trace(matrix)-(2*b*db-12*u*u*du)/(2*delta)) == 0
    # At a simple discriminant zero with beta != 0, use delta as coordinate.
    residue = s.simplify(delta*Mb/(2*b))
    assert s.trace(residue) == s.Rational(1, 2)
    assert simplify(residue.det()-delta/(18*b*b)) == 0
    # Formal normal derivative of rho*z/G_z, including moving z.
    raw = rho*z/Gz
    derivative = s.diff(raw, rho)*drho+s.diff(raw, u)*du+s.diff(raw, b)*db
    derivative += s.diff(raw, z)*(3*du*z-db)/Gz
    formula = drho*z/Gz+rho*(3*db*(z*z+u)-18*u*du*z)/Gz**3
    assert simplify(derivative-formula) == 0
    coefficients = -rho*s.Matrix([2*u*u, b])/(3*delta)
    differentiated = coefficients.diff(rho)*drho+coefficients.diff(u)*du+coefficients.diff(b)*db
    differentiated += matrix*coefficients
    differentiated = differentiated.applyfunc(simplify)
    rational_formula = drho*z*inverse+rho*(3*db*(z*z+u)-18*u*du*z)*inverse**3
    assert simplify(reduce(rational_formula-(basis*differentiated)[0])) == 0
    # Newton sums: Tr(1)=3, Tr(z)=0, Tr(z^2)=6u. Both sources are trace-free.
    for expr in [(basis*coefficients)[0], (basis*differentiated)[0]]:
        pol = s.Poly(reduce(expr), z)
        assert simplify(3*pol.nth(0)+6*u*pol.nth(2)) == 0
    # Fixed-base source variation: C -> C-s*A, hence u_s=-A/(3*u^2),
    # beta_s=0. For rho=-J/u^2 and fixed base volume, rho_s=2*J*u_s/u^3.
    A, J = s.symbols('A J')
    target = differentiated.subs({rho: -J/u**2, drho: -2*J*A/(3*u**5),
                                  du: -A/(3*u**2), db: 0}, simultaneous=True)
    target = target.applyfunc(simplify)
    explicit = 2*A*J*s.Matrix([u*u*(b*b-10*u**3), b*(b*b-7*u**3)])/(9*u**5*delta**2)
    assert (target-explicit).applyfunc(simplify) == s.zeros(2, 1)
    # Independent check directly on the two original sextic roots.
    w, v = s.symbols('w v')
    uv, bv = w*v, -w**3-v**3
    fw = 3*w*w*(w**3-v**3)
    fv = 3*v*v*(v**3-w**3)
    original = -(30*w**4+6*bv*w)/fw**3-(30*v**4+6*bv*v)/fv**3
    transported = (basis*explicit)[0].subs({A: 1, J: 1, u: uv, b: bv, z: w+v}, simultaneous=True)
    assert s.factor(original-transported) == 0
    report = {
        'curve_equation': str(G),
        'delta': str(delta),
        'trace_free_basis': ['z', 'z^2-2*u'],
        'inverse_Gz': str(inverse),
        'connection_convention': 'D(E)=E*M_D, E=(z,z^2-2*u); D(E*c)=E*(D(c)+M_D*c)',
        'M_u': [[str(x) for x in row] for row in Mu.tolist()],
        'M_beta': [[str(x) for x in row] for row in Mb.tolist()],
        'simple_discriminant_residue_eigenvalues': ['0', '1/2'],
        'simple_residue_form': 'rho*z/G_z',
        'simple_residue_coefficients': [str(x) for x in coefficients],
        'normal_derivative_coefficients': [str(x) for x in differentiated],
        'fixed_target_transported_coefficients': [str(x) for x in explicit],
        'target_substitution': 'A=X0^3*Y0^3, beta=(5/7)*B, u^3=C; J is the base evaluation Jacobian',
        'checks': {'inverse': 'PASS', 'basis_derivatives': 'PASS', 'flatness': 'PASS',
                   'determinant_character': 'PASS', 'normal_derivative_two_forms': 'PASS',
                   'zero_field_trace': 'PASS', 'fixed_source_variation': 'PASS',
                   'independent_original_sextic_double_pole_trace': 'PASS'},
        'scope': 'Universal connection on the rank-two cubic function-field summand. This is not the rank-eight H1 connection of a genus-four curve and does not prove target exactness.'}
    destination = Path(__file__).with_name('norm-exchange-connection.json')
    destination.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
