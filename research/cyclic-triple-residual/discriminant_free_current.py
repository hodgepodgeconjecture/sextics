"""Two exact integrations by parts for the protected residual source.

All identities are rational, over characteristic zero. No full primitive
or Lean certificate is claimed. Existing research files are not modified.
"""
import json
from pathlib import Path
import sympy as s
import yaml


def main():
    root = Path(__file__).resolve().parent
    record = yaml.safe_load((root.parents[1]/'data/cyclic-triple-residual/instance.rec').read_text())
    X0, X1, X2, Y0, Y1, Y2 = s.symbols('X0 X1 X2 Y0 Y1 Y2')
    variables = (X0, X1, X2, Y0, Y1, Y2)
    protected = s.sympify(record['F'], locals={str(v): v for v in variables})
    assert record['q'] == 1
    assert s.sympify(record['A']) == X0**3*Y0**3
    x, y, a, b, w = s.symbols('x y a b w')
    k = s.Rational(5, 7)
    beta = k*(1+a*b+a*x*y)
    C = x**6+y**6+1+a**6+b**6+k*(a*x*y+a*b*b*y+a**3*b*x)
    F = w**6+beta*w**3+C
    binding = {X0: 1, X1: x, X2: w, Y0: y, Y1: a, Y2: b}
    assert s.expand(protected.subs(binding)-F) == 0
    A = y**3
    Cx, Cy = s.diff(C, x), s.diff(C, y)
    H = s.factor(s.diff(beta, x)*Cy-s.diff(beta, y)*Cx)
    assert H != 0
    L = lambda h: Cy*s.diff(h, x)-Cx*s.diff(h, y)
    assert s.factor(L(beta)-H) == 0 and s.expand(L(C)) == 0
    Vx, Vy = Cy/H, -Cx/H
    divergence = -L(H)/H**2
    assert s.cancel(s.diff(Vx, x)+s.diff(Vy, y)-divergence) == 0
    # delta f = D_beta f + f div(D_beta), D_beta=L/H.
    N = s.expand(H*L(A)-A*L(H))
    delta_A = N/H**2
    delta2_A = (H*L(N)-3*N*L(H))/H**4
    assert s.cancel(L(A)/H+A*divergence-delta_A) == 0
    assert s.cancel(L(delta_A)/H+delta_A*divergence-delta2_A) == 0
    assert delta2_A != 0
    # Work universally on w^6+B*w^3+C=0; differentiation holds C fixed.
    B, h0, h1, h2, divv = s.symbols('B h0 h1 h2 divv')
    Fw = 6*w**5+3*B*w*w
    Dw = -w**3/Fw
    D = lambda h: s.diff(h, B)+Dw*s.diff(h, w)
    T = -s.diff(Fw, w)/Fw**3
    Q = -s.Rational(1, 5)/w**5
    P = -1/(3*w**5*(B+2*w**3))
    assert s.cancel(D(Q)-P) == 0
    assert s.cancel(D(P)-T) == 0
    # D(h0)=h1-divv*h0 and D(h1)=h2-divv*h1 encode delta h_i=h_(i+1).
    current = h0*P-h1*Q
    current_div = ((h1-divv*h0)*P+h0*D(P)
                   -(h2-divv*h1)*Q-h1*D(Q)+divv*current)
    assert s.cancel(current_div-(h0*T-h2*Q)) == 0
    # Exchange-field check, independent from the one-root calculation.
    u = s.Symbol('u')
    Delta = B*B-4*u**3
    M = s.Matrix([[B, 4*u*u], [2*u, 2*B]])/(3*Delta)
    p = s.Matrix([B/(3*u**3*Delta), (B*B-2*u**3)/(3*u**5*Delta)])
    q = s.Matrix([1/(5*u**3), B/(5*u**5)])
    c = 2*s.Matrix([u*u*(B*B-10*u**3), B*(B*B-7*u**3)])/(9*u**5*Delta**2)
    assert (p.diff(B)+M*p-c).applyfunc(s.cancel) == s.zeros(2, 1)
    assert (q.diff(B)+M*q-p).applyfunc(s.cancel) == s.zeros(2, 1)
    v = s.Symbol('v')
    exchange_Q = (s.Matrix([[w+v, w*w+v*v]])*q.subs({u: w*v, B: -w**3-v**3}, simultaneous=True))[0]
    assert s.cancel(exchange_Q+(w**-5+v**-5)/5) == 0
    # Exact nonzero chart witness, including nonzero remainder.
    point = {x: 1, y: 2, a: 1, b: 1}
    Hpoint = s.factor(H.subs(point))
    remainder_point = s.factor(delta2_A.subs(point))
    assert Hpoint != 0 and remainder_point != 0
    report = {
        'target_binding': 'PASS', 'affine_chart': 'X0=1; (X1,Y0,Y1,Y2)=(x,y,a,b)',
        'beta': str(beta), 'C': str(C), 'source': 'y^3',
        'H': str(H),
        'D_beta': '(C_y*partial_x-C_x*partial_y)/H',
        'scalar_divergence_operator': 'delta(f)=D_beta(f)-f*D_beta(H)/H',
        'delta_A_recipe': 'N/H^2, N=H*L(A)-A*L(H), L=C_y*partial_x-C_x*partial_y',
        'delta2_A_recipe': '(H*L(N)-3*N*L(H))/H^4',
        'universal_profiles': {'T': str(T), 'P': str(P), 'Q': str(Q)},
        'partial_current': '(A*P-delta(A)*Q)*i_(D_beta)(dx wedge dy wedge da wedge db)',
        'remainder': '-delta(delta(A))/(5*w^5) * dx wedge dy wedge da wedge db',
        'identity': 'A*T*dbase = d(partial_current) + delta(delta(A))*Q*dbase',
        'nonzero_witness': {'base': {str(k): int(v) for k, v in point.items()},
                            'H': str(Hpoint), 'delta2_A': str(remainder_point)},
        'checks': {key: 'PASS' for key in ['protected_F_q_A', 'D_beta_beta_1', 'D_beta_C_0',
                 'base_divergence', 'scalar_recurrence', 'two_single_root_antiderivatives',
                 'full_partial_current_identity', 'independent_exchange_profiles', 'nonzero_remainder']},
        'scope': 'Exact partial primitive on the original sextic function field. The discriminant-free remainder is nonzero; it still requires a rational primitive.'}
    root.joinpath('discriminant-free-current.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
