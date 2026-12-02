"""Polynomial density and constructive pole reduction for the full source.

All identities use the fixed target. The remaining polynomial divergence
problem is not claimed solved. Existing files are only read.
"""
import json
from pathlib import Path
import sympy as s
import yaml
from line_exactness import inverse

ROOT=Path(__file__).resolve().parent

def build():
    S,T,sigma=s.symbols('S T sigma')
    xs=s.symbols('u1 v1 uy vy u0 v0 ua va u2 v2')
    names=['X1','Y1','X0','Y0','Y2']
    abstract=s.symbols('X0 X1 Y0 Y1 Y2 Z')
    X0,X1,Y0,Y1,Y2,Z=abstract
    H7=7*(Z**2+X0**6+X1**6+Y0**6+Y1**6+Y2**6)+5*(
        X0**3*X1*Y0*Y1+X0**3*Z+X0**2*Y0*Y1*Y2**2+
        X0*X1*Y1**3*Y2+X0*Z*Y1*Y2+X1*Z*Y0*Y1)
    A7=7*X0**3*Y0**3
    target=yaml.safe_load((ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec').read_text())
    X2=s.Symbol('X2');target_symbols={str(v):v for v in abstract[:-1]}|{'X2':X2}
    assert target['q']==1 and target['id']=='cyclic-triple-residual'
    assert s.expand(H7.subs(Z,X2**3)-7*s.sympify(target['F'],locals=target_symbols))==0
    assert s.expand(A7-7*s.sympify(target['A'],locals=target_symbols))==0
    cubic=S**3+9*S**2*T+4*S*T**2+10*T**3
    lines={name:xs[2*i]*S+xs[2*i+1]*T for i,name in enumerate(names)}
    substitution={x:lines[str(x)] for x in abstract[:-1]}|{Z:cubic}
    Hs=H7-sigma*A7
    def coefficients(q,degree):
        poly=s.Poly(s.expand(q),S,T)
        return s.Matrix([poly.coeff_monomial(S**(degree-i)*T**i) for i in range(degree+1)])
    Q=coefficients(Hs.subs(substitution),6)
    source=coefficients(A7.subs(substitution),6)
    order=[Y0,X0,Y2,X1,Y1]
    gradients=[Hs.diff(v).subs(substitution) for v in order]
    zgrad=Hs.diff(Z).subs(substitution)
    C=s.Matrix.hstack(*[coefficients(g,5) for g in gradients+[zgrad*S*S,zgrad*S*T,zgrad*T*T]])
    relations=s.Matrix([[xs[6],xs[7]],[xs[4],xs[5]],[xs[8],xs[9]],
                       [xs[0],xs[1]],[xs[2],xs[3]],[3,9],[18,8],[4,30]])
    E=s.Matrix([[ (6-i)*Q[i],(i+1)*Q[i+1]] for i in range(6)])
    assert (C*relations-E).applyfunc(s.expand)==s.zeros(6,2)
    retained=[0,1,2,3,4,7];Ncols=[0,1,2,5,6,7]
    rc=relations[[5,6],:];constant=rc.det();assert constant==-138
    # Universal minor identity, after imposing the two incidence relations.
    mapping=s.zeros(6,8)
    for i,j in enumerate(retained):mapping[i,j]=1
    eliminated=-relations[retained,:]*rc.inv()
    mapping[:,5]=eliminated[:,0];mapping[:,6]=eliminated[:,1]
    p=xs[0]*xs[3]-xs[1]*xs[2]
    assert s.cancel(mapping[:,Ncols].det()-p/constant)==0
    # GL2 orbit map for the fixed cubic, in (a,b,c,d) matrix order.
    gl=s.symbols('g00 g01 g10 g11')
    orbit=coefficients(cubic.diff(S)*(gl[0]*S+gl[1]*T)+cubic.diff(T)*(gl[2]*S+gl[3]*T),3).jacobian(gl)
    assert orbit.det()==73020 # -3*discriminant(cubic)
    As=coefficients(s.diff(A7.subs(substitution),S),5)/6
    At=coefficients(s.diff(A7.subs(substitution),T),5)/6
    # Central order-three symmetry: every framed coefficient has weight one.
    def grades(q):return {sum(exponent)%3 for exponent,_ in s.Poly(q,*xs).terms() if q!=0}
    assert all(grades(q)<={0} for q in Q)
    assert all(grades(q)<={0} for q in source)
    assert all(grades(C[i,j])<={2 if j<5 else 0} for i in range(6) for j in range(8))
    return dict(xs=xs,S=S,T=T,sigma=sigma,Q=Q,source=source,C=C,
                K=C[:,retained],N=C[:,Ncols],relations=relations,E=E,
                constant=constant,p=p,orbit=orbit,As=As,At=At,
                # C's first five columns are Y0,X0,Y2,X1,Y1.
                row_indices=[3,2,4,0,1])

def audit(M,values,modulus=13,check_chart=True):
    xs=M['xs'];sigma=M['sigma'];sub=dict(zip(xs,values))|{sigma:0};p=modulus
    def mod(q):
        n,d=s.fraction(s.cancel(q))
        return int(n)%p*pow(int(d),-1,p)%p
    def mm(q):return s.Matrix(q).applyfunc(mod)
    def at(q):return mm(q.subs(sub))
    C=at(M['K']);P=mod(C.det())
    if not P:return None
    Ci=s.Matrix(inverse(C.tolist(),p));adj=mm(P*Ci)
    As=at(M['As']);At=at(M['At'])
    Us=mm(adj*As);Ut=mm(adj*At)
    orbitinv=s.Matrix(inverse(at(M['orbit']).tolist(),p))
    def matrixB(us,ut):
        # Cubic correction T^2*(S*us[5]+T*ut[5]).
        b=mm(orbitinv*s.Matrix([0,0,us[5],ut[5]]))
        return s.Matrix([[b[0],b[1]],[b[2],b[3]]])
    B=matrixB(Us,Ut)
    V=s.zeros(10,1)
    for i,row in enumerate(M['row_indices']):
        motion=mm(s.Matrix([[values[2*row],values[2*row+1]]])*B)
        V[2*row]=mod(Us[i]-motion[0]);V[2*row+1]=mod(Ut[i]-motion[1])
    DV=s.zeros(10,10)
    for j,x in enumerate(xs):
        Cj=at(M['K'].diff(x));tr=mod(s.trace(Ci*Cj))
        adjj=mm(P*(tr*Ci-Ci*Cj*Ci))
        usj=mm(adjj*As+adj*at(M['As'].diff(x)))
        utj=mm(adjj*At+adj*at(M['At'].diff(x)))
        Bj=matrixB(usj,utj)
        for i,row in enumerate(M['row_indices']):
            motion=mm(s.Matrix([[values[2*row],values[2*row+1]]])*Bj)
            if j//2==row:motion=mm(motion+B[j%2,:])
            DV[2*row,j]=mod(usj[i]-motion[0]);DV[2*row+1,j]=mod(utj[i]-motion[1])
    Ps=mod(P*s.trace(Ci*at(M['K'].diff(sigma))))
    # Infinitesimal Sym6 action: Q coefficients differentiate with S,T.
    S,T=M['S'],M['T'];qq=s.symbols('q0:7')
    sextic=sum(qq[i]*S**(6-i)*T**i for i in range(7))
    acted=s.Poly(s.expand(sextic.diff(S)*(B[0,0]*S+B[0,1]*T)
                          +sextic.diff(T)*(B[1,0]*S+B[1,1]*T)),S,T)
    action=s.Matrix([acted.coeff_monomial(S**(6-i)*T**i) for i in range(7)]).jacobian(qq)
    J=at(M['Q'].jacobian(xs));q=at(M['Q']);src=at(M['source'])
    assert mm(J*V-P*src+action*q)==s.zeros(7,1)
    assert mod(s.trace(action))==mod(21*s.trace(B))
    residual=mod(Ps+s.trace(DV)+21*s.trace(B))
    report={'modulus':p,'point':values,'on_incidence':q==s.zeros(7,1),'polynomial_density_numerator':P,
            'source_normal_polynomial':list(map(int,V)),
            'polynomial_residual':residual,'density_partial_s':Ps,
            'ambient_divergence':mod(s.trace(DV)),'equation_trace_correction':mod(21*s.trace(B)),
            'normal_equation_identity':'PASS'}
    if q==s.zeros(7,1) and check_chart:
        C8=at(M['C']);nn=mod(C8[:,[0,1,2,5,6,7]].det());pl=mod(M['p'].subs(sub))
        assert mod(M['constant']*nn-pl*P)==0
        minor=J[:,:7];mi=s.Matrix(inverse(minor.tolist(),p));mdet=mod(minor.det())
        W=s.zeros(10,1);W[:7,0]=mm(mi*src)
        Wj=s.zeros(10,10)
        # Rational W=minor^-1*source, with the three free components zero.
        for j,x in enumerate(xs):
            Wj[:7,j]=mm(mi*(at(M['source'].diff(x))-at(M['Q'].jacobian(xs).diff(x))[:,:7]*W[:7,:]))
        DP=[mod(P*s.trace(Ci*at(M['K'].diff(x)))) for x in xs]
        W_P=mod(sum(DP[j]*W[j] for j in range(10)))
        density_derivative_numerator=mod(Ps+W_P+P*s.trace(Wj))
        tangent=mm(V-P*W)
        # Tangent divergence on the CI includes +tr(Sym6 B).
        tangent_divergence=mod(s.trace(DV)-W_P-P*s.trace(Wj)+21*s.trace(B))
        assert residual==mod(density_derivative_numerator+tangent_divergence)
        factor=mod(-s.Rational(21,M['constant']))
        density=mod(factor*P*pow(mdet,-1,p))
        density_derivative=mod(factor*density_derivative_numerator*pow(mdet,-1,p))
        if p%13==0 and [v%13 for v in values]==[1,0,0,1,1,8,4,10,2,7]:
            assert density%13==9 and density_derivative%13==5
        report['incidence_audit']={'anchor_pole_cancellation':'PASS','density':density,
            'full_density_source_derivative':density_derivative,
            'explicit_tangent_current_before_factor':list(map(int,tangent)),
            'tangent_divergence_relative_to_residue':tangent_divergence,
            'source_equals_polynomial_residual_minus_exact_current':'PASS',
            'remaining_source_coefficient_in_free_coordinates':mod(factor*residual*pow(3*mdet,-1,p)),
            'extracted_exact_source_coefficient':mod(-factor*tangent_divergence*pow(3*mdet,-1,p))}
    return report

def main():
    M=build()
    seeds=[[1,0,0,1,1,8,4,10,2,7],list(range(1,11)),[2,3,5,7,11,1,4,6,8,10]]
    results=[r for seed in seeds if (r:=audit(M,seed)) is not None]
    assert results and results[0]['on_incidence']
    # A characteristic-zero rational check, separate from the modular seeds.
    xs=M['xs'];S,T=M['S'],M['T']
    rational_point=[1,0,0,1,1,1,1,0,0,1]
    sub=dict(zip(xs,rational_point))|{M['sigma']:0}
    C=M['K'].subs(sub);P=C.det();assert P!=0
    adj=C.adjugate();us=adj*M['As'].subs(sub);ut=adj*M['At'].subs(sub)
    b=M['orbit'].inv()*s.Matrix([0,0,us[5],ut[5]])
    B=s.Matrix([[b[0],b[1]],[b[2],b[3]]]);V=s.zeros(10,1)
    for i,row in enumerate(M['row_indices']):
        motion=s.Matrix([[xs[2*row],xs[2*row+1]]]).subs(sub)*B
        V[2*row]=us[i]-motion[0];V[2*row+1]=ut[i]-motion[1]
    q=M['Q'].subs(sub);qp=sum(q[i]*S**(6-i)*T**i for i in range(7))
    lie=s.Poly(s.expand(qp.diff(S)*(B[0,0]*S+B[0,1]*T)+qp.diff(T)*(B[1,0]*S+B[1,1]*T)),S,T)
    acted=s.Matrix([lie.coeff_monomial(S**(6-i)*T**i) for i in range(7)])
    assert M['Q'].jacobian(xs).subs(sub)*V-P*M['source'].subs(sub)+acted==s.zeros(7,1)
    report={'fixed_cubic_discriminant':-24340,'constant_relation_minor':-138,
            'density_formula':'eta/Delta0^(5/6)=(7/46)*P*Omega; P=det([H7_Y0,H7_X0,H7_Y2,H7_X1,H7_Y1,T^2*H7_Z]_quintic)',
            'pole_reduction':'R=P_s+div(V)+21*tr(B); beta=(7/138)*(R*Omega-d(i_(V-PW) Omega))',
            'polynomial_degree_upper_bounds':{'P':28,'V':32,'R':31},
            'central_mu3_grades':{'Q':0,'source_sextic_coefficients':0,'ordinary_gradient_columns':2,
                'cubic_gradient_columns':0,'P':1,'L':2,'Pi':1,'R':1,
                'divergence_of_Pi_times_homogeneous_degree_k_field':'k modulo 3'},
            'symbolic_checks':{'protected_polynomial_and_source_binding':'PASS',
                'target_incidence_derivative_relations':'PASS',
                'universal_minor_ratio':'PASS','constant_cubic_orbit_inverse':'PASS',
                'central_mu3_polynomial_grading':'PASS'},
            'rational_normal_identity_check':{'point':rational_point,'density_numerator':str(P),'result':'PASS',
                'scope':'Exact rational ambient identity check; this point is not asserted to lie on incidence.'},
            'audits':results,
            'scope':'Explicit full-source rational current subtraction leaving a polynomial residue source; no primitive for the remainder or target certificate.'}
    (ROOT/'frame-polynomial-reduction.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
