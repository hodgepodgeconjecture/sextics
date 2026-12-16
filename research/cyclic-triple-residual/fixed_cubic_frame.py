"""Fixed-cubic framing, its finite stabilizer, density weights and a seed.
No rational current or certificate is asserted.
"""
import json
from pathlib import Path
import sympy as s
from endpoint_projection import construct
from line_exactness import inverse,mv

ROOT=Path(__file__).resolve().parent

def main():
    M=construct();seed=json.loads((ROOT/'denominator-probe-seed.json').read_text());p=seed['prime']
    S,T=s.symbols('S T');kap=s.Rational(5,7)
    # Anchor rows first; this also specifies the ambient volume orientation.
    row_names=['X1','Y1','X0','Y0','Y2']
    variables=s.symbols('u1 v1 uy vy u0 v0 ua va u2 v2')
    lines={name:variables[2*i]*S+variables[2*i+1]*T for i,name in enumerate(row_names)}
    X0,X1,Y0,Y1,Y2=[lines[q] for q in ['X0','X1','Y0','Y1','Y2']]
    z,d,e,f=1,9,4,10;Z=z*S**3+d*S*S*T+e*S*T*T+f*T**3
    Delta0=s.discriminant(Z.subs(S,1),T);assert Delta0%p==seed['parameters']['delta']
    H=Z**2+X0**6+X1**6+Y0**6+Y1**6+Y2**6+kap*(X0**3*X1*Y0*Y1+X0**3*Z+X0**2*Y0*Y1*Y2**2+X0*X1*Y1**3*Y2+X0*Z*Y1*Y2+X1*Z*Y0*Y1)
    Q=[s.expand(7*H).coeff(S,6-j).coeff(T,j) for j in range(7)]
    source=[s.expand(7*X0**3*Y0**3).coeff(S,6-j).coeff(T,j) for j in range(7)]
    vals=[1,0,0,1,1,8,4,10,2,7]
    sub=dict(zip(variables,vals));ev=lambda q:int(q.subs(sub))%p
    assert all(ev(q)==0 for q in Q)
    Jac=s.Matrix(Q).jacobian(variables);mat=[[ev(q) for q in row] for row in Jac.tolist()]
    reduced=[row[:] for row in mat];pivots=[];r=0
    for j in range(10):
        i=next((i for i in range(r,7) if reduced[i][j]%p),None)
        if i is None:continue
        reduced[r],reduced[i]=reduced[i],reduced[r]
        t=pow(reduced[r][j],-1,p);reduced[r]=[x*t%p for x in reduced[r]]
        for i in range(7):
            if i!=r:
                t=reduced[i][j];reduced[i]=[(x-t*y)%p for x,y in zip(reduced[i],reduced[r])]
        pivots.append(j);r+=1
        if r==7:break
    assert r==7
    minor=[[row[j] for j in pivots] for row in mat]
    determinant=int(s.Matrix(minor).det())%p;assert determinant
    normal=mv(inverse(minor,p),[ev(q) for q in source],p)
    normal10=[0]*10
    for j,v in zip(pivots,normal):normal10[j]=v
    assert mv(mat,normal10,p)==[ev(q) for q in source]
    plucker=variables[0]*variables[3]-variables[1]*variables[2]
    ps=sum(ev(plucker.diff(x))*v for x,v in zip(variables,normal10))%p
    # Exact binding to the previously checked normalized incidence and source.
    xi,K=M['params'][0],M['params'][2]
    a,b,c,dd,ee,ff,LL,zz=M['unknown']
    normalize={variables[0]:1,variables[1]:0,variables[2]:0,variables[3]:1,
               variables[4]:K,variables[5]:b,variables[6]:xi,variables[7]:a,
               variables[8]:LL,variables[9]:c}
    for i in range(7):
        assert s.expand(Q[i].subs(normalize)-M['F'][i].subs({zz:z,dd:d,ee:e,ff:f}))==0
        assert s.expand(source[i].subs(normalize)-M['source'][i])==0
    # Universal GL2 action and orbit Jacobian at the identity.
    A,B,C,D=s.symbols('A B C D');zz0,dd0,ee0,ff0=s.symbols('z d e f')
    cubic=zz0*S**3+dd0*S*S*T+ee0*S*T*T+ff0*T**3
    action=s.Poly(s.expand(cubic.subs({S:A*S+B*T,T:C*S+D*T},simultaneous=True)),S,T)
    coefficients=s.Matrix([action.coeff_monomial(S**(3-j)*T**j) for j in range(4)])
    symmetric=coefficients.jacobian([zz0,dd0,ee0,ff0])
    assert s.expand(symmetric.det()-(A*D-B*C)**6)==0
    orbit=coefficients.jacobian([A,B,C,D]).subs({A:1,B:0,C:0,D:1})
    disc=s.discriminant(cubic.subs(S,1),T)
    ratio=s.cancel(orbit.det()/disc);assert ratio.is_Integer and ratio!=0
    # Away from the identity, the orbit Jacobian gains det(R)^4.
    orbit_full=coefficients.jacobian([A,B,C,D])
    orbit_samples=[]
    for values in [(2,1,1,1),(2,1,1,2)]:
        sample=dict(zip([A,B,C,D],values))|dict(zip([zz0,dd0,ee0,ff0],[z,d,e,f]))
        pR=values[0]*values[3]-values[1]*values[2]
        transformed=list(coefficients.subs(sample))
        transformed_disc=disc.subs(dict(zip([zz0,dd0,ee0,ff0],transformed)),simultaneous=True)
        assert transformed_disc==Delta0*pR**6
        actual=orbit_full.subs(sample).det()
        assert actual==ratio*Delta0*pR**4
        orbit_samples.append({'matrix':list(values),'determinant':pR,'orbit_jacobian':int(actual)})
    # The apparent xi pole cancels from the density at every deformation s.
    sigma=s.Symbol('sigma')
    dependent=[xi,a,b,c,dd,ee,ff]
    deformed=s.Matrix(M['F'][:7])-sigma*M['source']
    normalized_jacobian=deformed.jacobian(dependent)
    endpoint_derivative=7*(6*xi**5-3*sigma*K**3*xi**2)
    assert s.expand(normalized_jacobian[0,0]-endpoint_derivative)==0
    assert all(normalized_jacobian[0,j]==0 for j in range(1,7))
    # Two independently assembled densities and source derivatives on the
    # seed chart: cofactor residue versus pullback of endpoint volume.
    def mod(q):
        n,de=s.fraction(s.cancel(q))
        return int(n)%p*pow(int(de),-1,p)%p
    def mm(A):return s.Matrix(A).applyfunc(mod)
    R=s.Matrix([[variables[0],variables[1]],[variables[2],variables[3]]])
    Ri=R.inv()
    nrows=[s.Matrix([[variables[2*i],variables[2*i+1]]])*Ri for i in range(2,5)]
    ncubic=s.expand(Z.subs({S:Ri[0,0]*S+Ri[0,1]*T,T:Ri[1,0]*S+Ri[1,1]*T},simultaneous=True))
    ncoeff=[ncubic.coeff(S,3-j).coeff(T,j) for j in range(4)]
    normvars=[K,b,xi,a,LL,c,zz,dd,ee,ff]
    normmap=s.Matrix(list(nrows[0])+list(nrows[1])+list(nrows[2])+ncoeff)
    normpoint=dict(zip(normvars,[mod(q.subs(sub)) for q in normmap]))
    W=s.Matrix(normal10)
    normvel=mm(normmap.jacobian(variables).subs(sub)*W)
    normdirection=dict(zip(normvars,normvel))
    N=normalized_jacobian[1:,1:].subs(sigma,0)
    N0=mm(N.subs(normpoint));Ninv=s.Matrix(inverse(N0.tolist(),p))
    Ndot=mm((sum((N.diff(v)*normdirection[v] for v in normvars),s.zeros(6,6))
             -M['source'].jacobian(dependent)[1:,1:]).subs(normpoint))
    ndet=mod(N0.det());nrate=mod(s.trace(Ninv*Ndot))
    Jdot=mm((sum((Jac.diff(v)*W[i] for i,v in enumerate(variables)),s.zeros(7,10))
             -s.Matrix(source).jacobian(variables)).subs(sub))
    minorinv=s.Matrix(inverse(minor,p));mdot=Jdot[:,pivots]
    mrate=mod(s.trace(minorinv*mdot));free=[j for j in range(10) if j not in pivots]
    tangent=s.zeros(10,3)
    dependent_tangent=mm(-minorinv*s.Matrix(mat)[:,free])
    for i,j in enumerate(pivots):tangent[j,:]=dependent_tangent[i,:]
    for i,j in enumerate(free):tangent[j,i]=1
    tangentdot=s.zeros(10,3)
    dependent_dot=mm(-minorinv*Jdot*tangent)
    for i,j in enumerate(pivots):tangentdot[j,:]=dependent_dot[i,:]
    endpoints=s.Matrix([normmap[0],normmap[4],normmap[6]])
    endpoint_grad=endpoints.jacobian(variables)
    C0=mm(endpoint_grad.subs(sub))
    Cdot=mm(sum((endpoint_grad.diff(v)*W[i] for i,v in enumerate(variables)),s.zeros(3,10)).subs(sub))
    E=mm(C0*tangent);Edot=mm(Cdot*tangent+C0*tangentdot)
    erate=mod(s.trace(s.Matrix(inverse(E.tolist(),p))*Edot))
    xv=normpoint[xi];kv=normpoint[K];pv=ev(plucker)
    jvalue=pow(6*xv**5,-1,p)
    # Partial_s J contributes K^3/(2 xi^3) to the logarithmic derivative.
    jrate=(-5*normdirection[xi]*pow(xv,-1,p)+kv**3*pow(2*xv**3,-1,p))%p
    residue_density=(-21*pv**11*ndet*pow(determinant,-1,p))%p
    endpoint_density=(jvalue*pv*pow(int(Delta0),-1,p)*mod(E.det()))%p
    assert residue_density==endpoint_density
    residue_derivative=residue_density*(11*ps*pow(pv,-1,p)+nrate-mrate)%p
    endpoint_derivative_value=endpoint_density*(jrate+ps*pow(pv,-1,p)+erate)%p
    assert residue_derivative==endpoint_derivative_value
    source_audit={'cofactor_density_without_Delta0_five_sixths':int(residue_density),
        'endpoint_density_without_Delta0_five_sixths':int(endpoint_density),
        'cofactor_density_source_derivative':int(residue_derivative),
        'endpoint_density_source_derivative':int(endpoint_derivative_value),
        'source_three_form_coefficient':int(residue_derivative*pow(3,-1,p)%p),
        'free_coordinates':[str(variables[j]) for j in free],
        'endpoint_coordinate_jacobian_determinant':mod(E.det()),
        'normalized_coordinate_source_velocity':dict(zip(map(str,normvars),map(int,normvel))),
        'scope':'Exact mod-13 seed binding of the full moving-frame source, not an exactness test.'}
    # Ambient order (K,b,xi,a,L,c,z,d,e,f) versus dependent-first order.
    ambient=['K','b','xi','a','L','c','z','d','e','f']
    dependent_first=['xi','a','b','c','d','e','f','K','L','z']
    perm=[ambient.index(v) for v in dependent_first]
    epsilon=(-1)**sum(perm[i]>perm[j] for i in range(10) for j in range(i+1,10))
    # For the standard nondegenerate cubic ST(S-T), explicit generators of
    # its GL2 stabilizer. Work in Q(zeta_6), with zeta_6^2-zeta_6+1=0.
    q=s.Symbol('q');rel=q*q-q+1
    def red(x):return s.rem(s.expand(x),rel,q)
    def matrix_key(a):return tuple(red(v) for v in a)
    I=s.eye(2);swap=s.Matrix([[0,-1],[-1,0]]);cycle=s.Matrix([[0,-1],[1,-1]])
    scalar=(q*q)*I
    gens=[swap,cycle,scalar];group={matrix_key(I):I};queue=[I]
    while queue:
        x=queue.pop()
        for gen in gens:
            y=(x*gen).applyfunc(red);key=matrix_key(y)
            if key not in group:group[key]=y;queue.append(y)
    standard=S*T*(S-T)
    for g in group.values():
        transformed=s.expand(standard.subs({S:g[0,0]*S+g[0,1]*T,T:g[1,0]*S+g[1,1]*T},simultaneous=True)-standard)
        assert all(red(co)==0 for co in s.Poly(transformed,S,T).coeffs())
    dets={red(g.det()) for g in group.values()}
    assert len(group)==18 and len(dets)==6
    assert sum(red(g.det())==1 for g in group.values())==3
    # Determinants are sixth roots of unity, so no inverses are needed.
    assert all(red(g.det()**6-1)==0 for g in group.values())
    assert all(red(g.det()**11*g.det()**2-g.det())==0 for g in group.values())
    assert (-16)%6==2 and (11-16)%6==1
    report={'fixed_cubic_coefficients':[z,d,e,f],'fixed_cubic_discriminant':int(Delta0),
        'framed_row_order':row_names,'variables':list(map(str,variables)),
        'equation_degrees':[s.Poly(q,*variables).total_degree() for q in Q],
        'equation_term_counts':[len(s.Poly(q,*variables).terms()) for q in Q],
        'seed':{'prime':p,'values':vals,'pivot_columns':pivots,'free_columns':[j for j in range(10) if j not in pivots],
                'minor_determinant':determinant,'source_normal':normal10,'plucker':ev(plucker),'plucker_source_derivative':ps},
        'orbit_jacobian_over_discriminant':int(ratio),'normalized_residue_orientation':epsilon,
        'nonidentity_orbit_samples':orbit_samples,
        'density_identity':'eta = -21*Delta0^(5/6)*p^11*det(N_s)*Omega_frame_s; N_s is the lower-right 6x6 normalized incidence Jacobian',
        'source_density_seed_audit':source_audit,
        'stabilizer_order':18,'determinant_image_order':6,'determinant_kernel_order':3,
        'residue_form_character_mod_6':2,'target_density_character_mod_6':1,
        'checks':{'fixed_target_and_source_binding':'PASS','framed_incidence_seed':'PASS',
                  'rank_seven_minor':'PASS','source_normal_at_seed':'PASS','Sym3_determinant':'PASS',
                  'orbit_discriminant_identity':'PASS','nonidentity_orbit_and_discriminant':'PASS',
                  'deformed_endpoint_density_cancellation':'PASS',
                  'independent_density_and_source_derivative':'PASS',
                  'eighteen_stabilizer_elements':'PASS','density_character_balance':'PASS'},
        'scope':'A finite fixed-cubic presentation and source-density audit; no rational primitive, source-support theorem, or target certificate.'}
    (ROOT/'fixed-cubic-frame.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))

if __name__=='__main__':main()
