"""Compute the local canonical residue block at the pg=2 surfaces.

The global rational three-forms have prescribed degree-14 numerators.
Their poles away from this block are NOT audited, so this is not a
global nonextension, support, or target-certificate result.
"""
import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
import yaml

ROOT=Path(__file__).resolve().parent


def det_mod(rows,p):
    rows=[row[:] for row in rows];det=1
    for j in range(len(rows)):
        pivot=next((i for i in range(j,len(rows)) if rows[i][j]%p),None)
        if pivot is None:return 0
        if pivot!=j:rows[j],rows[pivot]=rows[pivot],rows[j];det=-det
        v=rows[j][j]%p;det=det*v%p;inv=pow(v,-1,p)
        for i in range(j+1,len(rows)):
            f=rows[i][j]*inv%p
            for c in range(j,len(rows)):rows[i][c]=(rows[i][c]-f*rows[j][c])%p
    return det%p


def main():
    path=ROOT.parents[1]/'data/cyclic-triple-residual/instance.rec'
    rec=yaml.safe_load(path.read_text())
    assert rec['id']=='cyclic-triple-residual' and rec['q']==1
    assert sp.expand(sp.sympify(rec['A'])-sp.Symbol('X0')**3*sp.Symbol('Y0')**3)==0
    k=sp.Rational(5,7)
    eps,E,G,P,Q,B,U,M,N,r,V=sp.symbols('epsilon E G P Q B U M N r V',nonzero=True)
    root=sp.Function('V')(eps)
    old=sp.Matrix([eps**4*E,eps**9*G,eps**25*P,r+eps**30*Q,
                   eps**2,eps**7*B,root+eps**24*U,eps**14*M,eps**10*N])
    change=sp.factor(old.jacobian((E,G,P,Q,eps,B,U,M,N)).det())
    assert change==2*eps**124
    incidence_orders=[24,14,10,15,20,25,30]
    assert sum(incidence_orders)==138
    base_volume_order=124-sum(incidence_orders)
    relative_differential_order=5-8
    assert base_volume_order==-14 and relative_differential_order==-3
    assert base_volume_order+relative_differential_order==-17

    c=3*E**3+2*r*E**2+6*r**2*E+6*r**3
    J=-1944*k**2*B*E*V**6*r**10*c/(2*E+r)
    W=-k*E*(E+r)**2*(2*E+r)**2/(3*c)
    clearing=E*(E+r)*(2*E+r)
    # dR/(3Z^2)=-dZ/Y and dZ/Y=(clearing/B) dx/y
    # in the global minimal model.  Multiplying by epsilon^16 gives
    # the logarithmic residue, up to the single orientation convention.
    residue_density=sp.cancel(-2*clearing/(J*B))
    residue_density=sp.cancel(residue_density.subs(B**2,W))
    expected=-1/(324*k**3*r**10*V**6*E*(E+r))
    assert sp.cancel(residue_density-expected)==0
    N0=k*E*(E+r)/(3*V**2)
    constant=sp.cancel(residue_density*N0)
    desired=-1/(972*k**2*r**10*V**2)
    assert sp.rem(sp.together(constant-desired).as_numer_denom()[0],V**3-1,V)==0

    # p0=Plucker(Y0,Y2), e=Plucker(X0,Y2), c0=Plucker(Y1,Y2),
    # d=Plucker(Y0,X1).  U0,U2 evaluate the binary quadratic on the
    # two contracted frame vectors and are sections of L^2.
    # On p0=1, they have values u0,u2.  These exponents homogenize
    # the two residue numerators to actual sections of L^14.
    sections=[]
    for basis,basic_degree in ((0,5),(1,4)):
        for i in range(6):
            for j in range(3):
                padding=14-basic_degree-i-2*j
                assert padding>=0
                sections.append({'basis':basis,'r_power':i,'V_power':j,
                                 'p0_padding':padding,'total_L_degree':14,
                                 'local_residue':'constant*r^i*V^j*E^basis*dE wedge dx/y'})
    assert len(sections)==36
    prime=13
    rs=[a for a in range(1,prime) if pow(a,6,prime)==prime-1]
    vs=[a for a in range(1,prime) if pow(a,3,prime)==1]
    assert len(rs)==6 and len(vs)==3
    kval=5*pow(7,-1,prime)%prime
    matrix=[]
    for rv in rs:
        for vv in vs:
            pref=-pow(972*kval*kval*pow(rv,10,prime)*vv*vv%prime,-1,prime)%prime
            matrix.append([pref*pow(rv,i,prime)*pow(vv,j,prime)%prime
                           for i in range(6) for j in range(3)])
    determinant=det_mod(matrix,prime)
    assert determinant!=0
    block_determinant=determinant**2%prime
    assert block_determinant!=0
    return {
        'protected_target_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
        'ambient_coordinate_jacobian':str(change),
        'norm_incidence_order_sum':sum(incidence_orders),
        'canonical_base_volume_order':base_volume_order,
        'relative_elliptic_differential_order':relative_differential_order,
        'canonical_three_form_order':-17,
        'epsilon16_residue_density':str(residue_density),
        'basic_numerators':[
            'U2*c0^3*p0^9',
            'U2*e*c0*p0^10'],
        'basic_residue_constant_mod_V3_minus_1':str(desired),
        'basic_residue_forms':['dE wedge dx/y','E*dE wedge dx/y'],
        'degree14_sections':sections,
        'matrix_check':{'prime':prime,'sixth_roots_of_minus_one':rs,'cube_roots_of_one':vs,
                        'block_order':18,'block_determinant':determinant,
                        'full_order':36,'full_determinant':block_determinant},
        'characteristic_zero_reason':'Two Vandermonde tensor-product blocks, with nonzero row scalars.',
        'checks':'PASS: volume order, differential conversion, degree-14 numerators, full residue-block rank',
        'scope':('Prescribes local residues at the 18 displayed pg=2 surfaces. Other poles and '
                 'residues of these global rational three-forms are uncontrolled. This does not '
                 'yet prove that the forms fail to extend globally, or prove any target Gysin statement.')
    }


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path)
    args=parser.parse_args();encoded=json.dumps(main(),indent=2)+'\n'
    if args.output:
        with args.output.open('x') as file:file.write(encoded)
    print(encoded)
