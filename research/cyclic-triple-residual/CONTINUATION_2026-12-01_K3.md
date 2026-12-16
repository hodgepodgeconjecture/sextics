# Continuation: the rational chain closes and a K3 residue block appears

Prepared 2026-12-01. Read
[the complete new note](norm-elliptic-k3-boundary.md), following
[the rational-tail checkpoint](CONTINUATION_2026-12-01_TAILS.md).
The exact HasCertificate target remains unsolved. No global pole,
nonextension, H20, or target Gysin result has been established.

## Results now checked

All points of R0,R1,R2,R3 are controlled for the OLD 36 residue forms.
The previously missing R2 infinity and R3 t=-1/2 have normalized
toric covers

```
1/D=A3, s=A2*B, v=A*B2, q=B3=s3*D2;
mu3 acts by (A,B)->(omega*A,omega*B).
```

Three unit normal solutions are checked, including the extra G=0
branch whose other attachment is not identified. Each new finite-q
component is controlled. The exchange needs a weighted (2,2,3,3)
blowup and an elliptic-cone blowup of discrepancy -1. Numerator
orders (8,5),(7,3) on the cover absorb this. The quotient elliptic
surface has minimal equation

```
y2=x3-3*V*(k*r)2*q2*x+27*(k*r)2*q4.
```

Its fibers are I0*, IV and two I1; Hodge line O(1), pg=0. This does
NOT resolve the surrounding threefold at q=infinity.

R3 t=0 closes smoothly after eliminating u0 by V3=C0 and u1 by
C1/(3V2). Its normal Jacobian is 27*V2*r21/61250. Retaining an
unnecessarily scaled u1 would create an artificial pole here.
The exchange has a crepant cubic blowup plus A2 resolution.

Both remaining R3 points R(t)=3*t2+6*t+5=0 have covers

```
l=A2*B, epsilon=A*B5, h=l5/epsilon=A9, v=epsilon2/l=B9;
mu9 acts by (A,B)->(omega*A,omega7*B).
```

The normal Jacobian modulo R is 583200*V4*r14/49. Canonical cover
coefficient -3*d/(A11*B6*V2), numerator orders (5,20),(3,10).
The exchange uses weighted blowups (1,1,3,3), then (1,2,2), both
of discrepancy -2, and an A2 chart. These orders absorb both.
The note proves descent for finite abelian quotient charts using
invariant monomial top forms, without an SL assumption.

## The new component and its K3 surface

The component joining the two R roots has

```
d=3*r*(t+3)/(3*t+2),
e=-45*r*(t+3)2/(k*(3*t+2)*R(t)).
```

Its full line chart is X=l*S+l2*d*T,
x=l11*e*H*S+(r+l12*e*Q)*T,
a=l5*e*t*S+l6*e*d*T, y=T,b=S,
u=V*S2+l7*M*S*T+l8*N*T2, with V3=C0 exactly.
The normal Jacobian is

```
J=1116026100*V4*r17*(t+3)9/((3*t+2)6*R(t)2).
```

The weighted exceptional cubic has coefficient

```
c(t)=k*d*(d2+r*e)
    =405*r3*(t+3)3*(t2-5*t-3)/(7*(3*t+2)3*R(t)).
```

DO NOT drop the k*d3 term: X0^3 contributes at the same weight.
The full-polynomial check caught this in the exploratory calculation.
The actual global minimal elliptic model is

```
y2=x3-(4428675/49)*(t2-5*t-3)2*(3*t2+6*t+5)4.
```

It has two IV and two IV* fibers, Hodge line O(2), and pg=1: an
isotrivial elliptic K3. At the two IV parameters the total cubic
surface is smooth because c'(t) is nonzero. The old forms remain
regular there. The K3 itself has smooth fibers at t=-3,-2/3,infinity,
but the AMBIENT threefold charts at those three points are not done.
Any lift to the sextic has limit [0:r:0:1:0:0], so pg=1 is not a
nonzero target Gysin result.

## Eighteen new canonical numerators: local rank is now 54

Use aP=p_(X0,Y0), eP=p_(X0,Y2), bP=p_(X1,Y2),
p0=p_(Y0,Y2), and the previous global quadratic U2. Add the 18
global L14 sections

```
aP*eP3*bP^i*U2^j*p0^(10-i-2*j), i=0..5,j=0..2.
```

Their K3 residues are, up to a common orientation sign,

```
-49/(16200*V6*r10) * r^i*V^j * dt wedge dx_min/y_min.
```

The two Vandermonde factors prove rank 18 over C; the bare evaluation
matrix has determinant 1 mod 13. The new forms have remaining orders
at least 4 on the old pg=2 surfaces, and the old 36 forms are regular
on the new K3 surfaces. Hence the combined LOCAL block is rank 54.

The new 18 also pass all eleven previously audited generic charts
with lower bounds 7,10,4,23,18,5,20,3,4,9,17. Their remaining special
endpoints and possible other norm loci still require an audit. Do
not mistake this larger local block for a global logarithmic-form
or nonextension theorem.

## Next work and saved evidence

- New rational-elliptic components: q=infinity; identify the extra
  G=0 branch's other attachment.
- New K3-bearing parameter component: t=-3,-2/3,infinity.
- Old genus-four curve: four lambda=0 points at infinity and the
  fifth lambda=infinity point; old affine-line infinity; the other
  previously recorded special loci; possible undisplayed singularities.
- Audit the NEW 18 forms on remaining special charts, then assemble
  the complete global residue/duality map. A separate target Gysin
  calculation is still required, followed by Lean formalization.

Scripts: norm_elliptic_tail_covers.py, norm_remaining_r3_ends.py,
norm_k3_residue_block.py. Reports and norm-elliptic-k3-replay.json
record exact divisions, Jacobians, resolution inputs, elliptic
birational maps, residue factors, and independent replay hashes.
The first slow rational-Hessian experiment was interrupted; the final
script clears the unit V2 before differentiation and replays exactly.
All previously tracked files and (F,q,A) are unchanged. No PR,
discussion post, human reply, paid compute, or target-verifier run.
