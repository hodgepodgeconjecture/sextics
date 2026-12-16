# Continuation: rational tails return to three old missing points

Prepared 2026-12-01. This follows
[the first toric checkpoint](CONTINUATION_2026-12-01_TORIC.md).
Read [the new chart note](norm-rational-tail-charts.md) and replay
norm_rational_tail_charts.py. The exact target remains unsolved.

## New result and precise coverage

The rational component R0 at the old finite nu pole now has both
ends controlled. Its E_old=infinity point has a smooth norm chart;
its E_old=0 point crosses a new rational component R1 through an
etale hp=s3 model. R1 is also fully controlled, including its far
end, which crosses a rational component R2 through another hp=s3
model.

R2 has parameter D and

```
E=(5*D2+3*k2*r4/V3)/(k*r*(4*D+27*r2)).
```

Its finite pole D=-27*r2/4 has a third etale hp=s3 chart, with a
new rational component R3. Set

```
P(t)=9*t3+9*t2+3*t-1, R(t)=3*t2+6*t+5.
n=-r*P/(t2*R), G=-r*P/(t*R),
D=-r2*P2/(2*t3*(2*t+1)*R).
```

The old R2--R3 crossing is t=infinity. The normal surface is smooth
at every finite t outside 0,-1/2,the two R roots,and the three P
roots, using t rather than its ramified projection n as coordinate.
The Jacobian of the two remaining equations in D,n with t fixed is
r4*P3/(t4*R2). The other five equations have unit determinant
972*V6*r10.

All three P roots are now also controlled. Put D_old=p2*d,
G_old=p*g,n=p and rescale H,Q,U by p3 and N by p. Keep hp=s3.
At the crossings P(g)=0,d=(3*g2-1)/2. The normal Jacobian is

```
972*k2*V6*r12*P'(g)/d,
```

a unit by the exact gcd check. The full coordinate change back
to the original zero chart is

```
tau0=d/h2, E0=h/d, G0=h*g/d,
H0=h*H/d2, Q0=h*Q/d2,
U0=h2*U/d3, M0=h*M/d, N0=h*N/d.
```

Every original line/norm coefficient agrees exactly using p=s3/h.
Thus these are the three formerly omitted genus-four points
lambda=infinity,eta=0,delta3=-54. At the crossing delta=3+3/d,
and the exact elimination is -216*(delta3+54). They are actual
attachments to the old genus-four curve, not extra unrelated ends.

For fixed r,V the known boundary graph has C--R0--R1--R2--R3,
with R3 also attached to C at three distinct points. Its known
subgraph has three cycles. Suppressed A2-resolution chains only
subdivide these edges; this is not a global Hodge-number statement.

## Form extension and exact verification

The final 36 global numerators are unchanged. On the four new toric
covers h=A3,p=B3,s=AB, the two families have minimum coefficient
orders respectively

```
R0--R1:       (11,17), (6,9)
R1--R2:       (5,11),  (3,6)
R2--R3:       (5,5),   (3,3)
R3--C, three: (5,14),  (3,9).
```

The smooth R0 infinity chart has s orders 17 and 9. All full covered
exchange equations have the same cubic tangent as the earlier
toric note; their remainders are divisible by A3*B3 and have total
order at least six. Both singular charts of the ordinary crepant
blowup have exact critical section d=c=0 and kernel z3. The same
parametric A2 and determinant-one quotient argument proves actual
extension of the forms. This is written local geometry supported
by exact CAS identities, not a new Lean theorem.

## Next unresolved loci

- R2: D=infinity.
- R3: t=0, t=-1/2, and the two roots of 3*t2+6*t+5.
- Old genus-four curve: four lambda=0 points at infinity, and the
  fifth lambda=infinity point with delta infinite. Its three finite
  delta points at lambda=infinity are now controlled.
- Infinity of the old affine-line component; the other previously
  recorded families' special points and endpoints; possible norm
  singularities outside the displayed families.

Do not mark the global pole audit complete. No complete residue or
duality calculation, global H20 result, target Gysin theorem, or
HasCertificate proof follows yet. No protected verifier was run.

The source, report, replay hashes, and detailed note are the new
checkpoint files. All previously tracked files and (F,q,A) remain
unchanged. No PR, discussion comment, human reply, or paid compute
was used. Upstream main was rechecked and remains at
087bf472ac9aa8cd20792f8b646c1de1962266de.
