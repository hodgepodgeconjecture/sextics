# Completing the coordinate-infinity K3 attachments

This checkpoint completes the local ends and singular-fiber attachments of
the K3 family in [the preceding calculation](norm-coordinate-infinity-k3.md).
The four finite nodal fibers are smooth in the surrounding threefold.
The three types of parameter ends admit explicit smooth covers or
transverse Du Val models. Their additional exceptional surfaces are
rational or ruled and have no holomorphic two-forms.

The K3 itself has no protected-character cohomology, by the previously
proved pointwise stabilizer. Thus these attachments add no target
character to the known 23-dimensional residue block. This is a local
completion of the conditional norm-line exclusion test, **not a proof
of HasCertificate or of the completeness of the global boundary**.

All computations below retain k=5/7, r^6=-1 and the exact protected
sextic. W^3=1 on the exceptional locus. The script
[norm_coordinate_k3_attachments.py](norm_coordinate_k3_attachments.py)
checks four full incidence charts, their coefficient divisions, five
exact overlaps, normal Jacobians and exchange equations directly
against instance.rec. Its [report](norm-coordinate-k3-attachments.json)
contains every initial equation. These are rational polynomial checks
and written geometric arguments, not Lean kernel proofs.

## 1. The finite singular fibers are smooth in the ambient model

Recall the rational conic

\[
WpN^2+W^2N/r^2-5p=0,
\qquad p=-\frac{W^2N}{r^2(WN^2-5)}.
\]

After a constant change of fiber coordinates the exceptional cubic is

\[
f=Z^3-3R^2Z+kR^3+\lambda(R-Z-1),
\qquad \lambda=\frac{3WN^2}{5-WN^2}.
\]

Away from N=0, infinity, and WN^2=5, the derivative
30WN/(5-WN^2)^2 is nonzero. A singular point of a cubic fiber cannot
also satisfy f_lambda=R-Z-1=0: substituting Z=R-1 gives

\[
b(R)=(k-2)R^3+3R-1,
\qquad \operatorname{Res}(b,b')=41553/343\ne0.
\]

If f_R=f_Z=0, then the derivative along Z=R-1 would give b'=0,
contradicting this resultant. Hence the N derivative of the total
surface is nonzero at every finite singular fiber point. At projective
fiber infinity, the binary cubic has discriminant 27(4-k^2), also
nonzero. The four I1 parameters found previously are distinct and avoid
the excluded ends. The entire exceptional surface is therefore smooth
there; its containing hypersurface threefold is smooth there as well.
No additional exceptional divisor is required at these four nodes.

Projection ramification of p(N) causes no exception: N is a valid
coordinate, and the conic's derivative in p is nonzero at every zero
of its derivative in N on this open set.

## 2. N=0 and p=0: a genuine D4 attachment

Use X=S,y=T and the chart

\[
\begin{aligned}
x&=p e^7HS+dT,& a&=p^2e^4BS+p^2e^6AT,\\
b&=pe^2S-eT,&u&=WS^2+p^3e^8MST+p^2e^4NT^2.
\end{aligned}
\]

Here d is a normal variable, not the truncated expression r+e^6Q.
This distinction removes the apparent p denominator at the endpoint.
The exact overlap with the old chart has
(A,B,N)_old=p(A,B,N), M_old=M and Q_old=(d-r)/e^6.
The divided equations are polynomial even at e=p=0.

At e=0, d=r, the solved variables are

\[
B=3W^2N/(kr),\quad A=-3W^2N/(kr^2),\quad
M=pN/r,\quad H=r^{-5},
\]

and the remaining conic and normal determinant are

\[
Wp^2N^2+W^2N/r^2-5=0,
\qquad J=\frac{8100}{49}W^3r^{10}(2Np^2r^2+W).
\]

At p=0, N=5r^2/W^2 and J=8100W^4r^10/49 is a unit. Including
the root equation contributes the further unit 3W^2. Thus the norm
surface is smooth, with local parameters e,p.

The projective exchange rescaling S=e^2R, z=e^2Z gives the central
cubic

\[
Z^3-3WR^2Z+kR^3+3p^2N(W^2R-Z)-3p^2W^2N/r.
\]

We check the whole p=0 center, not just its e=0 point. There

\[
\begin{gathered}
d^6+1+e^6=0,\quad W^3=1,\quad H=d^{-5},\\
A=15/(kd^6),\quad B=-15/(kd^5),\quad
N=-5/(W^2d^4),\quad M=-5e^3/(W^2d^{10}).
\end{gathered}
\]

These solve every full divided equation at p=0. With weights
(p,R,Z)=(3,2,2), the exchange's degree-six term is exactly

\[
Z^3-3WR^2Z+kR^3+15p^2/d^5.
\]

The quadratic coefficient in p is a unit and the binary cubic has
three distinct factors. The transverse singularity is D4. Higher
weighted terms do not change this simple singularity; equivalently,
the ordinary blowup produces a rational exceptional curve with three
ordinary double points, which are then resolved. The construction
works in families, after an etale cover if needed to label the three
roots. The exceptional divisors are ruled over the corresponding
center curves. Their pg is zero even when those curves have positive
genus. This chart includes the eta=0 end of the previously checked
generic Fermat D4 locus; it does not cover its rho=0 or y=0 ends.

## 3. WN^2=5: the two p=infinity ends

Take a double cover of the normal base with p_old=v^-2 and e_old=ve.
It is essential also to put A_old=A/v and M_old=M/v. The chart is

\[
\begin{aligned}
x&=v^5e^7HS+(r+v^6e^6Q)T,\\
a&=v^2e^4BS+v^3e^6AT,\qquad b=e^2S-veT,\\
u&=WS^2+ve^8MST+v^2e^4NT^2.
\end{aligned}
\]

Every divided equation is polynomial. The e=0 solution has

\[
\begin{gathered}
B=3W^2N/(kr),\quad A=-3vW^2N/(kr^2),\quad M=vN/r,\\
H=r^{-5},\quad Q=-1/(6r^5),\quad
WN^2+v^2W^2N/r^2-5=0,\\
J=-8100W^3r^{10}(2Nr^2+Wv^2)/49.
\end{gathered}
\]

At v=0, N is a unit and J=-16200NW^3r^12/49 is a unit.
Rescaling S=ve^2R,z=ve^2Z gives

\[
Z^3-3WR^2Z+kR^3+3N(W^2R-Z)-3vW^2N/r.
\]

At v=0 this is a smooth complete cubic. Indeed its q derivative
forces Z=W^2R away from q=0; the equation then becomes
(k-2)R^3=0, while the Z derivative at R=Z=0 is -3N. At q=0 the
same nonzero binary discriminant applies. The covering threefold is
smooth along the entire elliptic curve over e=v=0.

The covering involution is

\[
(e,v,R,Z,A,M)\longmapsto(-e,-v,-R,-Z,-A,-M),
\]

fixing all other normal variables. The script checks it on the full
line and norm coefficients. On the central elliptic curve its fixed
points are [0:0:1] and the three points [1:alpha:0] with
alpha^3-3W alpha+k=0. Each ambient quotient point has tangent weights
(1,1,1) modulo two. Blowing up the origin of its smooth cover and
taking the quotient resolves it, with exceptional P2 and normal
bundle O(-2). These additional surfaces are rational. This accounts
for both WN^2=5 ends, not merely their generic elliptic fibers.

## 4. N=infinity: a constant elliptic tail and its completed bridge

The balance at this end is p_old=p e^3. After absorbing the poles
of the normal variables, use

\[
\begin{aligned}
x&=e^{10}HS+(r+e^6Q)T,\qquad a=e^4BS+e^6AT,\\
b&=pe^5S-eT,\qquad u=WS^2+e^{14}MST+e^4NT^2.
\end{aligned}
\]

At e=0 the conic is WN^2+W^2N/r^2=0. The branch under consideration
has N=-W/r^2, not N=0. Its determinant is 8100W^4r^10/49, a unit
for every finite p. The other variables are

\[
B=3W^2N/(kr),\quad A=-3W^2N/(kr^2),\quad
H=p/r^5,\quad M=N(p/r^5+p^2)/r,\quad Q=-1/(6r^5).
\]

After S=e^2R,z=e^2Z, its cubic is

\[
Z^3-3WR^2Z+kR^3+3N(W^2R-Z)-3W^2N/r.
\tag{1}
\]

On this branch it is the fixed lambda=-3 member of the preceding
pencil. That member is smooth: the remaining discriminant factor
16lambda^2-216lambda-1539 equals -747. The new exceptional surface
is birational to this elliptic curve times the rational p-line, so
has pg=0. The N=0 branch is not being mislabeled as this tail; it
belongs to the already treated N=0 side of the core conic.

To complete the new tail at p=infinity, a second cover chart is

\[
\begin{aligned}
x&=e^7p^{10}HS+(r+e^6p^6Q)T,\\
a&=e^4p^4BS+e^6p^6AT,\qquad b=e^2p^5S-epT,\\
u&=WS^2+e^8p^{14}MST+e^4p^4NT^2.
\end{aligned}
\]

Its overlap with the core is
p_old=p^3, e_old=ep, (A,B,N,M)_old=(A,B,N,M)/p^3.
Its overlap with the finite tail is
e_tail=ep, p_tail=e^-3, H_tail=H/e^3, M_tail=M/e^6.
Both are exact identities of the full original line and norm form.

The e=0 conic is

\[
WN^2+W^2N/r^2-5p^6=0,
\quad J=-8100W^3r^{10}(2Nr^2+W)/49.
\]

At p=0 on N=-W/r^2, the determinant is again a unit. Rescaling
S=e^2p^2R,z=e^2p^2Z gives (1), so the covering threefold is smooth
along the complete lambda=-3 elliptic curve at e=p=0.
The order-three quotient acts by

\[
(e,p,R,Z)\longmapsto(\zeta^{-1}e,\zeta p,R,Z).
\]

It fixes the elliptic curve and has transverse invariant ring
K[e^3,p^3,ep], with relation e^3 p^3=(ep)^3. This is an A2 surface
singularity times the smooth curve, etale locally. Its resolution
adds two P1 bundles over that curve, hence two pg=0 surfaces. The
finite tail and this bridge cover its full rational parameter curve.

## 5. Scope of the local models and the character conclusion

The rescaled cubic equations define projective birational models over
the displayed normal-base charts: homogenize each equation in
[R:Z:q]. Smoothness of the complete central cubic checks all its
projective fiber charts. The finite group actions extend to these
models. The remaining local resolutions are the D4 family, four
1/2(1,1,1) points at each double-cover end, and the A2 curve at the
bridge, as described above.

Resolving indeterminacies between these local models and another
smooth projective model adds divisors over smooth curves or points;
such divisors are ruled or rational. They cannot create a missing
H2,0 contribution. This use of birational models does not assert that
the original singular threefold was already resolved by compactifying
an abstract elliptic surface.

In every displayed chart gamma=(2,4,2,4,4,0) acts by e -> zeta_6^2 e
and fixes the remaining base parameters and R,Z. The old K3 component
is fixed pointwise, while the protected A*Omega has gamma weight four.
All additional components just identified have pg=0. Consequently
their whole orbit under the abelian diagonal group has zero protected
H2,0. Arbitrary pole orders on these components are allowed by the
[character version of the residue criterion](norm-weight-four-residue-gate.md).

Still missing globally: the independent affine-line infinity,
older rational-elliptic tails at q=infinity and their extra G=0
attachment, other special Fermat endpoints, and an exhaustive
classification of polar and resolution divisors. The known target
residue dimension remains 23. A completed exclusion test would show
that this norm-line route does not supply the target; it would not
construct the desired certificate.

## 6. Verification and attribution

Run `python research/cyclic-triple-residual/norm_coordinate_k3_attachments.py`.
The committed JSON is reproduced in a fresh process by the
[replay record](norm-coordinate-k3-attachments-replay.json). The source
hash and unchanged protected-target hash are recorded there. There is
no numerical rank inference, bounded-search nonexistence claim, Lean
compilation, or target-verifier claim in this checkpoint.

The D4 resolution uses Miles Reid,
[*The Du Val singularities An, Dn, E6, E7, E8*, section 1.3](https://mreid.warwick.ac.uk/surf/more/DuVal.pdf).
The elliptic-pencil invariants and fiber terminology are inherited
from the preceding checkpoint, which credits Fisher and Schutt--Shioda.
The cyclic quotient resolutions above also have the explicit elementary
models described here. The chart calculations and analysis were carried
out with OpenAI Codex assistance for `hodgepodgeconjecture`.
