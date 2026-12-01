# A toric bridge at the finite exceptional-curve pole

Research checkpoint, 2026-12-01. This addresses the point
lambda=1/9, eta=3, nu=infinity in
[the genus-four exceptional curve](norm-xy-exception-curve.md).
An exact chart identifies the new crossing with the toric surface
hn=s3. Its exchange threefold has a crepant resolution after a
cyclic cover, and all 36 final forms extend through the crossing.
The finite nonzero-E part of the new rational exceptional component
is also controlled. Its ends E=0 and infinity remain to be examined.

This is a local pole-audit result, not the global residue theorem,
a target Gysin calculation, or a Lean HasCertificate proof.

## 1. The chart and its exact toric relation

Continue with (X,x,y,a,b)=(X0,X1,Y0,Y1,Y2), k=5/7, and the original
norm polynomial C and exchange polynomial beta. In the preceding
zero chart, the coefficient N_old=V*nu has a pole here. Set

\[
h=1/N_{\mathrm{old}},\qquad n=s^3/h,\qquad hn=s^3.
\]

The new polynomial line coordinates and norm quadratic are

\[
\begin{aligned}
X&=s^5\tau ES+s^{10}\tau^2nGT,\\
x&=s^{31}\tau^5n^3HS+(r+s^{39}\tau^6n^3Q)T,\\
y&=T,\qquad a=sS+s^9\tau T,\qquad b=S,\\
u&=(V+s^{39}\tau^6n^3U)S^2+s^8\tau MST+s^{13}\tau^2nT^2.
\end{aligned}
\]

Use the etale root V3=1+s6+s30*tau6*E6. The seven coefficients of
u3-C are divisible, in the toric ring, by the monomials with
(s,tau,n) exponents

\[
(39,6,3),(8,1,0),(13,2,1),(21,3,1),
(26,4,2),(31,5,3),(39,6,3).
\]

If a coefficient lacks an n factor, the exact division uses s3=hn.
The script checks every remainder in that binomial quotient ring.
At s=h=n=0 the seven divided equations are

\[
\begin{aligned}
&3V^2U-kEH,\qquad 3V^2M-krE,\qquad 3V^2-krG,\\
&6VM-3krG-3kr\tau E^2G,\\
&3V-3kr\tau EG^2,\\
&-6r^5H-kr\tau G^3,\qquad 1-6r^5Q-kr\tau G^3.
\end{aligned}
\]

Their solution at the desired crossing is

\[
E=\frac{9V^3}{kr},\quad \tau=\frac{k^2r^2}{81V^6},\quad
M=3V,\quad G=\frac{3V^2}{kr},
\]

\[
H=-\frac1{18r^5},\quad Q=\frac1{9r^5},\quad
U=-\frac1{6r^6V^2},\qquad V^3=1.
\]

The normal Jacobian in (U,M,G,E,tau,H,Q) is
78732*V10*r10, a unit. The auxiliary root equation contributes the
additional unit 3V2. The completed local parameter model is therefore
etale over hn=s3. On the dense open where s and n are nonzero, the
original line coefficients recover all chart variables, so this is
a birational chart of the actual incidence, not a substituted target.

The s3 rescaling is forced by the previously subleading quadratic
term X0 squared times Y0*Y1*Y2 squared. As nu grows, that term reaches
the leading equations. Simply completing the old genus-four curve
while keeping its generic transverse model would miss this component.

## 2. The new exceptional component is rational

On s=h=0, use E as parameter. The divided equations give

\[
\tau=\frac{kr}{9V^3E},\quad M=\frac{krE}{3V^2},\quad
G=\frac{3V^2}{kr},\quad
n=\frac{kr^2E^2-9rV^3E}{V^2},
\]

\[
H=-\frac{V^3}{2kr^6E},\quad
Q=\frac{1-3V^3/(krE)}{6r^5},\quad U=-\frac{V}{6r^6}.
\]

The curve Jacobian, using n rather than E among the dependent
variables, is -8748*V9*r9. Thus the curve is smooth for every finite
E nonzero, including the critical point of its projection to n.
It is a rational component with the ends E=0 and E=infinity omitted.
At E=9V3/(kr), n=0 and it meets the old component through the toric
crossing above. We do not identify its two ends with earlier omitted
points without further charts.

## 3. The actual differential factor

The ambient coordinate Jacobian is

\[
-s^{154}\tau^{23}n^{10}.
\]

The product of the seven incidence monomials is
s177*tau27*n13. Let eta_A2 denote the dualizing generator
ds wedge dn/n of hn=s3. Passing from ds wedge dn to eta_A2 adds
one n factor. Thus the original norm canonical form is, up to a unit,

\[
-s^{-23}\tau^{-4}n^{-2}\,\eta_{A_2}.
\]

Use the cyclic cover

\[
h=A^3,\quad n=B^3,\quad s=AB,
\qquad (A,B)\mapsto(\omega A,\omega^2B).
\]

Then eta_A2 pulls back to 3*dA wedge dB. The apparent coefficient
pole of the full canonical three-form is A^-23*B^-29, times a unit;
tau is a unit near this crossing. The exact polynomial section
valuations show that the final two sets of eighteen forms have
minimum remaining coefficient orders

\[
(17,14)\quad\hbox{and}\quad(9,9)
\]

in (A,B). This uses the final -d6 corner replacements from the generic
checkpoint. Every pulled-back coefficient is therefore holomorphic.
The following resolution argument checks that the canonical generator
itself also extends; coefficient orders alone would not establish that.

## 4. A crepant resolution of the covered exchange

The exchange polynomial is z3-3u*z+beta. On the cover, put V0=V at
the center. Since V-V0 is divisible by s6 in the etale root ring,
the complete equation has the form

\[
z^3-3V_0S^2z+krABS+R(A,B,S,z)=0,
\]

where R is divisible by A6*B6 and has total ordinary degree at least
15. These statements are checked on the full original polynomial,
not inferred from just the tangent cone. The implicit coefficient
functions are holomorphic in the invariant base coordinates, so
they cannot reduce these divisibilities or orders.

The tangent cubic surface in P3 has exactly two singular points,
the A and B coordinate points. Indeed, its A and B derivatives are
krBS and krAS. If S is nonzero they force A=B=0, incompatible with
the remaining derivatives. If S=0 then z=0 and AB=0. Both remaining
points have surface type A2.

Blow up the threefold vertex. The discrepancy of the ordinary blowup
of a multiplicity-three hypersurface in four variables is
4-1-3=0. Away from the two singular cubic points the strict transform
is smooth. Near the A point, write A=q,B=qd,S=qc,z=qZ and divide
by q3. The exact equation becomes

\[
Z^3-3V_0c^2Z+krdc+q^{12}d^6R_1=0.
\]

The B chart has the same form. The critical section d=c=0 is exact,
the Hessian in (d,c) has determinant -(kr)2, and the restriction to
that section is Z3. The holomorphic Morse lemma with parameters
therefore identifies each chart with an A2 surface times the q line.
Their minimal surface resolutions are crepant. The covered threefold
thus has a crepant resolution near the whole exceptional cubic.

The cyclic action preserves both the full equation and the ambient
residue volume: its exponents on A,B are 1,2 and it fixes S,z. The
ordinary blowup is invariant, and the minimal A2 resolutions can be
chosen equivariantly. The extended canonical generator remains
invariant and nonvanishing on the resulting smooth cover.

At a fixed point the order-three tangent action consequently has
determinant one. Apart from the trivial action, its sorted exponents
are (0,1,2), (1,1,1), or (2,2,2). The first quotient is A2 times a
line. The other two give the same scalar quotient; the resolution
with exceptional P2 and normal bundle O_P2(-3) is crepant. Thus the
invariant holomorphic forms extend through a resolution downstairs
as well. This proves regularity of all 36 forms at the toric crossing.

## 5. Scope of the result

Away from n=0, the finite E component has smooth parameter surface:
hn=s3 solves for h and the curve Jacobian above is a unit. Its
exchange is again transversely A2. The same numerator divisibilities
give nonnegative orders there. Together with the covered resolution,
this controls every finite E nonzero on the new rational component,
including its crossing with the old genus-four component.

The two ends E=0 and infinity are not in these charts. They may
extract further components, and are not marked resolved. The other
omitted points of the genus-four and rational components, the other
cancellation-family endpoints, and possible singular lines outside
the displayed families also remain.

There is still no complete global pole theorem or residue/duality
calculation, and no Gysin result for the protected source. The target
Lean certificate remains unsolved.

## Reproduction and credit

```sh
python research/cyclic-triple-residual/norm_finite_pole_toric.py
```

The [report](norm-finite-pole-toric.json) records the exact binomial
divisions, unit Jacobians, rational component, residue conversion,
all 36 cover bounds, and the full exchange blowup checks. The source
reads the original instance unchanged. Its optional output path is
created exclusively.

The written extension argument uses the holomorphic Morse lemma
with parameters, adjunction under blowup, the crepant minimal
resolution of A2, and elementary cyclic quotient resolutions.
These classical constructions and the preceding project work are
credited in the earlier boundary notes; for rational double points,
see Looijenga's [Rational surfaces and singularities](https://webspace.science.uu.nl/~looij101/delpezzo.pdf).
The new toric chart and exact calculations were developed with
OpenAI Codex assistance for `hodgepodgeconjecture`. They are exact
symbolic checks and written geometry, not a new Lean proof or
protected verifier success.
