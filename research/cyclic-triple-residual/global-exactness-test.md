# A complete finite criterion for the repair differential

Research checkpoint, 2026-11-30, by OpenAI Codex for
`hodgepodgeconjecture`.

**Status: the global criterion and a sufficient pole bound are established;
the normalization, Riemann--Roch basis, and final linear solve have not
been computed. There is no exactness or nonexactness verdict.**

This checkpoint changes the computational target from extending the
boundary list to a global calculation. The source remains the protected
X0^3 Y0^3, and the curve remains the source-matching curve with xi and
Delta fixed. This is still a sufficient construction for the certificate,
not a necessary condition for every possible three-component current.

## An explicit smooth affine model

Work over k=Q(xi,delta), with xi and delta algebraically independent.
Write beta=b/c for the ratio of the old X0 and Y2 slopes, and substitute
b=beta*c into the original incidence chart
\[
Y_0=\xi+at,\quad X_0=K+\beta ct,\quad X_1=1,\quad
Y_1=t,\quad Y_2=L+ct,\quad Z=z+dt+et^2+ft^3.
\]
Let Q0,...,Q6 be the coefficients of 7H on this line. Set
\[
F=(Q_0,\ldots,Q_6,\operatorname{disc}(Z)-\delta),\qquad
u=(a,c,d,e,f,K,L,z),\qquad J=\partial F/\partial u.
\]
The symbol d in u is a cubic coefficient; it is unrelated to an exterior
derivative. Let T be the original seven-by-seven incidence Jacobian in
(xi,a,b,c,d,e,f), differentiated **before** replacing b by beta*c. Put
\[
H_J=\det J,\qquad T_0=\det T.
\]
These notations avoid confusing the determinant H_J with the original
weighted hypersurface H.

The ring for the affine de Rham test is
\[
A=k[\beta,u,1/(cH_JT_0)]/(F).
\]
Inverting c retains the actual beta=b/c chart. Inverting T0 restricts to
the endpoint-etale incidence component identified by the earlier generic
irreducibility argument. Inverting H_J makes this a smooth affine curve,
etale over an open part of the beta-line. In particular its differential
module is free with basis d beta.

The full polynomial equations, matrices, and source vector are exported
in `global-exactness-model.json`. A unit-denominator point is verified
modulo 1009 at
\[
(\xi,a,b,c,d,e,f,K,k_1,L,z)
=(1,100,474,850,196,649,785,1,1,2,804).
\]
Here (xi,delta,beta)=(1,469,492), c=850, T0=265, and H_J=458.
The unit Jacobian gives a smooth characteristic-zero lift, so the chart
is genuinely nonempty. This check is not itself an exactness test.

## The differential is bound to the actual source

For p=xi,delta,beta, differentiation on the incidence field is
\[
D_p=\partial_p-(J^{-1}F_p)\mathbin{\cdot}\partial_u.
\]
Let A_src be the seven coefficients of
7(K+beta*c*t)^3(xi+a*t)^3. Let q be the dependent-variable gradient of
the cubic discriminant in the original seven variables, and set
\[
S=q\operatorname{adj}(T)A_{\rm src}.
\]
The source variation at fixed endpoints is Delta_s=S/T0.
The endpoint volume density in the new coordinates is
\[
dK\wedge dL\wedge dz=\rho\,d\xi\wedge d\delta\wedge d\beta,
\qquad \rho=cT_0/H_J.
\]
The sign and factor c follow either by expanding the augmented Jacobian
for Q,xi,Delta,beta, or by changing b=beta*c and taking its determinant.
Thus the repair differential is exactly
\[
\boxed{\omega=\left[
\rho\frac{K^3}{2\xi^3}
-D_\xi\left(\rho\frac{K^3}{6\xi^2}\right)
-D_\delta\left(\frac{cS}{H_J}\right)
\right]d\beta.}
\]
The T0 denominator in the source cancels from rho*Delta_s. No ordinary
trace, changed character, or altered source has been substituted.

`global_exactness_binding.py` checks this expression independently at the
point above. One route differentiates J, T, and the source vector in the
new coordinates. The other computes the matching endpoint motion and its
divergence directly from the original incidence Hessians. Both give
omega/d beta=82 modulo 1009. The density is 483, the motion divergence is
720, and the required divergence is 505. A nonzero differential value
is not an obstruction: an exact differential can be nonzero.

## Why a dense affine open suffices

Suppose g is rational on the normalization of this curve. In characteristic
zero, a pole of g of order m>0 gives a pole of dg of order m+1. Hence, if
dg=omega and omega is regular on Spec(A), g has no pole there. Since A is
a normal affine curve ring, g belongs to A.

Consequently
\[
\omega=dg\text{ in the function field}
\quad\Longleftrightarrow\quad
[\omega]=0\text{ in }H^1_{\rm dR}(A/k)=A/D_\beta(A).
\]
This is a complete criterion. Removing extra points to make the chart
smooth does not turn an inexact rational differential into an exact one.
A primitive found on this chart is an identity in the actual function
field and therefore transports back to the current construction.

The quotient A/D_beta(A) is a quotient of k-vector spaces, **not an ideal
quotient**. In particular D_beta(beta)=1 does not imply all differentials
are exact. An implementation replacing D_beta(A) by the ideal it generates
would incorrectly return zero cohomology. For example dx/x on the punctured
line has a nonzero residue even though 1 is a derivative in its ring.

Algebraic de Rham cohomology of this smooth affine curve is finite
dimensional. Flat extension of the constant field preserves this zero-class
test, so the rational coefficient model is compatible with the intended
complex coefficient field. The theorem uses the selected incidence
component; a raw unsaturated system or an unrelated component cannot be
substituted for it.

## An explicit complete Riemann--Roch bound

A second version gives a concrete finite search space. Treat beta and the
eight u variables as affine polynomial coordinates; xi and delta belong
to the coefficient field. Determinants and the implicit-derivative formula
give
\[
\omega=\frac{P}{H_J^3}\,d\beta,
\qquad \deg H_J\le47,\quad\deg P\le138.
\]
The numerator P is specified by the determinant and derivative recipe
above; it need not be densely expanded to justify these bounds.
`global_pole_bound.py` computes conservative determinant-degree bounds
by maximizing over nonzero permutation terms. Its additional bounds are
\[
\deg T_0\le34,\quad\deg S\le43,\quad
\deg(cT_0K^3)\le38,\quad\deg(cS)\le44.
\]
The largest Cramer numerator degrees for D_xi(u) and D_delta(u) are 49
and 44. A quotient-rule derivative of a polynomial numerator divided by
H_J has denominator at most H_J^3. These bounds give the stated 138.
Cancellations can lower the degrees; none is assumed.

Let C be the normalization of the projective closure of the selected
affine component, and let D_infinity be the pullback of its hyperplane
at infinity. Every affine coordinate has pole divisor bounded by
D_infinity. If g is any rational primitive, then
\[
\boxed{H_J^3g\in L(141D_\infty).}
\]
Here is the pole proof, which includes all branches whether enumerated
or not.

At a finite point, P, H_J and beta are regular. If g has a pole, comparing
orders in dg=(P/H_J^3)d beta gives
ord(H_J^3g)>=1. If g is regular, H_J^3g is also regular. Thus this product
has no finite poles on the normalization, including over singular points
of the original affine presentation.

At an infinite point let n=ord(D_infinity)>0. Then
\[
\operatorname{ord}P\ge-138n,\quad
\operatorname{ord}H_J\ge-47n,\quad
\operatorname{ord}(d\beta)\ge-n-1.
\]
If g has a pole, differentiating it and using the displayed identity gives
ord(H_J^3g)>=-139n. If g is regular at this point, instead
ord(H_J^3g)>=-141n. Both cases give the claimed bound.

Therefore, with h in the **full** Riemann--Roch space L(141 D_infinity),
the complete finite test is
\[
\boxed{H_JD_\beta(h)-3hD_\beta(H_J)=P H_J.}
\]
It is linear over k in h. A solution gives g=h/H_J^3. Conversely, every
rational primitive supplies a member of this space solving the equation.
The equality is tested in the function field, so any holomorphic remainder
is included automatically; matching principal parts alone is not used.

This bound includes unclassified branches automatically. The earlier
396-branch calculations can sharpen candidate conditions or check a
reconstructed primitive, provided motion-chart transitions are included.
They are no longer prerequisites for listing every pole by hand.

This is a sufficient bound, not a dimension estimate or a claim that the
linear system is small. The space must be computed on the normalization.
Ambient polynomials of degree at most 141 need not span it. Failure of
such a smaller polynomial ansatz would not answer this complete test.

## Computation performed and the remaining bottleneck

The model and independent differential binding checks passed. The finite
bound has been proved as above. The following operations are still missing:

1. Construct the selected characteristic-zero function field or normalized
   curve over Q(xi,delta) in a form suitable for global computations.
2. Compute a complete basis of L(141 D_infinity), preferably using sharper
   actual pole orders to reduce its size, or compute the affine de Rham
   class directly with an equivalent complete algorithm.
3. Solve the displayed equation and verify the resulting function-field
   identity, or obtain a certified nonzero class.

Two preliminary projection probes at (xi,delta,beta)=(1,469,492) over
F1009 timed out after 60 and 240 seconds. The longer run used approximately
1.34 GiB peak resident memory and two local threads; it was still processing
degree-10 F4 matrices. Neither run produced a certified projection degree.
Those two runs invert c only and do not implement the full determinant
localizations. A third run omitted the inverse variable and timed out at
120 seconds, using approximately 1.00 GiB peak resident memory while
processing degree-11 matrices. It applies no localization. Even a completed
raw basis would require further checks. These probes measure the first
elimination step; they do not decide exactness.

The documented software interfaces also require care. The
[Sage function-field overview](https://doc.sagemath.org/html/en/reference/function_fields/index.html)
provides advanced Riemann--Roch computations over finite fields, number
fields, and the algebraic closure of Q; the present two-parameter
coefficient field lies outside that documented advanced-computation scope.
Singular's documented
[deRhamCohom](https://www.singular.uni-kl.de/Manual/latest/sing_582.htm)
computes top cohomology of a hypersurface complement. Feeding it the product
of our equations would compute a different variety. An appropriate backend
or an explicit reduction to its supported input is still required.

The timeouts are not a mathematical obstruction. No conclusion from a
single modular specialization is being promoted to characteristic zero.
No complete global test has finished, and no rational primitive is known.

## Reproduction and attribution

```sh
python3 research/cyclic-triple-residual/global_exactness_model.py
python3 research/cyclic-triple-residual/global_exactness_binding.py
python3 research/cyclic-triple-residual/global_pole_bound.py
python3 research/cyclic-triple-residual/global_projection_probe.py --msolve /path/to/msolve --directory /tmp/global-probe --seconds 60 --output /tmp/global-probe.json
```

The probe uses msolve 0.11.0 with exact sparse linear algebra, two threads,
and a 3 GiB address-space limit. It uses an explicit inverse variable for c
unless `--no-c-inverse` is passed. Its
JSON reports retain the input hash, solver settings, and bounded log tail.
The recipes and checks use the fixed incidence and source constructions
credited in README.md, including the accepted companion seed due to
`rbajaj5`. The global arguments use standard algebraic de Rham theory,
normalization, Riemann--Roch, and the elementary pole order of a derivative.
msolve is due to J. Berthomieu, C. Eder, and M. Safey El Din.

Only research additions are made. No protected file, discussion post,
PR, or Lean target theorem is changed.
