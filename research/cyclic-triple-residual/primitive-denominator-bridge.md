# A finite local test that controls bad denominators

Research checkpoint, 2026-11-30. OpenAI Codex for
`hodgepodgeconjecture`.

**Status:** a pole-degree bound and a local denominator argument reduce
characteristic-zero nonexactness of the scalar repair to a specific
finite-field jet coefficient. The decisive computation is reported below
when completed. This is research mathematics and exact arithmetic, not a
Lean theorem or a certificate for the protected target.

## Local denominator lemma

Let R be a complete unramified mixed-characteristic DVR, with uniformizer
p, fraction field k, and algebraically closed residue field kappa. Let
U be an integral smooth affine curve over R, with integral special fiber.
Suppose t is an etale local coordinate at a section through a smooth
special-fiber point, so its completed local ring is R[[t]]. Write E and
E_bar for the generic and special function fields. Let omega be a regular
relative differential on U, and write

\[
\omega=\sum_{n\ge0}f_n t^n\,dt,\qquad f_n\in R.
\]

Assume every rational primitive under consideration has total pole degree
at most M on the smooth projective generic curve. Then

\[
\boxed{p^r>M\quad\Longrightarrow\quad
       f_{p^r-1}\equiv0\pmod p\text{ whenever }\omega=dg.}
\]

Only the smooth affine neighborhood is needed. There is no hypothesis of
good reduction of a proper compactification, nor a bound on individual
special-fiber pole multiplicities.

### Proof

If dg is regular on the smooth characteristic-zero affine curve, g has
no poles there: a pole of order m would give a differential pole of order
m+1. Thus g belongs to the generic affine coordinate ring A[1/p]. After
subtracting a constant if necessary, choose the least m>=0 with
h=p^m g in A. If m>0 and the reduction of h is constant, subtract its lift
from h. Since A/pA is integral, this makes h divisible by p in A and
reduces m by one. Repeating terminates. We therefore either have m=0,
or h_bar is a nonconstant function on the special curve.

In the latter case write h=sum h_n t^n. The identity dh=p^m omega gives
n h_n=p^m f_(n-1). Since h_n and f_n are integral, the reduction h_bar
contains only powers of t divisible by p^m. It follows that

\[
\bar h\in\bar E^{p^m}.
\]

For completeness, over the perfect constant field kappa a one-variable
function field has kernel of d/dt equal to E_bar^p. Indeed, E_bar is finite
separable over kappa(t), Frobenius gives [E_bar:E_bar^p]=p, and the kernel
contains E_bar^p but not t. Thus a function whose
Laurent expansion contains only powers divisible by p is a p-th power in
E_bar. Taking its unique Laurent-series p-th root and repeating proves the
displayed assertion for p^m. The residue field is algebraically closed
only to simplify constants; perfect constants and suitable constant
extensions suffice.

Now compare degrees without assuming good proper reduction. The vertical
valuation of E has residue field E_bar. On k(h) it restricts to the Gauss
valuation, because h_bar is transcendental over kappa. Its residue field
there is kappa(h_bar). The fundamental inequality for finite extensions
of valued fields gives

\[
[\bar E:\kappa(\bar h)]\le [E:k(h)]=\deg(g).
\]

On the other hand, a nonconstant p^m-th power on a curve over perfect
constants defines a map of degree at least p^m. Consequently

\[
p^m\le\deg(g)\le M.
\]

If f_(p^r-1) is a unit, the coefficient of t^(p^r) in any local primitive
is f_(p^r-1)/p^r, of valuation -r. Subtracting a constant does not change
it. Therefore m>=r. The two inequalities force p^r<=M, proving the lemma.
If m=0, the same coefficient immediately rules out a unit f_(p^r-1).

The valuation inequality used here is
[Stacks Project, Lemma 15.113.2](https://stacks.math.columbia.edu/tag/09E5).
Its residue-degree inequality suffices; equality and absence of defect
are not required.

### Why the strict degree threshold matters

The counterexample to naive reduction survives at precisely the expected
degree. For N=p^r,

\[
g=\frac{1}{p^r(1-t^N)},\qquad
dg=\frac{t^{N-1}}{(1-t^N)^2}\,dt.
\]

The differential is integral and has coefficient one at t^(p^r-1), but
g has degree p^r and denominator valuation -r. This is compatible with
the lemma: equality p^r=M does not give an obstruction. In contrast,
dt/(1-t) has coefficient one at every such index, and so cannot have a
rational primitive of any finite degree. The lemma supplies the finite
stopping rule when an a priori degree bound is available.

## Bounding the degree without computing normalization

Use the exact K-projection from `endpoint-exactness-obstruction.md`.
The affine curve has nine coordinates
(K,a,b,c,d,e,f,L,z) and eight equations. H=det(J) is nonzero on the chosen
chart, and omega=P/H^3 dK. The normalization is used only to reason about
orders; it need not be calculated.

Assign positive integer weights w_i to the nine coordinates. Suppose
the weighted degrees of the equations are d_1,...,d_8, those of H and P
are bounded by h and n, and the weight of K is s. Set

\[
\ell=\max(n+s,3h),\qquad W=\prod_i w_i.
\]

Then every rational primitive has pole degree bounded by

\[
\boxed{\deg(g)\le\ell\,\frac{\prod_j d_j}{W}.}
\]

Here is an elementary way to justify the weighted bound without assuming
that a weighted projective closure is smooth or a complete intersection.
Replace each coordinate x_i by y_i^(w_i). Over characteristic zero, on
the torus where all coordinates are nonzero, this is a finite etale cover
of degree W. All nine coordinate functions are generically nonzero on
the selected original component; the existing nonzero-coordinate unit
point and incidence-component argument give this condition. The inverse
image of the selected curve has components C_j mapping to it with total
degree W. Their generic points are isolated one-dimensional components
of the pulled-back eight-equation system.

A generic affine hyperplane cuts these components transversely away from
the coordinate boundaries and infinity. Each intersection point is an
isolated zero of the eight pulled-back equations and the linear equation.
The affine isolated-zero Bezout inequality therefore gives
sum deg(C_j)<=product d_j. This use of Bezout allows other components at
infinity or elsewhere; it does not assume that the homogenized system is
an everywhere proper complete intersection. One exposition of the
isolated-zero formulation is the
[Sudan--Yuen lecture notes, page 2](https://people.csail.mit.edu/madhu/ST12/scribe/lect20.pdf).

On the normalization of each projective C_j, let D_infinity be its
hyperplane divisor. The pulled-back H and P have ordinary degrees at
most h and n, and K has degree s. At finite points, if dg=omega,
H^3 g has no poles. At infinity, if g has a pole, comparison with
dg=(P/H^3)dK gives ord(H^3 g)>=-(n+s)ord(D_infinity). If g is regular
there, instead ord(H^3 g)>=-3h ord(D_infinity). Hence

\[
\operatorname{div}(g)+\ell D_\infty+3\operatorname{div}(H)\ge0.
\]

The divisor following div(g) is effective: at finite points H is regular,
and at infinity ell>=3h. Its degree is ell deg(C_j), since div(H) has
degree zero. Thus deg(g pulled back to C_j)<=ell deg(C_j). Summing over
the cover components and using multiplication of map degrees proves the
boxed inequality.

## Numerical bound for the fixed repair differential

`primitive_degree_bound.py` computes conservative determinant bounds by
maximum-weight permutation terms, using a subset dynamic program. It
also checks that the numerator recipe has no explicit delta dependence
apart from the implicit vector fields. No cancellation is presumed.

The useful weights are

| Coordinate | K | a | b | c | d | e | f | L | z |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Weight | 3 | 5 | 5 | 5 | 11 | 13 | 15 | 3 | 9 |

They give equation degrees
(18,20,22,24,26,28,30,48), h=150, n=405, and ell=450.
The cover degree is 21,718,125 and the product of equation degrees is
199,264,665,600. Therefore

\[
\boxed{M=4,128,768.}
\]

For comparison, the earlier ordinary bound is 108,615,168. Equal endpoint
and direction weights already give 4,727,808. The chosen weights minimize
the bound within the explicitly tested small grid; no global optimization
claim is made. The bound is conservative and includes all normalized
branches and all possible rational primitives of this differential.

## Applying the local lemma to the generic two-parameter curve

The test point at p=13 is

\[
(\xi,\delta,K)=(4,9,1),\qquad
(a,b,c,d,e,f,L,z)=(10,8,7,9,4,10,2,1).
\]

All eight equations vanish, det(J)=2, det(T)=3, and rho_K=5 modulo 13.
Xi and delta are nonzero as well. This is only a good local chart; known
bad boundary behavior at 13 is not being discarded or reclassified.
`denominator_probe_seed.py` constructs and verifies the point directly
from the exact fixed-target square-root recurrence.

To retain the generic parameters, take kappa to be an algebraic closure
of F_13(xi,delta), and R its Witt DVR. Choose lifts of xi and delta in R.
Their residues are algebraically independent, so the lifts are
algebraically independent in characteristic zero. The unit-Jacobian
point above lies on an etale component of the K=1 fiber dominating the
(xi,delta)-plane. Its generic point embeds into kappa and lifts by Hensel's
lemma over R. Thus the generic repair curve has the required smooth local
model over R, with parameter t=K-1.

Localize to the integral smooth affine component and remove other
special-fiber components if necessary. The repair differential is regular
there: its displayed denominators, including xi and H, are units. Every
rational primitive on the generic curve is regular on this affine open
by the characteristic-zero pole argument. Thus it has bounded p-adic
denominators there, exactly as required in the local lemma. The degree
bound is preserved under extension of constants and restriction to a
geometric component. The earlier selected-incidence-component argument
identifies the characteristic-zero chart being tested.

The Taylor coefficients of omega at K=1 are algebraic functions of the
center coordinates, obtained by implicit lifting with unit Jacobians.
A nonzero value at the displayed finite point proves the corresponding
generic coefficient is nonzero. This is the justification for using a
finite specialization to detect the generic coefficient; it does not
assume a putative primitive specializes at xi=4 and delta=9.

Since

\[
13^5=371,293<M<13^6=4,826,809,
\]

a nonzero coefficient at t^(4,826,808) proves characteristic-zero
nonexactness of the scalar repair. Lesser-depth nonzero coefficients do
not meet this stopping rule.

## Computation and independent checks

`endpoint_deep_jet.py` uses Newton lifting and LU solves over truncated
FLINT series. Every implicit equation is checked after every lift, and
each of its five final linear solves is verified against the original
Jacobian. It avoids storing long series for a full incidence Hessian.

It also uses another expression for the differential. Let
v_xi=-J^(-1)F_xi, v_delta=-J^(-1)F_delta, and
s=J^(-1)(A_src,0). The last two components of these vectors correspond
to L,z. The matching endpoint motion with V(K)=0 is (-s_L,-s_z): subtract
the deformed-incidence motion at fixed (xi,delta,K) from the original
source motion at fixed endpoints. Therefore

\[
\begin{aligned}
\rho_K&=(v_\xi)_L(v_\delta)_z-(v_\delta)_L(v_\xi)_z,\\
\omega_K/dK&=\rho_K K^3/(2\xi^3)
 +(v_\delta)_z D_\xi s_L-(v_\xi)_z D_\delta s_L\\
&\quad -(v_\delta)_L D_\xi s_z+(v_\xi)_L D_\delta s_z.
\end{aligned}
\]

Mixed derivatives solve
J D_p s=D_p(A_src,0)-(D_p J)s. This expression agrees with the previously
independently verified p=1009 calculation, including its obstruction 767
and the first eight coefficients. At p=13 the first five coefficients
at indices 13^r-1, r=1,...,5, are (5,11,7,1,3). The fifth-depth run used
about 552 MiB peak resident memory and 121 seconds on the local machine.
`independent_deep_seed_check.py` also runs both earlier expressions at the
new p=13 seed and compares them to the new method. These are exact modular
checks, not numerical approximations.

Run, with SymPy and python-flint 0.9.0:

```sh
python3 research/cyclic-triple-residual/primitive_degree_bound.py
python3 research/cyclic-triple-residual/denominator_probe_seed.py
python3 research/cyclic-triple-residual/endpoint_deep_jet.py --power 4 --output /tmp/deep-jet-13-power4.json
python3 research/cyclic-triple-residual/endpoint_deep_jet.py --power 6 --memory-gib 7 --output /tmp/deep-jet-13-power6.json
```

The larger run must finish all checks and produce a nonzero final
coefficient before the stopping rule can be invoked. No timeout or lower
precision result substitutes for that calculation.

## Scope and attribution

This concerns the source-matching scalar repair, which is a sufficient
construction for the protected certificate, not a necessary condition for
all currents. Rejecting this construction would motivate a return to the
unrestricted current or a different correspondence; it would not prove
that `HodgeComputer.HasCertificate` is false.

The argument uses standard curve pole orders, characteristic-p function
fields and Cartier theory, the valuation fundamental inequality, and
affine Bezout. The exact incidence model and companion free-line seed
build on `rbajaj5`'s work credited in earlier checkpoints. SymPy and FLINT
provide the symbolic and exact finite-field arithmetic. This checkpoint
and its computational implementation were prepared by OpenAI Codex.

Only new research files are added. No existing file, discussion comment,
PR, or protected target is changed.
