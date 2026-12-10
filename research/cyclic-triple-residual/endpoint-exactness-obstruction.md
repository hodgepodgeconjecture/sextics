# Endpoint projection and a modular exactness obstruction

Research checkpoint, 2026-11-30. OpenAI Codex for
`hodgepodgeconjecture`.

**Result:** the actual source-matching repair differential is not exact
on the characteristic-1009 curve component through the verified point
below. The same computation detects a nonzero rational differential
operator on the dominating characteristic-1009 incidence component.
This is an exact finite-field computation with two independently derived
expressions for the differential. It is **not** a characteristic-zero
nonexactness proof, a Lean proof, or a target certificate.

The normalized characteristic-zero function field and its full
Riemann--Roch calculation remain uncomputed. A local obstruction in
positive characteristic bypasses that computation for the modular question.

## The calculation that bypasses normalization

Use the endpoint K as the curve coordinate, keeping xi and delta fixed.
At p=1009 choose

\[
(\xi,\delta,K)=(1,469,1),\qquad
(a,b,c,d,e,f,L,z)=(100,474,850,196,649,785,2,804).
\]

The projection Jacobian has determinant 890 and the original incidence
Jacobian has determinant 265. Both are units. Consequently there is a
unique formal branch with K=1+t through this point, and the source and
repair differential are regular along its formal neighborhood.

Newton lifting constructs all eight unknowns modulo t^1009. The defining
equations vanish to this precision; all series matrix inverses are
checked by multiplication. The differential is

\[
\omega_K=(850+428t+995t^2+163t^3+389t^4+945t^5
                 +262t^6+600t^7+\cdots+767t^{1008})\,dt
                 \pmod {t^{1009}dt}.
\]

For every Laurent series g in characteristic p, the coefficient of
t^(p-1) dt in dg is p times the coefficient of t^p in g, hence zero.
The nonzero value 767 therefore proves that this differential has no
rational primitive on the specialized component through the point.
Possible poles of g do not evade this argument: Laurent differentiation
has the same coefficient rule for negative powers as well.

There is also a generic modular conclusion. On the open incidence
component where the projection Jacobian is invertible, let D_K be the
derivation fixing xi and delta and sending K to one. Its function field
is finite separable over F_p(xi,delta,K). In characteristic p, D_K^p is
a derivation. It vanishes on this base field and therefore on its finite
separable extension. Thus exactness of f dK requires

\[
D_K^{p-1}f=0.
\]

At the point above this rational function evaluates to

\[
(1008)!\,767=-767=242\pmod {1009},
\]

which is nonzero. Its denominators are units at the point. The component
through this etale point dominates the parameter space, so the nonzero
evaluation proves nonexactness on that generic characteristic-p component
as well. No assertion about every component of the modular incidence
scheme is needed or made.

Two expressions give exactly the same 1009 coefficients:

1. The determinant-density formula below, differentiated with the implicit
   Jacobian in the K projection.
2. The endpoint motion with V(K)=0, differentiated directly using the
   original seven incidence equations and their Hessians to compute
   rho_K times (K^3/(2 xi^3) minus div V).

The second expression does not differentiate det(J), det(T), or rho_K.
Additional checks verify the full series coordinate-volume identity,
the actual source variation xi_s=K^3/(6 xi^2), and known exact and
logarithmic differentials. The reproducible series hash is recorded in
`endpoint-cartier-probe.json`. These are computational checks using
SymPy and FLINT, not Lean kernel verification.

## Why this does not yet answer the characteristic-zero question

Reduction of exactness can fail when a primitive has a denominator
divisible by p. The elementary example

\[
d(x^p/p)=x^{p-1}dx
\]

is exact in characteristic zero but has the same kind of nonzero modular
obstruction. Therefore the value 767 alone must not be promoted to
nonexactness over Q(xi,delta), let alone failure of the protected target.
It does rule out a primitive that reduces to a rational primitive on this
modular component. A characteristic-zero primitive, if it exists, must
evade that reduction.

A useful sufficient bridge can be stated precisely. Let a smooth proper
geometrically connected curve over a mixed-characteristic DVR with
uniformizer p carry an effective relative Cartier divisor E, with no
vertical component. Suppose omega has an integral meromorphic extension,
every characteristic-zero primitive can be chosen in H^0(O(E)) after
passing to the fraction field, and every coefficient of E on the special
fiber is strictly less than p. Then any such primitive is integral after
subtracting a constant, and its derivative reduces to an exact differential.

Here is the argument. Multiply a primitive by the smallest power p^m
needed to extend it as a section of O(E), allowing subtraction of constants.
If m>0, its reduction has zero derivative and hence is a p-th power in
the special-fiber function field (the residue field is taken perfect).
Every pole order of that reduction is therefore divisible by p. The
strict bound from E rules out all poles, making the reduction constant
on the proper geometrically connected curve. Subtract a lift of the
constant and divide by p, contradicting minimality. Thus m=0. The
integral identity dg=omega reduces, contradicting the modular obstruction.

**The hypotheses of this bridge have not been established for our curve.**
In particular we have not constructed a smooth proper model at 1009,
controlled collisions of its boundary points, or bounded all special-fiber
pole multiplicities below 1009. The earlier Riemann--Roch multiplier
is not itself such a multiplicity bound. These missing checks are now a
concrete alternative to computing a complete Riemann--Roch basis.
For the generic two-parameter problem, the model and reduction argument
would have to be made over the appropriate DVR with parameters retained
(and, when using the stated perfect-residue version, an appropriate
constant-field extension). The numerical fiber alone does not supply it.

Even a characteristic-zero nonexactness proof would reject only the
source-matching scalar repair construction. This construction is sufficient
for a certificate, not necessary for all three-component currents.

## The endpoint projection and its exact transition

The fixed line is

\[
Y_0=\xi+at,\quad X_0=K+bt,\quad X_1=1,\quad
Y_1=t,\quad Y_2=L+ct,\quad Z=z+dt+et^2+ft^3.
\]

Let Q0,...,Q6 be the seven coefficients of 7H, and set

\[
F=(Q_0,\ldots,Q_6,\operatorname{disc}(Z)-\delta),\quad
u=(a,b,c,d,e,f,L,z),\quad J=F_u.
\]

T is the original incidence Jacobian with dependent variables
(xi,a,b,c,d,e,f). Let A_src be the coefficients of
7(K+bt)^3(xi+at)^3, and let q be the dependent-variable gradient of
disc(Z). Write H_J=det(J) and S=q adj(T) A_src. Then

\[
\rho_K=-\frac{\det T}{H_J},\qquad
\omega_K=\left[
\rho_K\frac{K^3}{2\xi^3}
-D_\xi\left(\rho_K\frac{K^3}{6\xi^2}\right)
-D_\delta\left(-\frac{S}{H_J}\right)
\right]dK.
\]

Here dK wedge dL wedge dz equals rho_K dxi wedge ddelta wedge dK;
the last K denotes the chosen curve coordinate. For each parameter p,
D_p=partial_p-(J^(-1) F_p) dot partial_u. Source denominators det(T)
cancel from rho_K Delta_s, as in the beta projection.

If V_beta is the old matching motion and
W=grad(xi) cross grad(Delta) in endpoint coordinates, set

\[
h=-\rho_K V_\beta(K),\qquad V_K=V_\beta+hW.
\]

Since W(K)=1/rho_K, V_K(K)=0 and
omega_K=omega_beta-dh on the common chart. Exactness is unchanged. At the
test point rho_K=901, D_K(beta)=357, and h=187; the old beta-density 483
satisfies 483 times 357 = 901 modulo 1009.

Conservative determinant bounds in this embedding are
deg(H_J)<=32 and omega_K=P/H_J^3 dK with deg(P)<=96. The valuation
argument of `global-exactness-test.md` gives

\[
H_J^3g\in L(97D_\infty)
\]

for every rational primitive. This compactification differs from the
beta embedding: 97 versus 141 is not by itself a dimension comparison.
The full normalization and full Riemann--Roch space are still required
for that complete characteristic-zero linear test.

## Five-variable elimination and its measured limitation

Completing the square gives W=2Z+(5/7)B and W^2=D, where D is the
fixed sextic on the line. Write D_i for its coefficients, w=W(0),
and r=1/w. On w!=0, use the endpoint equation D_0 r^2=1 and reconstruct

\[
W_0=D_0r,\quad W_1=D_1r/2,\quad
W_2=D_2r/2-D_1^2r^3/8,\quad
W_3=D_3r/2-D_1D_2r^3/4+D_1^3r^5/16.
\]

The remaining square equations are
D_4-2W_1W_3-W_2^2=0, D_5-2W_2W_3=0, D_6-W_3^2=0.
Recover Z_i=(W_i-(5/7)B_i)/2 and impose disc(Z)=delta.
Together with the endpoint equation these are five equations in
(a,b,c,L,r). Because D_0r^2=1 makes r a unit, multiplying the discriminant
equation by r^2 does not change the scheme. No native solver saturation
is used. The square-root recurrence proves the chart isomorphism in
characteristic zero; the finite-field script additionally checks all
reconstruction identities and its unit fiber Jacobian.

This reduces the variable count but raises the degrees. At the verified
fiber the degrees are (8,15,18,21,23), with term counts
(3,305,670,1308,3026). Its Jacobian determinant is 891 modulo 1009.

Both new msolve probes used exact sparse linear algebra, two threads,
120 seconds, and a 3 GiB address-space limit:

| Presentation | Result | Peak resident memory |
| --- | --- | --- |
| Eight-variable K projection | Timeout | about 651 MiB |
| Five-variable inverse-square-root chart | Timeout | about 562 MiB |

Neither produced a completed basis. Neither timeout is a mathematical
obstruction. The second presentation explicitly removes w=0; the first
has no determinant localization. Any eventual raw basis would still
require component and localization checks.

The local obstruction calculation took about two seconds on this machine.
Additional paid compute is not justified by these runs: the modular
obstruction and its reduction hypotheses should be assessed first.

## Reproduction and attribution

From the repository root, with SymPy and python-flint 0.9.0 available:

```sh
python3 research/cyclic-triple-residual/endpoint_projection.py
python3 research/cyclic-triple-residual/endpoint_cartier_probe.py
python3 research/cyclic-triple-residual/endpoint_projection_probe.py --msolve /path/to/msolve --directory /tmp/endpoint-probe --seconds 120 --output /tmp/endpoint-probe.json
python3 research/cyclic-triple-residual/endpoint_inverse_model.py --msolve /path/to/msolve --directory /tmp/inverse-probe --seconds 120 --output /tmp/inverse-probe.json
```

The scripts reuse the exact fixed-target square-root model, source
binding, and incidence calculations in this research branch. The free-line
construction and companion seed are credited to `rbajaj5` in the earlier
checkpoints. The square-root recurrence, implicit differentiation,
Riemann--Roch pole argument, and characteristic-p derivative obstruction
are standard mathematics; the latter is the local form of the classical
Cartier exactness obstruction. Computation uses SymPy, FLINT through
python-flint, and msolve by J. Berthomieu, C. Eder, and M. Safey El Din.

All changes in this checkpoint are new research files. Existing target,
verifier, formal, and website files remain unchanged. No discussion post
or PR is made, and no Lean acceptance check is claimed for these research
calculations.
