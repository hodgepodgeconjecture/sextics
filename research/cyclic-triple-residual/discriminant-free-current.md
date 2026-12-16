# A partial primitive on the original sextic

Research checkpoint, 2026-11-30. This is an exact reduction of the fixed
`cyclic-triple-residual` source, not a certificate for it. The remaining
form is explicitly nonzero.

## Coordinates and the actual source

On `X0=1` write `(X1,Y0,Y1,Y2)=(x,y,a,b)` and `w=X2`. With k=5/7,

\[
F=w^6+\beta w^3+C,\qquad A=y^3,
\]

\[
\beta=k(1+ab+axy),\qquad
C=x^6+y^6+1+a^6+b^6+k(axy+ab^2y+a^3bx).
\]

The script reads the protected record and verifies this equality and q=1.
Let `dbase=dx wedge dy wedge da wedge db`. At fixed base the residue of
the q=1 source has representative

\[
\alpha=-\frac{A F_{ww}}{F_w^3}\,\mathrm{dbase}.
\]

This is the derivative of the simple residue volume for `F-s*A`. It is
the same representative used in the independently checked exchange trace.

## Two universal antiderivatives

Holding C fixed, the derivative in beta on the root field is

\[
D_\beta w=-\frac{w^3}{F_w}.
\]

Define

\[
T=-\frac{F_{ww}}{F_w^3},\qquad
P=-\frac1{3w^5(\beta+2w^3)},\qquad
Q=-\frac1{5w^5}.
\]

Then the following are exact rational identities:

\[
D_\beta Q=P,\qquad D_\beta P=T.
\]

They are more useful than a primitive on one numerical curve: they hold
universally for the sextic root, with both coefficient functions retained.

## An actual vector field on the fixed base

Put

\[
H=\beta_x C_y-\beta_y C_x
=\frac{5a}{49}\left(42(y^6-x^6)+5ab^2y-5a^3bx\right),
\]

\[
L=C_y\partial_x-C_x\partial_y,\qquad V=L/H.
\]

Thus `V(beta)=1`, `V(C)=0`, and `V(a)=V(b)=0`. Extend V to the sextic
function field by the displayed formula for V(w). It is a genuine
derivation of the fixed hypersurface, rather than a coefficient
derivative that forgets the relation `u^3=C`.

Its divergence relative to dbase is `-V(H)/H`. Write

\[
\delta(f)=V(f)-\frac{V(H)}H f.
\]

This includes the volume correction. Omitting it would give a wrong
current. If

\[
N=H L(A)-A L(H),
\]

then

\[
\delta A=\frac N{H^2},\qquad
\delta^2A=\frac{H L(N)-3N L(H)}{H^4}.
\]

## The exact partial current

Define the rational three-form

\[
\gamma=(A P-\delta(A)Q)\,\iota_V(\mathrm{dbase}).
\]

The product rule and the two universal antiderivatives give

\[
\boxed{
\alpha=d\gamma-\frac{\delta^2(A)}{5w^5}\,\mathrm{dbase}.}
\]

Both differentiations of A and the divergence of V are present. This is
an identity of rational differential forms on the original sextic; no
trace or conic incidence is needed to state it.

The remainder has no denominator `beta+2w^3`, hence no pole at the
quadratic-root discriminant away from the other displayed divisors.
Its possible poles are now confined to w=0 and H=0 on this affine chart.
The partial current itself still has the additional critical denominator.
This distinction matters when discussing support of the original class.

The remainder is not zero. At `(x,y,a,b)=(1,2,1,1)`,

\[
H=13255/49,\qquad
\delta^2(A)=811366385639684/246949934478005\ne0.
\]

Thus this is not a completed integration, and it does not establish that
the original class is supported on just the remainder's pole divisor.

## Independent comparison with the exchange connection

For `u=wv`, `z=w+v`, and `Delta=beta²-4u³`, use the trace-free basis
`E=(z,z²-2u)` from [the exchange-current calculation](norm-exchange-current.md).
The two profile columns are

\[
p=\begin{pmatrix}\beta/(3u^3\Delta)\\
(\beta^2-2u^3)/(3u^5\Delta)\end{pmatrix},\qquad
q=\begin{pmatrix}1/(5u^3)\\\beta/(5u^5)\end{pmatrix}.
\]

With the previously checked matrix M_beta,

\[
(\partial_\beta+M_\beta)p=c_0,\qquad
(\partial_\beta+M_\beta)q=p,
\]

where c0 is the transported source with A=J=1. Moreover

\[
E q=-\frac15(w^{-5}+v^{-5}).
\]

Consequently the one-root calculation and the two-component connection
give the same reduction. The script verifies both routes separately.

## What this suggests, and what it does not

This is a natural starting point for a rational-current search with
geometrically specified divisors. In homogeneous base variables let
`C7=7*C`, `B=beta/(5/7)`, and

\[
H_7=B_{X_1}(C_7)_{Y_0}-B_{Y_0}(C_7)_{X_1},\qquad
\Delta_7=25B^2-28C_7.
\]

The norm and critical divisors suggest conical denominators such as
`C7*H7`, `C7*Delta7`, or their full union. A fixed-denominator calculation
must include the complete numerator space. The separate support-screen
script does this using the conical strictification theorem in
[Chapter 5](../../docs/05-computation.md); finite-field inconsistency alone
must not be promoted to a characteristic-zero conclusion.

The transformation has not repaired the cubic character mismatch:
`w^-5` still has character omega under `w -> omega*w`. Nor has it shown
that integration with the existing poles suffices. Any proposed
completion must explicitly integrate the remainder, retaining all four
base directions, or introduce and justify additional supporting geometry.

## Boundary caution

At the special nodal conic used in the preceding geometric checkpoint,
the component `b=c, u=a²` has `B=a³`. Its exchange cubic is
`z³-3a²z+(5/7)a³`, which splits over the constants into three lines.
The other component `b=a, u=c²` gives the smooth plane cubic
`z³-3c²z+(5/7)a³`. Thus the seed is not a union of two smooth elliptic
curves. A semistable model or a more general boundary point is needed
before applying a two-elliptic-component degeneration argument. The
generic genus-4 and simple-branch checks in the earlier checkpoint are
unaffected.

## Reproduction and credit

```sh
python research/cyclic-triple-residual/discriminant_free_current.py
```

SymPy and PyYAML suffice. The output JSON records the formulas, protected
target binding, exact nonzero witness, and all checks. This work builds
on the project sources cited in [the norm-conic note](norm-conic-route.md)
and the standard differentiation of residues and integration-by-parts
identities. The explicit calculation was developed with OpenAI Codex
assistance for `hodgepodgeconjecture`. No Lean theorem or solve submission
is claimed.
