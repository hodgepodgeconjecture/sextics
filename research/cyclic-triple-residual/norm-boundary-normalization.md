# A genus-34 normalization curve and the exchange singularities along it

Research checkpoint, 2026-12-01. This continues
[the boundary-resolution calculation](norm-line-boundary-resolution.md).
The exact target is unchanged and unsolved. The new result describes
one entire open boundary family, rather than only a formal direction
at a Fermat line.

## The boundary family and its two local branches

Keep X=X0, x=X1, y=Y0, a=Y1, b=Y2 and k=5/7. For each fixed sixth
root r of -1, there is a curve of norm lines

\[
(X,x,y,a,b)=(0,rT,sS,S,T),\qquad u=vS^2,
\qquad v^3=s^6+1.
\]

The smooth projective normalization C0 of v3=s6+1 has genus four.
Over s*v nonzero, the norm-line incidence has rank six; elimination
of six line-coordinate variables leaves a surface hypersurface germ.
Its first transverse derivative vanishes, and its second derivative
in the u2 coefficient is 6*v, a unit. Thus there are exactly two
generic transverse branches after normalization, counted over the
function field of C0.

They need not belong to different global components. To compute their
gluing, use the exact chart

\[
\begin{aligned}
X&=\epsilon^2ES+\epsilon^3GT,\\
x&=(r+\epsilon^6Q)T+\epsilon^5PS,\\
y&=(s+\epsilon^{11}H)S+\epsilon KT,\quad a=S,\quad b=T,\\
u&=vS^2+\epsilon ST+\epsilon^2NT^2.
\end{aligned}
\]

The seven divided equations have epsilon orders
(11,1,2,3,4,5,6). Six variables are eliminated; in particular
K=v2/(2*s5). The remaining equation on epsilon=0 is

\[
vN^2+N-\frac{5v^8}{16s^{18}}=0.
\]

The complete initial Jacobian is
3888*k2*r12*s10*(2*v*N+1). Away from its displayed zero, the formal
implicit-function theorem supplies actual smooth surface charts to
all orders. The script derives all seven equations directly from the
protected polynomial, including the terms that determine these weights.

Set eta=2*v*N+1 and h=2*s9*eta. The normalized boundary curve is the
smooth projective completion of

\[
\boxed{\quad v^3=s^6+1,\qquad
h^2=9s^{18}+15s^{12}+15s^6+5.\quad}
\]

The apparent two branches are therefore joined by a genuine double
cover of C0. This cover is geometrically connected: its branch divisor
is nonempty and reduced. Both generic transverse branches belong to
the same geometric norm-line component. This does not identify that
component with the earlier F11 seed component or show that all norm
lines belong to one component.

## Genus, characters, and an explicit differential basis

Write q(s)=9*s18+15*s12+15*s6+5. Exact Euclidean algorithms give

\[
\gcd(q,q')=1,\qquad \gcd(q,s(s^6+1))=1.
\]

Each of q's eighteen roots has three unramified preimages on C0.
Consequently the double cover has 54 simple branch points. Its poles
at s=0 have even order, and infinity is unramified. Riemann--Hurwitz
gives

\[
2g-2=2(2\cdot4-2)+54=66,\qquad g=34.
\]

This is also a fiber product over the s-line: a cubic curve cover of
genus four and the hyperelliptic cover h2=q(s) of genus eight. The norm
deck action is v -> omega*v, N -> omega2*N; it fixes s and h.

The holomorphic differentials have the following complete basis:

| Forms | Range of j | Cubic character | Dimension |
| --- | --- | --- | ---: |
| s^j ds/v | j=0 | omega2 | 1 |
| s^j ds/v2 | 0 <= j <= 2 | omega | 3 |
| s^j ds/h | 0 <= j <= 7 | 1 | 8 |
| s^j ds/(h*v) | 0 <= j <= 9 | omega2 | 10 |
| s^j ds/(h*v2) | 0 <= j <= 11 | omega | 12 |

To check regularity, at a cubic branch point ds has order two in v;
at a hyperelliptic branch point it has order one in h. The branch
sets are disjoint. At each point over infinity, s,v,h,ds have orders
(-1,-2,-9,-2). These valuations give exactly the listed ranges.
Independence follows from the six characters of the cubic and quadratic
deck actions and independence of the powers of s. The 34 displayed
forms exhaust the genus count.

In particular the H1,0 dimensions in characters (1,omega,omega2) are
(8,15,11). This is a genuine source of nontrivial cyclic H1; it is not
by itself a source of H2,0 for the target divisor.

## The exchange model is A2 along this open boundary

At the cuspidal point S=z=0, T=1, the quadratic part of the actual
exchange equation is

\[
kr s S^2+\frac{kr v^2}{2s^5}\epsilon S.
\]

Its Hessian minor in (S,epsilon) is

\[
-\left(\frac{kr v^2}{2s^5}\right)^2\ne0.
\]

The cubic on its one-dimensional transverse kernel is z3. The
holomorphic splitting lemma therefore gives an A2 rational double
point transversely to the normalized boundary curve. These resolutions
have rational exceptional curves and zero local higher direct image
R1 of O. The genus-34 curve does not acquire an elliptic exceptional
fiber at its generic point.

The 54 double-cover branch points are not further singularities of the
normalized parameter surface. At eta=0, the derivative in a direction
along C0 is nonzero because q has a simple root and v,s are nonzero.
Using N as the local parameter instead of the C0 coordinate gives a
smooth chart. The exchange Hessian minor stays nonzero there, so its
type is still A2. This audits those 54 points as well as the generic
unramified locus.

## The remaining endpoints are explicit

On the compact genus-34 curve, the generic calculation excludes:

| Locus | Number of preimage points |
| --- | ---: |
| v=0, hence s6=-1 | 12 |
| s=0, hence v3=1 | 6 |
| s=infinity | 6 |
| Total, for each fixed r | 24 |

These are points of the normalized parameter curve, not an assertion
that their images are 24 distinct points of the original incidence.
There are six possible values of r. The preceding note analyzes some
exceptional directions above v=0, but it does not complete every
resolution at those endpoints.

The next local calculations can now target these explicit endpoints.
The full norm-line scheme may also have other singular loci; this
argument does not locate all of them. The corrected Hodge line, global
higher direct images, full resolved H2,0, and actual Gysin image remain
open. Neither the genus computation nor its nontrivial character
dimensions establish a serving correspondence or a certificate.

## Reproduction and credit

```sh
python research/cyclic-triple-residual/norm_boundary_normalization.py
```

The script reads the exact instance, checks all weighted initial
equations and minors over characteristic zero, verifies the branch
coprimality, and checks the form counts. The saved report is
[norm-boundary-normalization.json](norm-boundary-normalization.json).
The optional --output argument creates a new path exclusively.

This calculation uses the formal implicit-function theorem,
Weierstrass preparation, Riemann--Hurwitz, the holomorphic splitting
lemma, and the standard rational-double-point theory, in addition to
the prior norm-line work credited in the preceding note. The new
normalization equation, character basis, and exact checks were developed
with OpenAI Codex assistance for `hodgepodgeconjecture`. There is no new
Lean target proof or protected verifier run.
