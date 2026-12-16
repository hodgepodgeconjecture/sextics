# The existing pole divisors cannot complete the current

Research checkpoint, 2026-11-30. The previous modular screens over
`C7*Delta7` and `C7*Delta7*H7` did not by themselves prove nonexistence
in characteristic zero. A separate geometric argument now excludes
both supports, even after adjoining the affine-chart hyperplane X0=0
and allowing arbitrary pole multiplicities.

This is a computer-assisted mathematical argument using exact finite
rank certificates and standard algebraic geometry. It is not a Lean
formalization of the support obstruction or a solution of the target.

## Fixed notation

Use `z=(X0,X1,Y0,Y1,Y2)=(X,x,y,a,b)` and w=X2. The protected equation is

\[
F=w^6+\beta w^3+C,\qquad \beta=\frac57B,
\]

\[
B=X^3+Xab+xya,
\]

\[
C=X^6+x^6+y^6+a^6+b^6+
\frac57(X^3xya+X^2yab^2+Xxa^3b).
\]

Set `Delta=beta²-4C`, and retain H7 from
[the conical-support audit](conical-support-audit.md). The earlier
integral polynomials are `C7=7C` and `Delta7=49Delta`; their zero loci
are unchanged. The source remains `q=1, A=X³*y³`.

## Exact singular scheme of the branch surface

Let S be the surface `B=C=0` in P4. Its singular ideal I is generated
by B,7C and the ten two-by-two minors of the two gradient rows. Define

\[
J=(a,X^2,xy+Xb,x^6+y^6+b^6).
\]

Exact rational polynomial division verifies `I subset J`. The four
generators of J are a regular sequence of degrees 1,2,2,6: after a=0,
X2 is regular; `xy+Xb` is not a zero divisor modulo X2; and the last
polynomial is nonzero on both components X=x=0 and X=y=0. Thus J is a
saturated zero-dimensional projective complete intersection of length
24 and regularity seven. Its degree-21 quotient has dimension 24.

The full degree-21 coefficient system of I was computed modulo 13,
split into all six diagonal-character blocks. No monomials were omitted.
Each block has quotient dimension four:

| Character | Rows | Columns | Certified rank | Minor determinant mod 13 |
| --- | ---: | ---: | ---: | ---: |
| (0,0) | 2128 | 7015 | 2124 | 9 |
| (0,1) | 2150 | 7026 | 2146 | 3 |
| (1,0) | 2084 | 6930 | 2080 | 8 |
| (1,1) | 2102 | 6945 | 2098 | 12 |
| (2,0) | 2080 | 6924 | 2076 | 8 |
| (2,1) | 2106 | 6951 | 2102 | 2 |

The [minor packet](branch-surface-minors.json) saves the actual selected
row and column indices. A separate replay path reconstructs each square
minor directly from the original polynomial generators and recomputes
its nonzero determinant, without rerunning row reduction.

Here the characteristic-zero conclusion is rigorous: the displayed
minors give `dim_Q (R/I)_21 <= 24`, whereas the exact inclusion in J gives
the reverse inequality. Hence `I_21=J_21` over Q and over C. Multiplying
each generator of J by all monomials that raise its degree to 21 shows
`J subset I^sat`. Since I is contained in the saturated ideal J,

\[
\boxed{I^{\mathrm{sat}}=J.}
\]

This proves there are no undiscovered singular points. The support of J
has X=a=0 and xy=0. Its projective points all have b nonzero; with b=1
they are exactly

\[
(X,x,y,a,b)=(0,0,c,0,1),\quad(0,c,0,0,1),\qquad c^6=-1.
\]

There are twelve points, each of singular-scheme length two.

## Local type: twelve A2 points

At the first type, the C-gradient in y is `6c5`, and solving C=0 gives
`y=c+O(3)` in the remaining variables X,x,a. The three-jet of B is

\[
X^3+a(X+cx).
\]

Its quadratic part has rank two, and its cubic on the Hessian kernel
is X3. The analytic splitting lemma therefore gives the A2 normal form
`uv+t³`. At the second type the same argument solves x, with correction
of order at least four, and has three-jet `X³+a(X+cy)`.

The script checks both gradients, correction orders, Hessian ranks, and
cubic restrictions exactly. The same surface occurs as `B=Delta=0`:
the two ideals agree, and the gradient minors differ by a nonzero scalar.
Replacing C by `C-beta²/4` does not change the three-jet argument, since
B vanishes to order two at these points.

## The norm and discriminant components have no holomorphic two-forms

First, both base hypersurfaces C=0 and Delta=0 in P4 are smooth. This
also follows directly from smoothness of the fixed X. A singular point
of C lifts to a singular point of X at w=0. A singular point of Delta
lifts by choosing `w³=-beta/2`, because

\[
F=(w^3+\beta/2)^2-\Delta/4,\qquad
F_w=3w^2(2w^3+\beta).
\]

The reduced components over C=0 are

\[
D_0=\{w=0,C=0\},\qquad D_1=\{w^3+\beta=0,C=0\}.
\]

D0 is a smooth sextic threefold. D1 is a cyclic triple cover of the
smooth C-threefold, branched along S. It is smooth away from the twelve
points over the A2 points. Its local singularities are

\[
uv+t^3+w^3=0.
\]

Likewise the reduced divisor above Delta=0 is

\[
D_2=\{2w^3+\beta=0,\Delta=0\},
\]

a cyclic triple cover of the smooth Delta-threefold with the same
twelve local singularities. The covers are integral because their
branch section has valuation one along a smooth point of S. The
threefolds are normal complete intersections with isolated singularities.

These singularities are rational. For example, the displayed local
model is flat over the w-line, and its fiber w=0 is a rational double
point of type A2. Elkik's deformation theorem over a smooth base gives
rationality of the total-space singularity. This is Theorem 2 in
Section IV, page 145, of Renée Elkik,
[Singularités rationnelles et déformations, Inventiones 47 (1978), 139--147](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0047/PPN356556735_0047.pdf#page=152).
The application is local; rationality is invariant under the analytic
coordinate changes used for the A2 normal form.

D1 and D2 are complete intersections of degrees 3 and 6 in P5. The
Koszul sequence, together with the vanishing of intermediate cohomology
of line bundles on P5, gives `H2(Di,O_Di)=0`. Rational singularities
preserve this equality on a smooth projective resolution. The analogous
hypersurface sequence applies to D0. Hodge symmetry now gives

\[
H^{2,0}(\widetilde D_0)=H^{2,0}(\widetilde D_1)
=H^{2,0}(\widetilde D_2)=0.
\]

The affine-chart section X0=0 also has this property. Its equation is

\[
x^6+w^6+y^6+a^6+b^6+\frac57xw^3ya=0.
\]

It is smooth by the maximum-coordinate gradient bound: after scaling
by 7 the diagonal derivative has absolute coefficient 42, while the
largest mixed-derivative coefficient sum is 15. Its H2(O) is zero by
the hypersurface sequence.

## Consequence for the exact protected class

The source class alpha is nonzero. The coefficient of X3*y3 is zero
in every polynomial `Zj*partial_i F`, and one in A, so A is not in the
degree-six Jacobian ideal. Griffiths's residue description detects its
nonzero (3,1) component. In fact alpha is of pure type (3,1): it lies
in F3, the numerator is odd under the global Y-sign, and the residue
is invariant, whereas H4,0 is anti-invariant.

For divisor support in a smooth projective fourfold, its (3,1) part is
generated by the Gysin images of H2,0 of resolutions of the divisor's
irreducible components. Lower-dimensional intersections contribute no
(3,1) part. This is the support framework in
[Chapter 3, Section 3.1](../../docs/03-geometric-support.md#31-divisor-support-and-its-source).
Strictness of morphisms of Hodge structures permits taking the indicated
Hodge pieces before summing those images.

Therefore adjoining the norm divisor, discriminant divisor, or the
chart hyperplane to any support cannot enlarge its supported (3,1)
subspace. In particular, if alpha were supported on

\[
V_X(X_0 C_7\Delta_7 H_7),
\]

it would already be supported on `V_X(H7)`. The
[exact H7 exclusion](conical-support-audit.md#exact-characteristic-zero-exclusions)
and the q=1 prescribed-support theorem rule this out. Hence

\[
\boxed{\text{No certificate has all its poles in }
V_X(X_0 C_7\Delta_7 H_7).}
\]

All subsets, including C7*Delta7 and C7*Delta7*H7, are excluded. This
holds over C and for arbitrary pole multiplicities. It uses a new
geometric proof; it does not retroactively turn the earlier modular
inconsistency tests into characteristic-zero rank certificates.

## What a completion must change

The known partial current has poles only among the displayed components:
w=0 is over C=0, `beta+2w³=0` is over Delta=0, and its other poles are
H7=0 and the chart boundary. If its remainder had a rational primitive
with poles confined to this same union, adding that primitive to the
partial current would make alpha exact on the union's complement. The
support theorem would then give the excluded certificate.

Thus a completion of this route requires a genuinely new polar divisor.
Increasing the powers of the existing factors, enlarging their numerator
degrees, or merely changing the derivative frame without adding support
cannot suffice. This rules out a whole support class, not a finite search
window. It does not rule out the target or identify the required new divisor.

## Reproduction and credit

```sh
python research/cyclic-triple-residual/branch_surface_jacobian.py --degrees 21 --minor-output /tmp/branch-minors.json
python research/cyclic-triple-residual/branch_surface_jacobian.py --verify-minors /tmp/branch-minors.json
python research/cyclic-triple-residual/branch_local_models.py
```

The saved certified rank report, six minors, independent minor replay,
and local-model report accompany this note. Dependencies are SymPy,
PyYAML, and python-flint. The final minor construction took about 65
seconds locally; direct replay took about four seconds. No EC2 was used.

Credit goes to Griffiths for the residue/Jacobian description, Elkik for
the rational-singularity deformation theorem, and the project sources
for the support and prescribed-denominator results. The explicit
singular-scheme computation, local checks, and application to these pole
divisors were developed with OpenAI Codex assistance for
`hodgepodgeconjecture`. Existing files and protected inputs are unchanged.
