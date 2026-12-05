# Ten polar divisors carry none of the target Hodge sector

Research checkpoint, 2026-11-30, prepared with OpenAI Codex for
`hodgepodgeconjecture`. The protected target remains fixed. This is an
exact computer-assisted support exclusion, not a Lean certificate.

## A stronger test than one source

Write the five base coordinates as `z=(X0,X1,Y0,Y1,Y2)` and `w=X2`,
with `7F=7w^6+5Bw^3+C7` as in the
[previous support audit](conical-support-audit.md). For every pair set

\[
H_{ij}=B_i(C_7)_j-B_j(C_7)_i,\qquad 0\leq i<j\leq4.
\]

These are ten nonzero degree-seven polynomials. Their exact expanded
expressions are saved in [the reports](polar-sector-reports.json).
The earlier denominator H7 is H12. Each H_ij is a semi-invariant under
the diagonal symmetry group used in the conical-support audit; its zero
divisor is group-stable.

We test the whole numerator sector, including terms containing w cubed:

\[
A=A_0(z)+w^3 A_1(z),\qquad
\deg A_0=6,\quad\deg A_1=3.
\]

Both coefficient polynomials have character (0,1) under
`(X0,Y2) -> (omega*X0,omega^2*Y2)` and simultaneous Y-sign.
There are 45 monomials in this space. These are all degree-six monomials
in the target character: w-exponents must be divisible by three, and
the possible w^6 constant term has the wrong Y-sign.

The degree-six Jacobian ideal intersects this sector in precisely the
four independent generators

\[
Y_0F_{X_1},\quad Y_1F_{X_1},\quad X_1F_{Y_0},\quad X_1F_{Y_1}.
\]

The script enumerates all 36 coordinate-times-gradient generators and
computes this rank exactly over Q. Independence is also immediate from
their distinct diagonal monomials. Each generator has a denominator-one
certificate: use the corresponding off-diagonal linear vector field,
whose divergence is zero. The primitive quotient therefore has dimension
45-4=41. Its residue is pure (3,1), because the global Y-sign fixes this
residue sector and negates H4,0. Griffiths's description identifies this
quotient with the full 41-dimensional (3,1) eigenspace in question.

## Complete equations and certified ranks

The strict conical normal form is unchanged:

\[
N_i=U_i+w^3V_i,\qquad
N_w=-\frac5{42}w\nabla B\cdot V,
\quad\deg U_i=8,\quad\deg V_i=5.
\]

For D=H_ij, the complete equations now have two source blocks:

\[
\begin{aligned}
\nabla C_7\cdot U&=7A_0D,\\
70\nabla B\cdot U+(14\nabla C_7-25B\nabla B)\cdot V&=98A_1D,\\
D\operatorname{div}V-\nabla D\cdot V&=0,\\
42(D\operatorname{div}U-\nabla D\cdot U)-5D\nabla B\cdot V&=0.
\end{aligned}
\]

The factor 98 is essential. The replay script checks these reductions
against the original six-coordinate normal and divergence equations,
using arbitrary functions B,C7,D,U_i,V_i, before imposing any particular
polynomial or evaluating modulo a prime. All character-compatible
monomials are included in each unknown component.

Let M have the numerator columns, and S the 45 source columns. The
following are ranks modulo 13; the final column records the determinant
of an explicitly saved square minor of [M S].

| D | Columns of M | Rows | rank M | rank [M S] | Minor determinant mod 13 |
| --- | ---: | ---: | ---: | ---: | ---: |
| H01 | 510 | 1142 | 510 | 551 | 12 |
| H02 | 507 | 1149 | 507 | 548 | 5 |
| H03 | 507 | 1167 | 507 | 548 | 3 |
| H04 | 533 | 1021 | 533 | 574 | 11 |
| H12 | 533 | 1117 | 533 | 574 | 9 |
| H13 | 533 | 1188 | 533 | 574 | 2 |
| H14 | 508 | 1124 | 508 | 549 | 4 |
| H23 | 538 | 1179 | 538 | 579 | 9 |
| H24 | 509 | 1127 | 509 | 550 | 1 |
| H34 | 509 | 1164 | 509 | 550 | 12 |

For n columns of M, every saved minor has order n+41 and nonzero
determinant modulo 13. Thus its characteristic-zero rank is at least
n+41. The four known Jacobian-source certificates give four independent
relations among the n+45 columns over Q, so the rank is at most n+41.
It follows that those four relations are the entire kernel over C.
Every source served by D is therefore already a Jacobian source.

This proves **zero supported image in the whole 41-dimensional sector**,
not merely inconsistency for the single protected A. The target's class
is nonzero: its X0^3*Y0^3 coefficient is absent from the Jacobian ideal
in this degree, as checked in the earlier branch-support audit.

The [minor packet](polar-sector-minors.json) contains the selected row and
column indices and deterministic matrix hashes. The independent replay
path reconstructs the original matrices and computes the ten determinants
without row reduction. It also repeats the exact Jacobian-space and
universal equation checks. The saved
[replay report](polar-sector-replay.json) passes every check.

## Why the union is also excluded

For a fixed divisor support on a smooth projective fourfold, the
supported (3,1) subspace is the sum of the images of H2,0 of resolutions
of its irreducible components. Intersections of components cannot add
(3,1) classes. See the support framework in
[Chapter 3](../../docs/03-geometric-support.md#31-divisor-support-and-its-source).

For each group-stable V_X(H_ij), its supported subspace is group-stable.
Taking the projector onto the protected character therefore commutes
with summing these subspaces. Each summand has zero (3,1) image in that
character by the complete equations above and the q=1 prescribed-support
theorem. Their union has zero image there too.

The [branch-support argument](branch-support-obstruction.md) already
proved that the resolved components above C7=0, Delta7=0, and X0=0
have H2,0=0. They add no (3,1) classes in any character. Consequently

\[
\boxed{V_X\!\left(X_0 C_7\Delta_7
                  \prod_{0\leq i<j\leq4}H_{ij}\right)
\text{ supports none of the target's 41-dimensional sector}.}
\]

In particular no certificate for the protected target has all its poles
in this union, with arbitrary multiplicities. There is no reason to run
a huge numerator search over products of these ten factors: the
componentwise Hodge argument already excludes every such product.

This does not exclude arbitrary new divisors, linear combinations of
the polar equations, or the incidence-field current constructions.
It does not prove that the target has no certificate. It establishes
that changing among these coordinate derivative frames, even combining
all their listed poles, cannot finish the existing current.

## Reproduction and credit

With SymPy, PyYAML, and python-flint available:

```sh
python research/cyclic-triple-residual/polar_support_screen.py --support H13 --sector --output /path/to/report.json --minor-output /path/to/minor.json
python research/cyclic-triple-residual/polar_sector_replay.py --output /path/to/replay.json
```

Repeat the first command for the ten pairs to reconstruct discovery.
All ten systems and their minors took only a few seconds locally; no
paid compute was needed. Existing files and the protected target were
left unchanged.

Credit goes to Griffiths for the residue/Jacobian description and the
project's authors for conical strictification, prescribed-support bounds,
and the geometric support framework. The all-source coefficient systems,
rank packets, replay, and componentwise application were developed with
OpenAI Codex assistance for `hodgepodgeconjecture`.
