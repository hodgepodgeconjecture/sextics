# A smaller presentation for the ordinary source-pole trace

Research checkpoint, 2026-11-28, prepared by OpenAI Codex for the contributor.
This continues [the principal-parts calculation](principal-parts.md). It is
not a target proof, an evaluated global pairing, or a nonexistence result.
The fixed sextic, source and coupling are unchanged.

## Replace the discriminant equation by its double root

Write the seven coefficient equations of the actual incidence as
\(Q_0=\cdots=Q_6=0\), with normalization \(Q_j=[t^j]7H\), and
\[
x=(\xi,a,b,c,d,e,f,z),\qquad Z(t)=z+dt+et^2+ft^3.
\]
The parameters are \(k_0=K,k_1=1,k_2=L\). All computational runs below
specialize \((K,L)=(1,2)\); they do not vary the protected target.

At a finite ordinary double root \(u\), add \(Z(u)=Z'(u)=0\). This gives
nine equations in nine variables. Equivalently put
\[
Z(t)=(t-u)^2(Ft+G),\quad
(z,d,e,f)=(Gu^2,Fu^2-2Gu,G-2Fu,F).
\]
Here the coefficient named \(F\) is not the protected sextic. Substitution
gives just seven equations in \((\xi,a,b,c,F,G,u)\), each of total degree
six. The repeated root is unique on this ordinary locus, so this
parameterization introduces no multiplicity there. It includes the
quadratic case \(F=0,G\ne0\). It does not include a double root at infinity.

Let \(s_2=Z''(u)=2(Fu+G)\). A coefficient-wise polynomial identity is
\[
d\Delta=-\tfrac12s_2^3\,dZ(u),\qquad \Delta=\operatorname{disc}(Z).
\]
The derivative on the right varies coefficients and holds \(u\) fixed.
Moving \(u\) has no first-order effect because \(Z'(u)=0\).
`double_root_trace.py` checks this identity symbolically over the rationals
for all four coefficient derivatives after the displayed substitution.

The already-derived contribution above an ordinary simple zero of
\(\Delta\), summed over its Kummer ramification, therefore becomes
\[
-\frac{2\dot\Delta}{w^2\Delta_\xi^2}
=\frac{4\dot Z(u)}{w^2s_2^3 Z_\xi(u)^2}.
\]
Both derivatives here are in the original incidence family. In particular,
the source derivative holds \(\xi,K,L\) fixed. It is **not** the derivative
obtained by holding a double root in the deformed family.

## Correct for motion of the endpoint

Let \(\Psi\) be the Jacobian of the seven substituted equations, in the
variable order \((\xi,a,b,c,F,G,u)\). Let \(M\) be the eight-by-eight
matrix with the original seven Jacobian rows in the order \(x\), followed
by the row \((1,0,\ldots,0)\). The actual deformation is \(H-sA\), where
\[
A(t)=(K+bt)^3(\xi+at)^3.
\]
Let \(C\) replace the first column of \(\Psi\) by
\(([t^j]7A)_{j=0}^6\). On a simple moving double-root branch,
\[
\xi_s=\frac{\det C}{\det\Psi},\qquad
\dot\Delta=-\Delta_\xi\xi_s.
\]
The second equation follows by differentiating the identity
\(\Delta(\xi(s),s)=0\), rather than setting its fixed-endpoint derivative
to zero.

The determinant identities, with these row and column orders, are
\[
\det\Psi=\det D(Q,Z(u),Z'(u))
=-\frac{2\det D(Q,\Delta)}{s_2^2},\qquad
\det D(Q,\Delta)=\det M\,\Delta_\xi.
\]
For the middle equality, expand the nine-by-nine determinant along its
\(u\) column: its only nonzero entry on the double-root locus is \(s_2\)
in the final row. Apply the coefficient-gradient identity to the remaining
last row. For the first equality, eliminate \((z,d)\) using \((Z,Z')\);
their two-by-two Jacobian has determinant one. The permutation of the
remaining variables has sign minus, as does
\((F,G)\mapsto(e,f)=(G-2Fu,F)\), so the signs cancel.

Thus the contribution to be traced in the ordinary finite algebra is
\[
\boxed{-\frac{4\det M\det C}
 {w^2s_2^2(\det\Psi)^2}}.
\]
This is an alternative presentation of the same local pairing, not a new
vanishing theorem. A finite reduced quotient and the relevant units must
be verified before using a multiplication-matrix trace to sum it.

## Normalize the repeated root to one

On \(u\ne0\), set the old line parameter to \(t=uT\), and put
\[
A_1=au,\quad B_1=bu,\quad C_1=cu,\quad P=Gu^2,\quad R=Fu^3,
\quad h=u.
\]
The same line is then
\[
Y_0=\xi+A_1T,\quad X_0=K+B_1T,\quad X_1=1,\quad
Y_1=hT,\quad Y_2=L+C_1T,\quad Z=(T-1)^2(P+RT).
\]
This is another seven-variable presentation. It removes high products of
the root coordinate from the cubic coefficients. The script verifies the
full characteristic-zero equation identities
\(Q^{\rm new}_j=u^jQ^{\rm factor}_j\) after substitution, not just a
finite-field sample. The coordinate Jacobian has determinant \(-u^8\)
in the recorded orders, so on the incidence locus
\(\det\Psi_{\rm new}=-u^{13}\det\Psi_{\rm factor}\).

The omitted original root \(u=0\) is excluded generically by the separate
[characteristic-zero rank argument](zero-root-exclusion.md). The new
boundary \(h=0\) is different and must be removed or handled separately.
It need not be empty: solver outputs give a one-dimensional leading ideal
there modulo 13 and a zero-dimensional one modulo 1009. These outputs have
not been independently certified. Thus the unlocalized new equations
must not simply be assumed to define the required finite algebra.

The flag `--ordinary-only` in this chart adds only
\(\mathrm{inv}(P+R)-1\). This removes triple roots but deliberately leaves
\(h=0\) to be removed after computing the quotient; it does not establish
that \(h\) is a unit. The default localization also inverts \(h,\xi,w\).

## Exact checks and exceptional strata

At the saved ordinary point modulo 13,
\[
(\xi,a,b,c,d,e,f,z,u)=(9,10,12,3,6,8,3,1,10),
\]
the factor coefficients are \((F,G)=(3,3)\). The checks give
\(s_2=1\), \(w=12\), \(\det M=5\), \(\det\Psi=12\),
\(\det C=1\), \(\Delta_\xi=\dot\Delta=4\), and
\(Z_\xi=\dot Z=5\). The moving endpoint has \(\xi_s=12\).
All three residue formulas give 6. The script computes both original
derivatives by independently solving the original eight-by-eight system;
it does not insert the saved derivative values as assumptions.

Additional input generators isolate exceptional strata:

- `infinite`: \(e=f=0\), the condition that the binary cubic have a
  double root at infinity, including higher degenerations.
- `triple`: \(Z=f(t-u)^3\), including the zero cubic at \(f=0\).
- `zero`: \(z=d=0\), the root at the old anchored endpoint.
- `normalized-boundary`: \(h=0\) in the new root-at-one chart.

Each gives seven equations in six variables, with no localization.
At \((K,L)=(1,2)\) over \(\mathbb F_{13}\), ordinary msolve F4 returns
the basis `[1]` for the first three. For the first two these are solver
results; a separately verified
ideal-membership certificate has not been extracted. Even a certified
modular empty fiber does not alone establish characteristic-zero emptiness:
solutions may escape the affine chart upon specialization. No global
boundary exclusion follows from those two outputs alone. The `zero`
stratum has the stronger independent certificates and rank lift described
in `zero-root-exclusion.md`.

**Prime audit:** \(1+2^6=0\pmod{13}\), violating a known nonvanishing
condition for the translated-cubic boundary. This does not invalidate the
smooth local witness checks, but it prevents an unqualified global
good-reduction claim. The follow-up trace experiment uses 1009, where this
factor is nonzero; this one check is not a complete good-reduction audit.

Remaining issues include the actual finite trace, incidence singularities,
non-simple discriminant zeros, endpoint branches \(w=0\), missing
compactification strata, and global holomorphy of the proposed test form.
A vanishing pairing would still leave the holomorphic remainder and other
pairings to check. This remains a sufficient one-component strategy, not
the full three-component current problem.

## Reproduction and computational scope

From this directory, using Python 3 with SymPy:

```sh
python3 double_root_trace.py
python3 double_root_trace.py --parametrize --export-input /tmp/double-localized.ms
python3 double_root_trace.py --parametrize --no-localization --export-input /tmp/double-seven.ms
python3 double_root_trace.py --normalize-root --ordinary-only --prime 1009 --export-input /tmp/double-normal.ms
python3 double_root_boundary.py --stratum infinite --output /tmp/infinite.ms
python3 double_root_boundary.py --stratum triple --output /tmp/triple.ms
python3 bounded_f4.py --msolve /path/to/msolve --input /tmp/double-seven.ms --output /tmp/double-run --seconds 180 --threads 4 --memory-gib 4
```

Set `LD_LIBRARY_PATH` if the solver installation requires it. These runs use
msolve 0.11.0, exact sparse linear algebra (`-l 2`) or exact sparse/dense
linear algebra (`--linear-algebra 1`), full basis output
(`-g 2`) and at most 1,000 selected pairs per matrix. Native `-S` is not
used. The optional inverse variable only localizes at
\(\xi(14Gu^2+5)(Fu+G)\); it does not certify every needed denominator.
The unlocalized run defers all unit tests until after construction of the
quotient, to avoid increasing the system size prematurely.

The 60-second localized run used 525,324 KiB peak RSS and timed out.
The 300-second localized run used 1,483,624 KiB peak RSS and timed out.
The older critical multiplier system at prime 1,000,003 timed out after
300 seconds, using 2,896,980 KiB peak RSS. Different primes and formulations
prevent a controlled timing comparison. None of these timeouts is an
algebraic obstruction. Compact reports are saved in
`double-root-computations.json`. That report also records the unlocalized,
normalized-root and nondegenerate-prime runs. No complete source-pole trace
has been obtained. Independent unsplit SymPy F5B checks of the `infinite`
and `zero` strata each timed out at 60 seconds; splitting and triangular
elimination made explicit `zero` certificates inexpensive.

The discriminant, implicit differentiation, Cramer's rule, Groebner bases
and residue-pairing framework are standard mathematics; this note applies
them to the fixed incidence equations. The original free-line construction
is credited in [the field model](algebraic-curve-model.md). The sparse
solver is msolve, by J. Berthomieu, C. Eder and M. Safey El Din; symbolic
checks use SymPy. No new Lean theorem or protected verifier run accompanies
this research checkpoint.
