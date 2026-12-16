# A new ruled divisor, and why it cannot carry the cubic character

Research checkpoint, 2026-11-30. This identifies an actual divisor outside
the previously excluded polar union, then proves a character obstruction
to its use. The target is unchanged and remains unsolved.

## Ordinary double-root weighted lines

On the weighted Fano quotient, use the line chart

\[
X_0=K+bt,\quad X_1=1,\quad Y_0=\xi+at,\quad
Y_1=t,\quad Y_2=L+ct,\qquad Z=(t-u)^2(rt+g).
\]

Impose the seven coefficients of the fixed equation
`H=Z^2+(5/7)BZ+C=0`. The seven dependent variables are
`(xi,a,b,c,r,g,u)` and the free parameters are K,L.
The [earlier double-root computation](double-root-trace.md) supplied
the ordinary point

\[
(\xi,a,b,c,r,g,u;K,L)=(9,10,12,3,3,3,10;1,2)\pmod {13}.
\]

The new audit reconstructs the equations from the protected instance.
The dependent Jacobian has determinant 12 modulo 13, and ru+g=7.
Consequently an actual characteristic-zero algebraic surface of such
lines exists near a smooth lift. This uses the invertible Jacobian,
not an assumption that a finite-field point itself is a complex point.

The lift to X is the plane cubic

\[
w^3=(t-u)^2(rt+g).
\]

On the ordinary locus ru+g nonzero, this irreducible cuspidal cubic has
a rational normalization over the parameter field itself. Put

\[
v=\frac{w}{t-u},\qquad
t=\frac{uv^3+g}{v^3-r},\qquad
w=\frac{v(ru+g)}{v^3-r}.
\]

The two inverse identities are checked exactly over Q. No extra cube
root of a coefficient is needed. The cubic deck action is simply

\[
w\longmapsto\omega w,\qquad v\longmapsto\omega v,
\qquad t\longmapsto t.
\]

## Its evaluation image really is a new divisor

At the displayed seed and v=4, evaluation gives

\[
[X_0:X_1:X_2:Y_0:Y_1:Y_2]=[9:1:6:7:5:4]\pmod {13}.
\]

The evaluation derivative in K,L,v has the following rows, in the
repository's six-coordinate order:

\[
\begin{pmatrix}
12&5&8\\0&0&0\\2&11&2\\6&10&11\\5&12&5\\3&8&2
\end{pmatrix}.
\]

Its rows X0,X2,Y0 have determinant one modulo 13. The same smooth
lifting argument therefore proves three-dimensional image in X.
The closure of this irreducible image is a divisor, and pointed
evaluation is generically finite onto it.

This divisor is not contained in any of X0,C7,Delta7 or the ten
coordinate polars H_ij. At the seed, X0=9, C7=12, Delta7=3. Nine polars
are nonzero. The remaining one, H13, has derivatives (1,4,6) in K,L,v.
Thus every factor has a nonzero pullback or first jet. Their product
is nonzero on the characteristic-zero component, even though the chosen
finite-field point lies on H13.

The source deformation also lifts: for `H-s*A`, fixing K,L, the
dependent-variable velocity is `(12,8,4,8,11,9,7)` modulo 13.
The script verifies all seven normal equations. Merely seeing the
divisor move is not a source obstruction or a support proof.

## The full H2,0 source has the wrong character

Let S be a smooth projective model of an ordinary double-root parameter
component and U a smooth projective model of its universal normalized
curve. The explicit parameter v identifies the function field of U
with `C(S)(v)`. Hence U is birational to `S x P1`. Birational invariance
of holomorphic forms and the Kunneth formula give

\[
H^{2,0}(U)=H^{2,0}(S).
\]

The cubic deck action fixes S and acts only on v. It therefore acts
trivially on all of H2,0(U), regardless of the geometric genus of S.

Let D be a divisorial evaluation image and resolve it. Resolving the
graph of the generically finite evaluation map gives an injective,
deck-equivariant pullback on H2,0 from the resolved D to a smooth model
of U. Injectivity follows from pullback followed by trace, whose
composition is the nonzero generic degree. Therefore

\[
H^{2,0}(\widetilde D)_{\omega}
=H^{2,0}(\widetilde D)_{\omega^2}=0.
\]

This excludes the **full** Gysin source in those characters, not only
the ordinary parameter-surface cylinder. The protected residue has
cubic character omega: its numerator is independent of w and the
residue volume contributes omega. It cannot be supported on D.

The argument applies to every ordinary double-root component with
divisorial image. Components whose image has dimension at most two
cannot contribute (3,1) classes either. Adding any such divisors to the
[excluded polar union](polar-sector-obstruction.md) cannot rescue the
target, because their nontrivial cubic-character H2,0 is zero.

## Consequence for the next geometric search

A new divisor and a two-dimensional family of rational curves are
insufficient. Here the deck action is on each rational fiber, so the
entire holomorphic two-form source stays in the trivial character.
An alternative family must instead produce nontrivial cubic-character
H2,0 on its resolved evaluation divisor. For example, the action might
permute curve components or act nontrivially on a parameter space.
Positive-genus fibers can also contribute mixed terms, but that action
must be computed; matching dimensions does not establish support.

This does not exclude separate triple-root components, every family
of rational curves, arbitrary positive-genus correspondences, or the
full incidence-field current equation. It is not a Lean proof of a
nonexistence theorem for the protected target.

## Reproduction and credit

```sh
python research/cyclic-triple-residual/cuspidal_divisor_audit.py --output /path/to/report.json
```

The [saved report](cuspidal-divisor-audit.json) passes the target binding,
normalization identities, deck-action identities, incidence and source
normal equations, and both rank checks. Runtime was about one second.
No paid compute was used.

This builds on `rbajaj5`'s weighted-line geometry, `benediamond`'s lifted
elliptic-curve interpretation, and the branch's earlier double-root
witness and exact source transport. The new pointed evaluation and
ruled-divisor character argument were developed with OpenAI Codex for
`hodgepodgeconjecture`. The support-to-certificate implication is the
project's prescribed-support framework.
