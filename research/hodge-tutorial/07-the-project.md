# 7. The project

## 7.1 Instances

The repository fixes many triples $(F,q,A)$, called **instances**:

- $F$ is a specific smooth even sextic, usually with rational coefficients and some
  built-in structure (symmetries, special monomials, block decompositions);
- $q\in\{1,2\}$ is the pole order;
- $A$ is one odd target, usually a monomial such as $X_0^3Y_0^3$.

Each instance asks: *does $(F,q,A)$ have a certificate?* Each `data/<id>/why.md` explains
what makes its instance interesting. As of late November 2026 there are 82 instances: 67
solved and 15 open.

Instances are deliberately special. Some sextics have enough symmetry that classical
constructions apply, some break exactly one symmetry, and a few are dense "benchmark"
equations. The collection is a test bed for methods, and solving one instance does not by
itself prove the conjecture for its sextic (§7.4).

## 7.2 What counts as a solution

A solution is a **Lean 4 proof** of the theorem

```lean
theorem Submission.certificate :
    HodgeComputer.HasCertificate HodgeSubmission.F HodgeSubmission.A HodgeSubmission.q
```

`HasCertificate` says there exist a nonzero homogeneous $D$ coprime to $F$, numerators
$N_i$ of the right degree, and a polynomial $Q$ with $E=F^{q+1}Q$ (chapter 6).

- A protected pipeline compiles the proof in a sandbox, re-checks every step with Lean's
  kernel, and audits that only the standard axioms are used.
- The proof may be **explicit**, exhibiting $D$, $N$ and $Q$. Early solutions did this
  with denominators of degree 2–4.
- It may also be **non-constructive**, proving that some certificate exists without
  writing it down, for instance by building it over a finite field extension and taking
  a trace.

What Lean does *not* check is the bridge from the identity to Hodge theory (chapters 5–6)
and the smoothness of $F$. Those are mathematics argued in the book and in each
instance's notes.

## 7.3 How solutions work, in plain terms

The book (`docs/`) develops several mechanisms. Roughly:

1. **Guess a small $D$ and solve linear equations.** This works when the class lives on a
   simple divisor, as in the Fermat example of chapter 6, but not for most open
   instances.
2. **Use symmetry.** A symmetry of $F$ (a reflection, a cyclic action, a permutation) lets
   you pass to a quotient variety. If the target's class descends there and the quotient
   is simpler, you solve the problem on the quotient and transport the answer back. The
   difficulty is that a target may carry the "wrong character" for a given quotient.
3. **Slice $X$ into simpler pieces (fibrations).** For example, fixing the ratios
   $Y_i/X_i$ turns some sextics into a family of plane cubic curves, as in the
   `cycle-three` solution.
   - Classical invariant theory replaces each cubic by an elliptic curve (its Jacobian).
   - The resulting surfaces are *rational*: covered by families of rational curves.
   - On a variety covered by rational curves you can integrate polynomial functions
     along the curves, the "antiderivative" of chapter 2, and average the result back
     down.
4. **Find curves without solving for them.** The needed curve families are solutions of
   polynomial systems with thousands of solutions. Instead of solving, one finds a
   single nonsingular solution modulo a small prime and proves that it lifts to
   characteristic 0, a Hensel-type argument.
5. **Prove the big identities efficiently in Lean.** Some steps need polynomial identities
   with tens of thousands of terms. These are checked by encoding polynomials as single
   big integers (Kronecker substitution), whose arithmetic Lean's kernel performs quickly.

## 7.4 How instances relate to the conjecture

- **One instance is one target.** Proving the conjecture for a single sextic needs all
  1074 independent targets, or a theorem covering them. The book proves such theorems for
  several *families* of sextics: quadratic nets, two-reflection sextics, and a
  paired-exchange family, among others.
- **The general sextic is open.** Voisin's application (chapter 4) needs the *general*
  even sextic. Special sextics lie in thin subsets of the 235-dimensional space of even
  sextics, so they do not settle it. A proof for a whole family, over its generic member,
  does pass to every smooth member (book chapter 1, "Specialization").
- **"Effective" means verifiable.** Certificates are finite objects that can be checked
  exactly, and for a fixed $D$ the existence question is linear algebra. But no bound on
  $\deg D$ is known: a search succeeds if a certificate exists, yet no amount of
  searching proves that none does. See [`../premise-check.md`](../premise-check.md) for a
  detailed audit of the project's premise.

## 7.5 Glossary

| Term | Meaning |
| --- | --- |
| algebraic cycle | a formal combination of subvarieties |
| Calabi–Yau | having a nowhere-vanishing holomorphic top form; true for degree-6 hypersurfaces in $\mathbb P^5$ |
| certificate | a rational vector field $v=N/D$, with $F\nmid D$, such that $F^{q+1}\mid A-q\,dF(v)+F\operatorname{div}v$ |
| coniveau, Hodge | the smallest $p$ appearing in the types $(p,q)$ of a Hodge structure |
| coniveau, geometric | the largest $c$ such that the classes vanish off a subvariety of codimension $c$ |
| divisor | a codimension-1 subvariety; on $X$, always of the form $X\cap V(D)$ |
| Gysin map | pushes cohomology of a subvariety forward into $X$, raising types by the codimension |
| Hodge class | a rational class of type $(p,p)$ |
| Hodge filtration | $F^pH^k=\bigoplus_{p'\ge p}H^{p',k-p'}$; for hypersurfaces it equals pole order |
| involution τ | $Y\mapsto-Y$; it acts by $-1$ on the Calabi–Yau form |
| Jacobian ring | $S/J(F)$, with $J(F)$ generated by the partial derivatives of $F$ |
| primitive cohomology | the part of $H^4$ complementary to the hyperplane class $h^2$ |
| residue | the map from forms with poles along $X$ to classes on $X$ |
| strict certificate | one with $K_A(v)=0$ exactly, not merely divisible by $F^{q+1}$ |
| target | the numerator $A$ of a Griffiths form whose class must be supported on a divisor |

## 7.6 Reading list

- **Algebra background:** D. Cox, J. Little, D. O'Shea, *Ideals, Varieties, and
  Algorithms*. Gröbner bases, the Nullstellensatz, and Hilbert functions are used
  throughout.
- **Hodge theory:** D. Huybrechts, *Complex Geometry: An Introduction*, for forms of type
  $(p,q)$ and the Hodge decomposition.
- **Hodge theory, deeper:** C. Voisin, *Hodge Theory and Complex Algebraic Geometry I &
  II*. Volume II treats Griffiths' theory of hypersurfaces.
- **Residues and the Jacobian ring:** P. Griffiths, "On the periods of certain rational
  integrals I, II", *Annals of Mathematics* 90 (1969). Also J. Carlson, S. Müller-Stach,
  C. Peters, *Period Mappings and Period Domains*.
- **The Hodge conjecture:** J. Lewis, *A Survey of the Hodge Conjecture*.
- **The generalized conjecture:** A. Grothendieck, "Hodge's general conjecture is false
  for trivial reasons", *Topology* 8 (1969).
- **Our case and its motivation:** C. Voisin, "The generalized Hodge and Bloch conjectures
  are equivalent for general complete intersections, II", *J. Math. Sci. Univ. Tokyo* 22
  (2015), end of §3.
- **The algebraic reformulation:** B. E. Diamond, "Hodge Structures in Sextic Fourfolds
  Equipped with an Involution", arXiv:2603.29157.
- **The project's book:** [`docs/README.md`](../../docs/README.md). Start with the
  overview and chapter 1 (certificates); chapter 5 covers computation.
