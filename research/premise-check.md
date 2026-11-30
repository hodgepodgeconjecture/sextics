# Is the premise of this project correct?

An independent check, made in late November 2026, of the claims the repository rests
on. Sources: the cited papers, the book (`docs/`), and the Lean contract
(`formal/lean/HodgeComputer/Verify.lean`), plus small computations
([`hodge-tutorial/scripts`](hodge-tutorial/scripts/)).

## Short answer

**Yes: the mathematical premise is correct.** For a fixed smooth sextic fourfold
$X=V(F)\subset\mathbb P^5$ with $F(X,-Y)=F(X,Y)$, the generalized Hodge conjecture
for the involution-invariant part of $H^4(X,\mathbb Q)$ is *equivalent* to the
existence of finitely many algebraic certificates. Each certificate is a finite object
that a computer can check exactly, and the Lean statement encodes that condition
faithfully.

Four caveats about what this does and does not buy:

1. **"Effective" means verifiable, not decidable.** No bound on the denominator degree
   is known. A search finds a certificate if one exists, but no amount of searching
   proves that none exists.
2. **The instances are single targets on special sextics.** Proving the conjecture for
   one sextic needs all 1,074 independent targets of that sextic (or a theorem covering
   them). Voisin's application needs the *general* sextic, which remains open.
3. **Lean checks only the algebra.** The bridge to Hodge theory, and the smoothness of
   each $F$, are mathematics outside Lean. Smoothness is argued in each instance's
   prose; the protected pipeline does not check it.
4. **A wording nuance.** What the repo calls "Voisin's conjecture" on K3 double planes is
   Question 3.4 in Voisin's 2015 paper, a special case of the generalized Bloch
   conjecture. The implication needs the very general invariant sextic.

---

## The claims, one by one

| # | Claim | Verdict | Basis |
| --- | --- | --- | --- |
| C1 | The τ-invariant part $H=H^4(X,\mathbb Q)^\tau$ has Hodge coniveau 1. | **Correct** | Standard; stated verbatim by Voisin. Checked below. |
| C2 | The generalized Hodge conjecture (GHC) predicts that $H$ is supported on a divisor. | **Correct** | Grothendieck's form of the GHC. It is a conjecture, not a theorem, for these $X$. |
| C3 | The GHC for the general even sextic would answer Voisin's question on K3 double planes. | **Correct, with nuances** | Voisin 2015, end of §3. Needs the *very general* $X$; the target is a *question*. |
| C4 | For each fixed smooth even $F$, the GHC for $H$ is equivalent to certificates existing for all odd numerators. | **Correct** | Diamond 2026 (Thms 2.3, 2.7, 2.13); self-contained proof in book Ch. 1. Steps checked below. |
| C5 | The Lean statement `HasCertificate F A q` encodes exactly the certificate condition. | **Correct** | `Verify.lean` read line by line. Smoothness is outside Lean. |
| C6 | The problem is "effective". | **Correct in a limited sense** | Certificates are finitely checkable. Search is unbounded, so the problem is semi-decidable at best. |
| C7 | Solving instances makes progress on the conjecture. | **Correct, but the scope is narrow** | Each instance is one target on a special $F$. Family theorems in the book cover more ground. |

### C1. Hodge coniveau 1

- $X$ is Calabi–Yau: for a degree-$d$ hypersurface in $\mathbb P^n$,
  $K_X=\mathcal O(d-n-1)=\mathcal O$ when $d=6,n=5$. So $H^{4,0}(X)$ is spanned by
  one form $\omega=\operatorname{Res}(\Omega/F)$, with
  $\Omega=\sum_i(-1)^iZ_i\,dZ_0\wedge\cdots\widehat{dZ_i}\cdots\wedge dZ_5$.
- τ negates three coordinates, so $\tau^*\Omega=(-1)^3\Omega=-\Omega$, while
  $F\circ\tau=F$. Hence $\tau^*\omega=-\omega$.
- So the invariant part has no $(4,0)$ piece, and by complex conjugation no $(0,4)$
  piece either. That is exactly Hodge coniveau $\ge 1$.
- Voisin (J. Math. Sci. Univ. Tokyo 22 (2015), p. 513), verbatim: *"This involution acts
  by −Id on $H^{4,0}(X)$ and thus the cohomology $H^4(X,\mathbb Q)^+$ invariant under
  the involution has Hodge coniveau 1, so is expected to be parameterized by 1-cycles."*
- Computed sizes (`hodge-tutorial/scripts/hodge_numbers.py`, via Griffiths' theorem):

  | | $(4,0)$ | $(3,1)$ | $(2,2)$ | $(1,3)$ | $(0,4)$ |
  | --- | ---: | ---: | ---: | ---: | ---: |
  | primitive $H^4$ | 1 | 426 | 1751 | 426 | 1 |
  | τ-invariant primitive $H^4$ | 0 | 208 | 866 | 208 | 0 |

  Here $b_4=2606$, and the Euler characteristic 2610 matches the known value for the
  sextic fourfold.

### C2. What the GHC predicts

- Grothendieck's corrected GHC (1969) concerns a rational sub-Hodge structure
  $L\subset H^k(X,\mathbb Q)$ of Hodge coniveau $\ge c$. It predicts a closed subset
  $Z$ of codimension $\ge c$ with $L\subset\ker(H^k(X)\to H^k(X\setminus Z))$.
- With $L=H$, $k=4$, and $c=1$, this is the repo's statement.
- The converse direction (supported on a divisor implies Hodge coniveau $\ge1$) is easy:
  Gysin maps shift Hodge types by $(1,1)$.
- The conjecture is open here. Diamond reports failing "thus far" to settle a Zariski-open
  set of these sextics, and the book says "the general even-sextic case remains open".

### C3. The K3 application

Voisin (2015, pp. 513–515) gives the following chain:

- If $H^4(X,\mathbb Q)^+$ has geometric coniveau 1 for the **general** invariant
  sextic, then it is "parameterized by 1-cycles" (her Def. 0.3).
- This step uses her Remark 0.5 for the **very general** member.
- Her Theorem 3.3 then gives $\mathrm{CH}_0(X)^+_0=0$.
- Her Lemma 3.5 then answers **Question 3.4**, whether $\mu^-_S=0$, for K3 surfaces that
  are double covers of $\mathbb P^2$ branched along a sextic.
- Lemma 3.5 uses the Shioda sextic $f(X)-f(Y)$, with a different involution of the
  same type: $i(X,Y)=\sqrt{-1}\,(Y,-X)$.

Nuances:

- Voisin poses this as a *question*, implied by the generalized Bloch conjecture and first
  studied in her 1994 paper "Remarks on zero-cycles of self-products of varieties"
  (ref. [16] there). The repo calls it "Voisin's conjecture". I could not read the linked
  1994 PDF, which is a scanned image, so I have not checked its wording.
- Diamond also notes that "parameterized by 1-cycles" is stronger than geometric coniveau
  1. They agree for general sextics (Voisin's Remark 0.5), which is the case the
  implication needs.

### C4. The algebraic reformulation

Statement (Diamond 2026; book Ch. 1, which gives a self-contained proof). Fix a smooth
even sextic $F$. Then $H\subset N^1H^4(X,\mathbb Q)$ if and only if, for every
$Y$-odd $A$ of degree 12, there is a rational vector field $v$ with the following
properties:

- its components are homogeneous of degree 7;
- their common denominator is not divisible by $F$;
- $F^3$ divides $A-2\,dF(v)+F\operatorname{div}(v)$ in $\mathbb C[Z]_{(F)}$.

(The original formulation also uses $q=1$, and Diamond's v3 notes that $q=2$
suffices.)

The steps, and what I checked:

- **Targets span $H_\mathbb C$.** By Griffiths' residue theorem, residues of
  $A\Omega/F^{3}$ with $\deg A=12$ fill $F^2H^4_{\rm prim}$. They are τ-invariant
  exactly when $A$ is $Y$-odd, since $\Omega$ changes sign. The $q=1$ target
  $A$ is the $q=2$ target $AF$. The invariant $F^2$ part plus its complex
  conjugate is all of $H_{\mathbb C}$, because there is no $(4,0)$ part. The
  hyperplane class $h^2$ is algebraic anyway.
  - *Checked:* the degree bookkeeping, $\tau^*\Omega=-\Omega$, and the inclusion of the
    $q=1$ targets.
- **Rationality.** $N^1$ is a $\mathbb Q$-subspace, so $H_\mathbb C\subset
  N^1\otimes\mathbb C$ implies $H\subset N^1$. Finitely many supports suffice, and
  their union is again a divisor.
- **Supports are hypersurface sections.** By Grothendieck–Lefschetz, $\operatorname{Pic}X=
  \mathbb Z\cdot\mathcal O(1)$, so every divisor of $X$ is cut out by some homogeneous
  $D$ not divisible by $F$.
- **"Vanishes off $V(D)$" implies "a certificate exists".** This is book Ch. 1, proof of
  1⇒2, and Diamond's Construction 2.14.
  - Reduce the pole order on the affine set $U=\mathbb P^5\setminus V(D)$. Because $X$
    is smooth, the Nullstellensatz puts a power of $D$ in the Jacobian ideal.
  - Then use Grothendieck's algebraic de Rham theorem on the affine variety
    $X\setminus V(D)$.
  - A form with poles of order $\le q$ along $X$ is $-\iota_N\Omega/(F^qD^m)$ for a
    polynomial tuple $N$ (twisted Euler sequence).
  - *Checked:* each step uses only standard results. The finer claim that $D_{\rm red}^q$
    suffices uses more Hodge theory, but plain existence does not need it.
- **"A certificate exists" implies "vanishes off $V(D)$".** The key identity
  $\omega_A-d\beta=K_A(v)\,\Omega/F^{q+1}$, with $\beta=-\iota_v\Omega/F^q$, shows that
  $\omega_A$ is exact plus regular along $X$ away from $V(D)$. Its residue therefore
  vanishes there.
  - *Checked:* the identity matches the cleared polynomial in Lean, and three explicit
    examples verify by computer (`hodge-tutorial/scripts/check_certificates.py`).

### C5. The Lean contract

`Verify F A d q D N Q` requires the following, with no other conditions:

- $F\ne0$, homogeneous of degree $d$;
- $A$ homogeneous of degree $d(q+1)-(n+1)$, which is $6q$;
- $D\ne0$ homogeneous, with each $N_i$ homogeneous of degree $\deg D+dq-n$, which
  is $\deg D+6q-5$;
- `IsRelPrime F D`: no common non-unit factor, which for irreducible $F$ means
  $F\nmid D$;
- the identity

  $$
  A D^2-q\,D\sum_i N_i\partial_iF+F\Big(D\sum_i\partial_iN_i-\sum_iN_i\partial_iD\Big)=F^{q+1}Q .
  $$

The left side is $D^2\big(A-q\,dF(v)+F\operatorname{div}v\big)$ for $v=N/D$, and
`localization_identity` proves the bridge. No degree bound is imposed, and $Q$ may be
nonzero.

**Gap: smoothness is not in the statement.** For a singular $F$, a Lean proof would
still be a correct algebraic theorem, but it would lose its Hodge-theoretic meaning.
Smoothness of each instance is argued in prose (usually good reduction mod 5, or a
maximum-modulus estimate). `scripts/validate-records.py` and the solve pipeline do not
check it. A published machine check (for example, a Gröbner certificate that the Jacobian
ideal mod p defines the empty set) would close this.

### C6. In what sense is this "effective"?

- **Verification is finite and exact.** A certificate is finitely many polynomials, and
  checking it is polynomial arithmetic.
- **A fixed denominator gives linear algebra.** For a fixed $D$, existence is a linear
  system in the coefficients of $N$ and $Q$ (book Ch. 5; Diamond calls it "amenable
  to computer-aided search").
- **Varying the denominator does not.** With $D$ varying, the system is bilinear and
  $\deg D$ is unbounded.
  - For each bound on $\deg D$, existence is a first-order statement over $\mathbb C$,
    hence decidable in principle by elimination. This is my observation, not a claim in
    the sources.
  - With no bound, a search halts exactly when a certificate exists. It cannot prove
    non-existence, and no paper claims decidability or a degree bound.
- **Non-constructive proofs are accepted.** The Lean theorem is an existence statement,
  so most recent solves (traces over finite field extensions, lifting) never exhibit
  $D$. "Effective" here means *formally verified*, not *explicit*.

### C7. What solving instances proves

- Each instance fixes a special $F$ (with built-in structure) and **one** target $A$.
- The GHC for one $F$ needs a basis of all $208+866=1074$ invariant targets, or a
  theorem covering them. The book has such theorems for several families: quadratic nets,
  two-reflection sextics, the paired-exchange family, and others.
- **Special sextics do not settle the general one.** Structured $F$ lie in proper closed
  subsets of the 235-dimensional space of even sextics. The book's specialization theorem
  goes the other way: a certificate over the function field of a family gives
  certificates for its smooth members.
- So Voisin's application needs a construction for the generic even sextic, which is the
  open frontier.
- The instances are best read as a test bed for methods.

---

## Suggested follow-ups for the project

These would be documentation or maintenance PRs, separate from any solve.

1. In `docs/overview.md`, say "Voisin's question (Question 3.4 of the 2015 paper)" rather
   than "Voisin's conjecture", and note that the implication concerns the very general
   sextic.
2. State in the overview or contract that smoothness of $F$ lies outside the Lean
   statement, and publish a reproducible smoothness check per instance.
3. Say once, plainly, that "effective" means finitely verifiable certificates, with no
   known degree bound.

## How this was checked

- **Voisin 2015:** read the PDF text of the relevant passage (pp. 513–515) and the
  definitions (Def. 0.3, Rem. 0.5). The 1994 paper's PDF is a scanned image and was not
  read.
- **Diamond, arXiv 2603.29157:** read the abstract page (v1 March, v2 August, v3 November
  2026) and the v2 HTML, partly through a summary. Theorem 3.16 was not seen verbatim. The
  statements relied on above (the equivalence for each fixed smooth $F$, $q=2$
  sufficing, no degree bound) are consistent with book Ch. 1.
- **Book Ch. 1 and the Lean contract** (`Verify.lean`, `HodgeTestbed/Algebra.lean`): read
  in full for the parts used.
- **Computations:** [`hodge_numbers.py`](hodge-tutorial/scripts/hodge_numbers.py) and
  [`check_certificates.py`](hodge-tutorial/scripts/check_certificates.py).
