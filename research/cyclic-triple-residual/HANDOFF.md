# Resume the cyclic triple residual research

**Status:** open. The goal is a certificate for the [fixed instance](../../data/cyclic-triple-residual/instance.rec), with source $A=X_0^3Y_0^3$ and $q=1$. A solution must meet the [formal contract](../../formal/README.md). The active search concerns homogeneous degree-eight denominators. The strongest component results are in the fully diagonal-invariant class. Other symmetry classes, mixtures of characters, and higher degrees are tracked below.

## Starting a fresh chat

Paste this:

> Continue the cyclic-triple-residual research in the GitHub fork hodgepodgeconjecture/sextics on branch codex/cyclic-residual-currents. Read research/cyclic-triple-residual/HANDOFF.md from the latest branch head. Run the indicated next calculation, check it against the fixed target, and update the handoff with the verified result.

The live reference is the head of that branch. From a fresh checkout of the fork:

```sh
git fetch origin codex/cyclic-residual-currents
git switch --track origin/codex/cyclic-residual-currents
git rev-parse HEAD
```

For an existing checkout on the research branch, fetch and inspect `git status -sb` and `git log --left-right HEAD...origin/codex/cyclic-residual-currents` before synchronizing. A divergent checkout may contain other work. The protected instance record used here has SHA-256 `79ca990e5f76fc799a64081cc8b610e51b4a7b1b27843e33f1456ac01c85d41d`.

## Active checkpoint and next calculation

The [component-support calculation](octic-component-support.md) concerns fully diagonal-invariant octic denominators over the complex numbers. Write $D=tD_*+V(F)$ modulo $F$. Every cubic field representing a certificate needs at least four nonzero components, and at least one entire triple $X_0,X_1,X_2$ or $Y_0,Y_1,Y_2$. In the original Euler gauge, its dyadic residue is $Q E_X$ with $Q$ a nonzero invariant quadratic. The scalar $t$ and the ordinary numerator are free in the proof. The preceding five-adic checkpoint is [15650feb](https://github.com/hodgepodgeconjecture/sextics/commit/15650febe344506ede0fbf39b8be49c19266374e).

From the repository root, with Python 3, NumPy, SciPy, SymPy, PyYAML and a C++17 compiler, replay the support theorem:

```sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python -u "$d/octic_component_support.py"
```

The terminal quotient dimensions are zero for both unmixed triples and for $X_0,X_1,X_2,Y_2$ (872, 34, 0 in degrees 3, 4, 5). Indices $0,1,2,3,4,5$ mean $X_0,X_1,X_2,Y_0,Y_1,Y_2$. The [local length proof](octic-local-length.md) excludes the entire support `0123` over the complex numbers. Its unique possible dyadic residue is $p=e_3$. At displacement orders six and seven the chart modulo sixteen has the same additive layers $(59,5,2,0)$ and length 66. The local ring is killed by eight. This covers all ramification indices.

```sh
OPENBLAS_NUM_THREADS=1 python -u research/cyclic-triple-residual/octic_local_length.py
```

The [graded quotient proof](octic-graded-support.md) excludes supports `0124`, `2345`, and `0345` over the complex numbers. Their degree-five pieces vanish at 101. **Only `1345` remains among the 15 fully invariant four-component supports.** Its components are $X_1,Y_0,Y_1,Y_2$. Five- and six-component searches remain open.

**Resume with `1345`.** Any certificate on this support needs at least three transverse components, and must satisfy the [shared-numerator equation](octic-1345-shared-numerator.md). The earlier 63 quadrics alone leave at least 41,447 dimensions in degree five, even in characteristic zero. At $t=0$ use the 66 specialized quadrics. At $t\ne0$ use the strengthened 64-quadric chart. A further 1,290-term quartic holds on both charts. It is independent of all quadratic multiples of the 64 quadrics on the nonzero chart in homogeneous degree four. The exporters below give primitive integer equations and parameter labels.

```sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python -u "$d/octic_shared_cubic.py" --output shared-equations.json
python -u "$d/octic_shared_quartic.py" --output shared-quartic.json
```

The case with $Y_1$ tangent is excluded (dimensions 1,548, 924, 4, 0). Thus at least one of $x_{17},x_{21},x_{23},x_{24}$ is nonzero. Use these affine charts to search for actual denominators, with the shared-numerator constraints above. If continuing component elimination, the open three-transverse choices are `145` and `345` (both cubic quotient dimensions 1,818) and `134` (2,668). For example, run `octic_support_grevlex.py 1345 --allow-transverse 145 --through 6`. A field transverse on all four coordinates is also possible.

**Current constructive calculation.** Use the [finite difference projection and dyadic chart replay](octic-1345-difference-projection.md). For $d=L_0-L_1$ and $e=L_0-L_2$, each projective direction $[d:e]$ leaves a finite denominator fiber of length at most 1,088. The three tangential quadratics must be pairwise distinct. The family $d=aY_0^2$, $e=bX_1^2$ is empty. Eight full shared-numerator fits returned no candidate. On the nonzero-$t$ chart every dyadic lift has first normal order $0<h\le1/2$. Both anchor coefficients and $e$ vanish at order $1+h$. A divided quartic rules out the entire former $h>1/2$ branch, for all ramification indices. Its replay checks all 46,376 coefficients.

**Current ramification bound.** The [index-six proof and index-independent restrictions](octic-1345-index-six.md) exclude every dyadic denominator of absolute ramification index at most six on support 1345, for arbitrary residue degree and $t$. All five orders at six close in 20 charts (59 with contained supports retained). The two chart tests at $a=1$ and $a=E-1$ also transfer to all $E\ge6$. Here $a=Eh$ and $h$ is the first normal valuation with $v(2)=1$.

**Current all-index calculation.** A new divided quartic on the specialized 66 equations closes $h>1/2$ at $t=0$, completing the upper bound $h\le1/2$ for every $t$. For $0<h<1/2$, normalization at the half-weight chart puts every candidate at the single pure-normal point $[e_{22}]$ in the 31-coordinate $W$ basis. The specialized quartic also eliminates this point at $t=0$, forcing $h=1/2$ and even $E\ge8$ on that chart. A surviving interior point at $t\ne0$ reduces to $[X_1^2:0]$ in the finite difference projection. The center can be nonzero on the separate boundary $h=1/2$. Run from the repository root

```sh
export OPENBLAS_NUM_THREADS=1
p=research/cyclic-triple-residual
python -u "$p/octic_1345_index_four.py" --through 6
python -u "$p/octic_1345_index_independent.py"
python -u "$p/octic_1345_divided_quartic.py"
```

**Next calculation.** For the interior interval, work on the nonzero-$t$ half-weight chart at $[e_{22}]$. Set that normal coordinate to one and translate the other coordinates to this residue. All 29,728 leading quartics from the 64 quadratic equations vanish at this point. Add the independent 1,290-term shared-numerator quartic **before** taking integral row combinations. Test whether a divided relation is a unit there, or recover and verify a characteristic-zero lift. Keep the boundary $h=1/2$ as a separate case. At index seven only $h=2/7,3/7$ are left, both on that one nonzero-$t$ chart.

A zero graded piece excludes a whole family. If the quotient persists, test for finiteness and recover any geometric point before testing the original identities with one common numerator.

## What is established

- For any degree-eight denominator that transforms by one character under all three diagonal symmetries, the correction field needs at least four nonzero components. All 100 triples in the five nontrivial characters fixed by the cyclic rotation have empty complex denominator locus. [Character-by-character proof and replay](octic-character-triples.md)

- If $X_2\mapsto\zeta_3X_2$ scales a denominator by $\zeta_3^r$ for $r=1,2$, a certificate would descend to an invariant denominator under this rotation in degree $d-r$. Thus both nontrivial cyclic classes are excluded in degree eight, including mixtures of the other symmetry characters within each class. [Cyclic descent proof](octic-cyclic-descent.md)

- For fully diagonal-invariant octics on any component support, $Z_i$ must fail to divide $V_i$ for at least two indices. All six single-exception families have zero degree-six quotient at 101. The dyadic residue preserves every coordinate hyperplane, so at least two of its tangencies have to disappear in a characteristic-zero lift. [Coordinate tangency proof and replay](octic-coordinate-tangency.md)

- Every homogeneous certificate denominator over the complex numbers has degree at least eight, including denominators mixing symmetry characters. [Unrestricted lower bound](unrestricted-septic-and-octic-section.md)
- In the invariant octic search, the first identity admits a known lift $D_*,N_*$ and cubic Jacobian adjustments. A fixed rational denominator can be tested by solving a linear system for a common numerator in the two ordinary identities. [Parametrization and fixed-denominator test](first-octic-direction.md)
- The five-adic results eliminate all support sizes at most three in the 36-coordinate residue model, all six single-component reductions and every product of an invariant quadratic with a diagonal sextic. These are restrictions over $\mathbb Q_5$. [Sparse census](octic-three-coordinate-residues.md) · [Single components](octic-single-component-residues.md) · [Diagonal products](octic-diagonal-product-residues.md)
- The cover-coefficient approach allows an independent 14-dimensional kernel adjustment. Five full two-component cover images are excluded over the complex numbers. [Cover-image calculation](octic-cover-slices.md)
- For earlier constructive work and other approaches, see the [partial current](formal-partial-current.md), the [historical research log](README.md), the [branch and discussion audit](discussion-coverage.md), and the [instance discussion](https://github.com/hodge-computer/sextics/discussions/155).

## Keeping the handoff current

When a calculation advances, record the field, family, result, replay command and first unresolved case here. Keep the replay and proof note in the same research checkpoint. If a run stops mid-case, record the last verified case and the exact restart command. A timeout or a positive-dimensional graded piece alone does not establish that a certificate exists.
