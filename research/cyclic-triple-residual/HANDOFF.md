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

The [component-support calculation](octic-component-support.md) is over the complex numbers. Write $D=tD_*+V(F)$ modulo $F$. Every cubic field representing a certificate needs at least four nonzero components, and at least one entire triple $X_0,X_1,X_2$ or $Y_0,Y_1,Y_2$. In the original Euler gauge, its dyadic residue is $Q E_X$ with $Q$ a nonzero invariant quadratic. The scalar $t$ and the ordinary numerator are free in the proof. The preceding five-adic checkpoint is [15650feb](https://github.com/hodgepodgeconjecture/sextics/commit/15650febe344506ede0fbf39b8be49c19266374e).

From the repository root, with Python 3, NumPy, SciPy, SymPy and a C++17 compiler, replay the support theorem:

```sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python -u "$d/octic_component_support.py"
```

The terminal quotient dimensions are zero for both unmixed triples and for $X_0,X_1,X_2,Y_2$ (872, 34, 0 in degrees 3, 4, 5). Indices $0,1,2,3,4,5$ mean $X_0,X_1,X_2,Y_0,Y_1,Y_2$. The [local length proof](octic-local-length.md) excludes the entire support `0123` over the complex numbers. Its unique possible dyadic residue is $p=e_3$. At displacement orders six and seven the chart modulo sixteen has the same additive layers $(59,5,2,0)$ and length 66. The local ring is killed by eight. This covers all ramification indices.

```sh
OPENBLAS_NUM_THREADS=1 python -u research/cyclic-triple-residual/octic_local_length.py
```

The [graded quotient proof](octic-graded-support.md) excludes supports `0124` and `2345` over the complex numbers. Their degree-five pieces vanish at 101. Only two of the 15 four-component supports remain open here: `0345` and `1345`. Both contain the full $Y$ triple. A four-component field containing the full $X$ triple is now excluded in every case. Five- and six-component searches remain open.

**Resume with `0345`**, the full $Y$ triple and $X_0$. Its 28 parameters yield 66 quadrics and a 2,212-dimensional cubic quotient. Support `1345` ($X_1$ with the $Y$ triple) has 31 parameters, 63 quadrics and cubic quotient dimension 3,503. From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python -u research/cyclic-triple-residual/octic_support_grevlex.py 0345
```

On `1345`, all six possible pairs of transverse coordinates have been excluded. Any field uses at least three transverse components. The [shared-numerator replay](octic-1345-shared-numerator.md) exports an integral cubic and an extra quadric for $t\ne0$. Analyze the 66 quadrics on $t=0$ separately from the strengthened 64-quadric chart on $t\ne0$. The earlier 63 quadrics alone leave at least 41,447 dimensions in degree five, even in characteristic zero.

A zero graded piece excludes a whole family. If the quotient persists, test for finiteness and recover any geometric point before testing the original identities with one common numerator.

## What is established

- For any degree-eight denominator that transforms by one character under all three diagonal symmetries, the correction field needs at least four nonzero components. All 100 triples in the five nontrivial characters fixed by the cyclic rotation have empty complex denominator locus. [Character-by-character proof and replay](octic-character-triples.md)

- If $X_2\mapsto\zeta_3X_2$ scales a denominator by $\zeta_3^r$ for $r=1,2$, a certificate would descend to an invariant denominator under this rotation in degree $d-r$. Thus both nontrivial cyclic classes are excluded in degree eight, including mixtures of the other symmetry characters within each class. [Cyclic descent proof](octic-cyclic-descent.md)

- Across all component supports, $Z_i$ must fail to divide $V_i$ for at least two indices. All six single-exception families have zero degree-six quotient at 101. The dyadic residue preserves every coordinate hyperplane, so at least two of its tangencies have to disappear in a characteristic-zero lift. [Coordinate tangency proof and replay](octic-coordinate-tangency.md)

- Every homogeneous certificate denominator over the complex numbers has degree at least eight, including denominators mixing symmetry characters. [Unrestricted lower bound](unrestricted-septic-and-octic-section.md)
- In the invariant octic search, the first identity admits a known lift $D_*,N_*$ and cubic Jacobian adjustments. A fixed rational denominator can be tested by solving a linear system for a common numerator in the two ordinary identities. [Parametrization and fixed-denominator test](first-octic-direction.md)
- The five-adic results eliminate all support sizes at most three in the 36-coordinate residue model, all six single-component reductions and every product of an invariant quadratic with a diagonal sextic. These are restrictions over $\mathbb Q_5$. [Sparse census](octic-three-coordinate-residues.md) · [Single components](octic-single-component-residues.md) · [Diagonal products](octic-diagonal-product-residues.md)
- The cover-coefficient approach allows an independent 14-dimensional kernel adjustment. Five full two-component cover images are excluded over the complex numbers. [Cover-image calculation](octic-cover-slices.md)
- For earlier constructive work and other approaches, see the [partial current](formal-partial-current.md), the [historical research log](README.md), the [branch and discussion audit](discussion-coverage.md), and the [instance discussion](https://github.com/hodge-computer/sextics/discussions/155).

## Keeping the handoff current

When a calculation advances, record the field, family, result, replay command and first unresolved case here. Keep the replay and proof note in the same research checkpoint. If a run stops mid-case, record the last verified case and the exact restart command. A timeout or a positive-dimensional graded piece alone does not establish that a certificate exists.
