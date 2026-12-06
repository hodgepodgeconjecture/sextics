# Resume the cyclic triple residual research

**Status:** open. The goal is a certificate for the [fixed instance](../../data/cyclic-triple-residual/instance.rec), with source $A=X_0^3Y_0^3$ and $q=1$. A solution must meet the [formal contract](../../formal/README.md). The current search concerns fully diagonal-invariant homogeneous denominators of degree eight. Other degree-eight denominators and higher degrees remain possible.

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

From the repository root, with Python 3, NumPy, SymPy and a C++17 compiler, replay the support theorem:

```sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python -u "$d/octic_component_support.py"
```

The terminal quotient dimensions are zero for both unmixed triples. The mixed triples and the nine four-component families omitting a coordinate on each side are covered by the dyadic argument. Indices $0,1,2,3,4,5$ mean $X_0,X_1,X_2,Y_0,Y_1,Y_2$. Six four-component supports meet the residue plane: `0123`, `0124`, `0125`, `0345`, `1345`, `2345`.

Start the next test on `0125`, the smallest of those slices. It has 24 parameters, 72 independent necessary quadrics and cubic quotient dimension 872 at 101. The following command rebuilds the equations from the protected input and continues through degree five. A zero quotient excludes the support; if a quotient persists, keep its dimension and test the original numerator equations before treating a denominator as a candidate.

```sh
OPENBLAS_NUM_THREADS=1 python -u research/cyclic-triple-residual/octic_component_support.py --support 0125 --through 5
```

## What is established

- Every homogeneous certificate denominator over the complex numbers has degree at least eight, including denominators mixing symmetry characters. [Unrestricted lower bound](unrestricted-septic-and-octic-section.md)
- In the invariant octic search, the first identity admits a known lift $D_*,N_*$ and cubic Jacobian adjustments. A fixed rational denominator can be tested by solving a linear system for a common numerator in the two ordinary identities. [Parametrization and fixed-denominator test](first-octic-direction.md)
- The five-adic results eliminate all support sizes at most three in the 36-coordinate residue model, all six single-component reductions and every product of an invariant quadratic with a diagonal sextic. These are restrictions over $\mathbb Q_5$. [Sparse census](octic-three-coordinate-residues.md) · [Single components](octic-single-component-residues.md) · [Diagonal products](octic-diagonal-product-residues.md)
- The cover-coefficient approach allows an independent 14-dimensional kernel adjustment. Five full two-component cover images are excluded over the complex numbers. [Cover-image calculation](octic-cover-slices.md)
- For earlier constructive work and other approaches, see the [partial current](formal-partial-current.md), the [historical research log](README.md), the [branch and discussion audit](discussion-coverage.md), and the [instance discussion](https://github.com/hodge-computer/sextics/discussions/155).

## Keeping the handoff current

When a calculation advances, record the field, family, result, replay command and first unresolved case here. Keep the replay and proof note in the same research checkpoint. If a run stops mid-case, record the last verified case and the exact restart command. A timeout or a positive-dimensional graded piece alone does not establish that a certificate exists.
