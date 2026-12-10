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

The terminal quotient dimensions are zero for both unmixed triples and for $X_0,X_1,X_2,Y_2$ (872, 34, 0 in degrees 3, 4, 5). Indices $0,1,2,3,4,5$ mean $X_0,X_1,X_2,Y_0,Y_1,Y_2$. Exactly five of the 15 four-component supports are still open: `0123`, `0124`, `0345`, `1345`, `2345`. Five- and six-component searches remain available as well.

**Resume with `0123`.** Its necessary denominator locus over the complex numbers is finite and could be empty. In its dyadic model the only possible residue is $p=e_3$, giving $Q=X_1^2$. Every lift within $v_2(x-p)\ge1$ and every lift at absolute ramification index two has been excluded. The next untested index is three. Start from $x=p+\pi u+\pi^2v+\cdots$ with $v_2(\pi)=1/3$. Keep the unit $2/\pi^3$ free, include the divided quartic in the equations, and use the full numerator system on any surviving denominator. A residue vector is only a necessary condition.

```sh
OPENBLAS_NUM_THREADS=1 python -u research/cyclic-triple-residual/octic_component_support.py --dyadic-point
```

The replay reconstructs the integral quadrics, the point and the coefficientwise divided quartic in `four_component_point(special_field())`. These are the inputs for the next valuation calculation. For an independent characteristic-zero route, run the same program with `--support 0123 --through 4` to extend the verified 1,508-dimensional cubic quotient at 101. The quartic dimension on this support is unverified at this checkpoint.

## What is established

- Every homogeneous certificate denominator over the complex numbers has degree at least eight, including denominators mixing symmetry characters. [Unrestricted lower bound](unrestricted-septic-and-octic-section.md)
- In the invariant octic search, the first identity admits a known lift $D_*,N_*$ and cubic Jacobian adjustments. A fixed rational denominator can be tested by solving a linear system for a common numerator in the two ordinary identities. [Parametrization and fixed-denominator test](first-octic-direction.md)
- The five-adic results eliminate all support sizes at most three in the 36-coordinate residue model, all six single-component reductions and every product of an invariant quadratic with a diagonal sextic. These are restrictions over $\mathbb Q_5$. [Sparse census](octic-three-coordinate-residues.md) · [Single components](octic-single-component-residues.md) · [Diagonal products](octic-diagonal-product-residues.md)
- The cover-coefficient approach allows an independent 14-dimensional kernel adjustment. Five full two-component cover images are excluded over the complex numbers. [Cover-image calculation](octic-cover-slices.md)
- For earlier constructive work and other approaches, see the [partial current](formal-partial-current.md), the [historical research log](README.md), the [branch and discussion audit](discussion-coverage.md), and the [instance discussion](https://github.com/hodge-computer/sextics/discussions/155).

## Keeping the handoff current

When a calculation advances, record the field, family, result, replay command and first unresolved case here. Keep the replay and proof note in the same research checkpoint. If a run stops mid-case, record the last verified case and the exact restart command. A timeout or a positive-dimensional graded piece alone does not establish that a certificate exists.
