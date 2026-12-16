# Index five on the invariant octic support 1345

The original 63 necessary denominator quadrics for the [protected target](../../data/cyclic-triple-residual/instance.rec) have no projective point over a finite extension of $\mathbb Q_2$ with absolute ramification index five. This covers the fully diagonal-invariant degree-eight support $1345=(X_1,Y_0,Y_1,Y_2)$ for arbitrary $t$ and arbitrary residue degree.

Use the four center and 27 normal coordinates of the [index-four proof](octic-1345-index-four.md). Normalize a point projectively with $v(2)=1$. At least one center is a unit, every normal has positive valuation, and the chart with all normals divisible by two is empty. Thus $h$, the least normal valuation, must be one of the four orders in the table.

| $h$ | Coordinate charts at successive depths | Result of the lifting tests |
| --- | --- | --- |
| $1/5$ | 1, 2 | The two maximal coordinate supports allow first normals only in $\{22\}$ or $\{10,14,20,22\}$. Both children are empty. |
| $2/5$ | 1, 1 | Only center 3 and normal 22 can remain nonzero in the first residue. Their child is empty. |
| $3/5$ | 1, 1 | The same two coordinates survive the initial test. The child at these weights is empty. |
| $4/5$ | 1 | The initial test leaves no covering space with both a center unit and a nonzero first normal. |

Indices refer to the zero-based $W$ coordinates. At the root the lower bounds in uniformizer units are zero for centers and $5h$ for normals. At each node the replay forms the leading quadratic equations and the necessary next-digit equations with $v_\pi(2)=5$. It retains the unknown first coefficient of the unit $2/\pi^5$ after normalization of its residue. The equations are tested over the algebraic closure of the residue field. A residue coordinate that vanishes on a covering space increases its valuation bound by one. A branch ends when it cannot meet both nonzero requirements. For example, at $h=2/5$ the unique child keeps weights zero and two on coordinates 3 and 22, and raises the other centers to one and the other normals to three. None of its residue spaces meets both requirements.

The [replay](octic_1345_index_four.py) reconstructs the 63 quadrics from the target. From the repository root:

```sh
p=research/cyclic-triple-residual
OPENBLAS_NUM_THREADS=1 python -u "$p/octic_1345_index_four.py" --through 5
```

Adding `--all-supports` retains contained coordinate supports as a cross-check. This gives 6, 2, 2 and 1 charts at the four orders, and again leaves no candidate. The shorter calculation uses that a chart for a larger coordinate support contains every lift from a smaller one.

Together with the lower-index exclusions, any number field defining a candidate in this family must have **absolute ramification index at least six at every place above two**. In particular a quintic coefficient field cannot supply a denominator. The certificate remains open.
