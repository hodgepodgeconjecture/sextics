# An invariant octic certificate must move at least two coordinate hyperplanes

Consider the [fixed target](../../data/cyclic-triple-residual/instance.rec) and the invariant octic parametrization $D=tD_*+V(F)$ modulo $F$. If a complex certificate exists on this family, then $Z_i$ fails to divide the cubic $V_i$ for at least two indices $i$. Equivalently, the correction field $V$ is transverse at the generic point of at least two coordinate hyperplanes. This applies even when all six components are nonzero. Changing the Euler representative adds a multiple of $Z_i$ to $V_i$ and preserves the condition.

This family is worth checking because the [reduction of the correction field at two](octic-component-support.md) has the form $Q E_X$. That residue preserves every coordinate hyperplane. The calculation below therefore requires at least two tangencies of the residue to disappear in characteristic zero.

## Exact calculation

For one exceptional index $j$, admit every cubic monomial of the required weight in $V_j$. In each other component keep every such monomial divisible by its own coordinate. Fix the standard Euler gauge and allow the distinguished coefficient $t$ and the full numerator freedom. These choices exhaust the fields tangent outside $j$. For $X_2$, every permitted cubic monomial already has the factor $X_2$, by the order-three character.

Project the ordinary coefficient equations as in the [component-support proof](octic-component-support.md). Select integral primitive rows independent modulo 107. Saturate the selected row span at 101 with tracked precision and compute each graded quotient over the field with 101 elements. A zero sixth graded piece means that the corresponding integral multiples have full rank in degree six over the rationals. There is consequently no projective complex common zero. This argument uses only necessary equations and permits arbitrary common numerators.

| Only possible transverse component | Parameters including $t$ | Independent quadrics used | Quotient dimensions in degrees 3, 4, 5, 6 |
| --- | ---: | ---: | --- |
| $X_0$ | 22 | 75 | 524, 371, 3, 0 |
| $X_1$ | 25 | 79 | 1,084, 987, 15, 0 |
| $X_2$ (all tangent) | 21 | 66 | 516, 371, 3, 0 |
| $Y_0$ | 25 | 82 | 875, 635, 14, 0 |
| $Y_1$ | 25 | 73 | 1,100, 529, 3, 0 |
| $Y_2$ | 23 | 72 | 710, 443, 3, 0 |

From the repository root, replay all six cases with assertions enabled:

```sh
export OPENBLAS_NUM_THREADS=1
for j in 0 1 2 3 4 5; do
  python -u research/cyclic-triple-residual/octic_component_support.py --transverse "$j" --through 6 || exit 1
done
```

The first possible families have two transverse components chosen among $X_0,X_1,Y_0,Y_1,Y_2$. A putative point on such a family still has to satisfy both ordinary identities with one numerator.
