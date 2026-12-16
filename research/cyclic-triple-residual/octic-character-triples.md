# A single-character octic denominator needs at least four correction components

For the [fixed target](../../data/cyclic-triple-residual/instance.rec), suppose a degree-eight denominator transforms by one character under the three recorded diagonal symmetries. Write its first-identity parametrization as $D=tD_*+V(F)$ modulo $F$. A complex certificate requires at least four nonzero components of the cubic correction $V$ in every representative. Projecting a correction field onto the denominator character preserves every zero component and still represents the same denominator class. The [invariant case](octic-component-support.md) was known. The [cyclic descent](octic-cyclic-descent.md) rules out all characters with nonzero first coordinate. Here we check the remaining five nontrivial characters in their entirety on every support of size at most three.

For a monomial with exponent vector $m$ in the order $X_0,X_1,X_2,Y_0,Y_1,Y_2$, its three weights are $m_2$ modulo three, $m_0+2m_5$ modulo three, and $m_3+m_4+m_5$ modulo two.

## Necessary equations

The [multiplication-by-source calculation](first-octic-direction.md) puts the unique non-Jacobian direction $D_*$ in trivial character. For a denominator of any of the five characters here, $D=V(F)$, with each cubic component of the required weight. Euler multiples may be absorbed into $V$. Use the normalized first equation $N(F)=AD$. The difference $N-AV$ is a syzygy of the partial derivatives of $F$. They form a regular sequence, so every component of this syzygy belongs to the Jacobian ideal $J(F)$ by the Koszul relations. The second ordinary identity reduced modulo $J(F)$ therefore requires
$$
 A\sum_{i,j} V_i V_j F_{ij}=0 \quad\text{in the degree-sixteen part of }R/J(F).
$$
Indeed $D,F$, and all $F_i$ vanish in this quotient. This argument gives necessary quadrics before imposing any further restrictions on the common numerator.

For each character and each of the 20 triples, keep all allowed cubics on that triple **before** fixing any Euler gauge. Every smaller support lies in a triple. The verifier checks that the Jacobian columns have their full characteristic-zero rank modulo 101 using the complete-intersection Hilbert series. It then eliminates those columns from the Hessian system at 101. Thus all finite-field equations used are reductions of rational necessary equations integral at 101. A zero graded quotient piece proves emptiness over the complex numbers by full rank of its monomial multiples.

| Character | Triples vanishing by the cubic test | First zero at degree four | First zero at degree five |
| --- | ---: | ---: | ---: |
| $(0,0,1)$ | 0 | 16 | 4 |
| $(0,1,0)$ | 5 | 15 | 0 |
| $(0,1,1)$ | 2 | 18 | 0 |
| $(0,2,0)$ | 0 | 16 | 4 |
| $(0,2,1)$ | 7 | 12 | 1 |

For example, character $(0,0,1)$ on $X_1,Y_0,Y_1$ has quotient dimensions 1,184, 1,561, 0 in degrees three through five. All 100 cases reach zero. Mixed-character denominators require separate equations.

## Replay

From the repository root run the [character test](octic_character_triples.py) with assertions enabled:

```sh
OPENBLAS_NUM_THREADS=1 python -u research/cyclic-triple-residual/octic_character_triples.py
```

The program reconstructs the equations from the pinned polynomial, prints the dimensions on each triple, and verifies the table.
