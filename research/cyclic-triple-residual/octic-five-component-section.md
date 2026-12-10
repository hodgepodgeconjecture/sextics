# The five-component construction and a finite section for recovering denominators

The fixed target has $q=1$ and $A=X_0^3Y_0^3$. All statements concern fully diagonal-invariant degree-eight denominators $D=tD_*+V(F)$ modulo $F$. We use the cubic splitting $V_i=Z_iH_i+T_i$, where $T_i$ is independent of $Z_i$. The [previous construction](octic-transverse-construction.md) allowed one tangential exception. Here the exceptions are on opposite triples.

## Two exceptions on support 12345

With $V_{X_0}=0$, take
$$
 V= Q E_Y + P X_2\partial_{X_2}+R Y_0\partial_{Y_0}+T,\qquad T_{X_0}=0.
$$
The invariant quadratics $P,Q,R$ vary independently through all four coefficients each. All 14 transverse coefficients allowed on this support are free, including the zero vector. This admits proportional $P,R$. The [verifier](octic_transverse_construction.py) assembles the two ordinary identities before removing the free numerator products and multiples of $F$. On $t=0$ it specializes the denominator and its matching first-identity lift before that elimination.

| Scalar chart | Homogeneous parameters | Independent necessary quadrics | Degree 3 | Degree 4 | Degree 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| $t=0$, rebuilt on this chart | 26 | 66 | 1,560 | 2,730 | 0 |
| $t$ arbitrary | 27 | 63 | 1,953 | 5,544 | 0 |

The entire proposed two-exception family is therefore empty over the complex numbers.

All ranks in the quotient computation are at 101, using 101-integral combinations of rational necessary equations. A zero in degree five implies that every monomial in that degree is in the rational ideal by a full-rank minor. Thus no nonzero complex denominator parameters satisfy those equations. The calculation is homogeneous, so it also covers the cases on the boundaries of the four proposed coefficient charts for $P$.

## A finite projection for all fully invariant octics

A specialized row obtained by imposing a support condition before eliminating numerator products need only hold on that support. For the global conclusion the [projection verifier](octic_tangential_projection.py) starts again from all **62 global ordinary quadrics** in the 36 denominator parameters. Let $b$ be the coefficient of $X_1Y_2^2$ in $V_{X_0}$. Retain the nine linear coordinates
$$
 (H_{X_1}-H_{X_0},\ H_{Y_1}-H_{Y_2},\ b),
$$
where each difference has four coefficients in the invariant quadratic basis. Their common kernel is the 27-dimensional construction above in the standard gauge $H_{Y_2}=0$. The replay checks the ranks of the inclusion and projection matrices and that their product vanishes. Only after constructing a 101-integral basis of the global rational equations does it restrict them to this kernel.

For the global rows the quotient dimensions on the kernel in degrees zero through five are $1,27,316,1980,5860,0$. Let $R$ denote the rational graded ring of the global equations. The dimensions of $R$ modulo the nine forms are bounded above termwise by these modular dimensions. Lift homogeneous representatives of a basis of that quotient. Induction on degree shows that $R$ is generated as a module over the algebra of the nine forms by at most 8,184 such representatives. On each projective image chart, divide each generator by the appropriate power of the chart coordinate. This yields a finite morphism to $\mathbb P^8$ with every geometric fiber of length at most 8,184, including multiplicities. On the whole support `12345`, $b=0$, so the eight difference coefficients suffice. This does not determine which directions belong to the image.

## A finite system on the entire five-component support

In the standard Euler gauge $H_{Y_2}=0$, the only transverse monomial in $V_{X_0}$ is $X_1Y_2^2$. Its coefficient is $q_1$ in the original 36-parameter order, with $q_0=t$. A class admits a representative on support `12345` exactly when $q_1=0$: subtract $H_{X_0}E$ to remove its whole $X_0$ component. Within this hyperplane we now allow **all** tangential and transverse corrections.

Intersect with the [finite section](octic-projection-line.md#a-finite-section-for-the-next-search) $l_1=0$. The coordinate change gives $l_1=q_3$ and $l_0-l_3=q_2-q_5$. The latter is nonzero throughout that section, so set $q_2=1+q_5$. This fixes the projective scale exactly once. Any curve component of the global necessary locus lying on the five-component support meets this section. Isolated points elsewhere are possible.

The [exporter](octic_five_component_section.py) imposes $q_1=q_3=0$ before relaxing the shared-numerator products. There are 1,418 nuisance pivots. Substituting the scale leaves **63 independent affine equations of degree at most two in 33 variables**. A rank-63 minor at 107 certifies independence over the rationals. Specializing the original 62 equations can produce at most 62 independent equations. Every specialized row is necessary; the full output spans the rational projection after the two restrictions. It includes the restrictions of the global necessary equations, since any linear combination canceling the global nuisance columns still cancels their restriction. The resulting candidate locus is finite, possibly empty. The export also restores five linear forms in the common numerator coefficients. In the homogeneous coordinates $x$ they obey $t u+P(x)=0$, where the five entries of $P$ are quadratic. Keeping the same $u$ throughout the second identity gives rows $B(x)+H(x)u=0$. The cubic $tB-HP$ is necessary even on $t=0$ since the elimination uses no division by $t$. The [shared-numerator replay](octic_shared_cubic.py) reconstructs the integral coefficients. In 34 homogeneous variables the 63 quadrics have 2,142 independent cubic multiples at 101, equal to their maximum possible rank over the rationals. The replay exhibits an integral cubic beyond that span, with 1,063 terms before and after fixing the scale. This improves the low-degree equations; a geometric point eliminated solely by the cubic has not been exhibited.

The JSON records the 63 quadrics, the shared-numerator cubic, the free coordinate order and the inverse substitutions. The exporter checks the affine expansion of every row at an integer point with all free coordinates nonzero.

The next calculation is zero-dimensional elimination on these 64 equations, covering the full five-component section. Seek a univariate polynomial and exact coordinate expressions for its roots, or an exact unit-ideal witness. A finite-field factorization can guide reconstruction. Each characteristic-zero candidate still needs one common numerator satisfying both ordinary identities; there is no verified denominator yet.

## Replay

From the repository root with Python, NumPy, SciPy, SymPy, PyYAML and a C++17 compiler, run

```sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/octic_transverse_construction.py" --x2-y0 --zero-t
python "$d/octic_transverse_construction.py" --x2-y0
python "$d/octic_tangential_projection.py"
python "$d/octic_five_component_section.py" --output five-component-section.json
```

The [discussion follow-up](https://github.com/hodge-computer/sextics/discussions/155#discussioncomment-20222779) and its attachment document the preceding boundary and single-exception tests.
