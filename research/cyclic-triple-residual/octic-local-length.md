# The invariant octic support 0123 has empty generic fiber

For the [protected target](../../data/cyclic-triple-residual/instance.rec), there is no fully diagonal-invariant degree-eight certificate with a cubic correction field supported on $X_0,X_1,X_2,Y_0$. This holds over the complex numbers, including all algebraic coefficients and all dyadic ramification indices. The scalar of the distinguished denominator and the ordinary numerator remain free.

## Local equations

Use the 26 homogeneous coordinates and the integral necessary quadrics of the [component-support calculation](octic-component-support.md). Its coefficientwise divided quartic forces the entire geometric special fiber into the single point $p=e_3$. Work over the integers localized at two. In the chart $x_3=1$ let $z$ be the other 25 coordinates and let $B$ be the quotient by the 68 quadrics and the divided quartic, localized at $(2,z)$. The row operations used to obtain these equations have sufficient tracked precision to recover each quadric modulo 32 and the divided quartic modulo 16.

Put $U=B/16B$ and $I=(z)U$. The table gives the dimensions over the binary field of the four successive quotients by powers of two in $U/I^{d+1}$. Each truncated ring is already local since both 2 and every displacement coordinate are nilpotent.

| Displacement order $d$ | Layer 1 | Layer 2 | Layer 3 | Layer 4 | Length |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 0 | 0 | 0 | 1 |
| 1 | 8 | 1 | 0 | 0 | 9 |
| 2 | 23 | 2 | 0 | 0 | 25 |
| 3 | 39 | 4 | 0 | 0 | 43 |
| 4 | 49 | 5 | 1 | 0 | 55 |
| 5 | 56 | 5 | 2 | 0 | 63 |
| 6 | 59 | 5 | 2 | 0 | 66 |
| 7 | 59 | 5 | 2 | 0 | 66 |

The natural surjection from order seven to order six has kernel $I^7/I^8$. Equality of lengths gives $I^7=I^8$, and Nakayama's lemma gives $I^7=0$ since $I$ is in the maximal ideal. Thus order six already computes $U$. Its fourth layer is $8U$, which vanishes. In $B$ this says $8B=16B=2(8B)$. A second application of Nakayama gives $8B=0$.

If the projective necessary equations had a complex point, they would have a point over a number field. At a prime above two it specializes by projectivity, and the special-fiber calculation puts it at $p$. Its valuation ring would then receive a local map from $B$, which is impossible since eight is nonzero there. This argument excludes even arbitrarily ramified lifts.

## Exact replay

From the repository root run the following with assertions enabled:

```sh
OPENBLAS_NUM_THREADS=1 python -u research/cyclic-triple-residual/octic_local_length.py
```

The [replay](octic_local_length.py) builds an additive presentation at each order over the integers modulo sixteen. Given additive generators $b$ of the preceding truncation, use $1$ and $z_i b$ as generators. Impose each previous additive relation in each $z_i$ block, the commutations $z_i(z_j b')=z_j(z_i b')$ for generators $b'$ two orders back, and the original equations truncated at the current order. These relations present the desired quotient: every positive-degree monomial has a first factor, and all choices of that factor agree by the commutations. Multiples of the defining equations with positive-degree multiplier follow from the preceding truncation in a first-factor block. Constant multiples are imposed directly.

Unit pivots are eliminated with binary carries in all four digits, and their projections to the remaining generators are checked. The even rows then give the layer dimensions by elimination in increasing pivot valuation. The verifier independently recomputes the first two layers with the existing modulo-four implementation. It also checks the ramified example $z^3=2$, which has stable layers $(3,3,3,3)$, and the quotient obtained by further imposing $z^5=0$, which has layers $(3,2,0,0)$.
