# Graded quotient test on the larger four-component supports

For the [protected instance](../../data/cyclic-triple-residual/instance.rec), consider the fully diagonal-invariant degree-eight family $D=tD_*+V(F)$ modulo $F$. Allow all weight-compatible cubic coefficients on the stated components of $V$, all values of $t$, and a shared numerator with the complete first-equation freedom. The projective complex denominator locus is empty on each support in the table. The component order is $X_0,X_1,X_2,Y_0,Y_1,Y_2$.

| Support | Parameters | Independent necessary quadrics | Degree 3 | Degree 4 | Degree 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0124 | 26 | 68 | 1,508 | 2,161 | 0 |
| 2345 | 27 | 67 | 1,845 | 4,290 | 0 |

The entries are dimensions of homogeneous pieces of the quotient over the field with 101 elements. Each zero gives a full-rank system of multiples of integral necessary equations in degree five. The same rank holds over the rationals, so a projective complex point is impossible. A nonzero intermediate dimension supplies no denominator. The [construction of the quadrics](octic-component-support.md) retains an unrestricted common numerator before taking necessary polynomial consequences.

## How the replay certifies the zero

The [replay](octic_support_grevlex.py) orders monomials by graded reverse lexicographic order. In degree $d$ express the monomials in a basis of their quotient. In degree $d+1$, splitting a monomial as $Z_i M$ gives a substitution whenever $M$ is outside that basis. All monomials in the substitution are later in the same order. This gives a terminating reduction to candidate generators. Equating the possible substitutions for the same monomial imposes exactly the multiples of the degree-$d$ relations. Indeed the degree-$d$ relations are spanned by the nonbasis monomials minus their normal forms. Each variable multiple of each such relation either supplied the chosen substitution or is one of these comparisons.

Only products of a variable with a previous basis monomial need to be retained as operands. The verifier checks that substitutions advance in the monomial order, and performs all products modulo 101. Batched dot products use at most 1,200 products of residues at a time, so each intermediate integer is below the exact binary32 limit. In degree five the verifier first takes a reproducible subset of comparisons. A full-rank subset proves vanishing by itself. A deficient subset triggers elimination on the full comparison system. For 0124, both the full system and the subset test gave zero.

From the repository root, use Python 3, NumPy, SciPy, SymPy, PyYAML, and a C++17 compiler:

```sh
export OPENBLAS_NUM_THREADS=1
python -u research/cyclic-triple-residual/octic_support_grevlex.py 0125
python -u research/cyclic-triple-residual/octic_support_grevlex.py 0124
python -u research/cyclic-triple-residual/octic_support_grevlex.py 2345
```

The 0125 control reproduces the dimensions 872, 34 and 0 from the earlier calculation in the original monomial order.
