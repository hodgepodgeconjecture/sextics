# Constructing invariant octics on the larger supports

Write $D=tD_*+V(F)$ modulo $F$. For each coordinate $Z_i$ split the cubic component uniquely as $V_i=Z_i H_i+T_i$, where $T_i$ contains exactly the monomials with exponent zero at $Z_i$. Each $H_i$ is in the four-dimensional space of invariant quadratics. Adding the same quadratic to all six $H_i$ is Euler freedom. All of the following exact tests let the transverse cubics $T_i$ and scalar $t$ vary freely, including $t=0$. There are 15 transverse coefficients in total.

## Exact construction from the dyadic residue

Start with the characteristic-zero family suggested by the [necessary dyadic residue](octic-component-support.md). Give the three $X$ coordinates one common tangential quadratic and the three $Y$ coordinates another. After subtracting the second by Euler freedom, the tangential part is $Q E_X$ where $E_X$ is the Euler field on the $X$ triple alone. Add all permitted transverse cubics. This allows general six-component representatives. It also includes fields with fewer components when their coefficients specialize.

For each exceptional coordinate $j$ there is a larger construction
$$
V=Q E_X + P Z_j\partial_{Z_j} + T,
$$
with independent invariant quadratics $Q,P$ and all 15 transverse parameters. This lets one coordinate depart arbitrarily from the common quadratic of its triple. For the base construction take $P=0$.

The [exact replay](octic_transverse_construction.py) builds each first-identity lift from the original cubic-field monomials. It forms the second identity modulo multiples of $F$ with the full Koszul numerator freedom. Projecting away the products of denominator and numerator parameters as independent variables gives necessary homogeneous quadrics. Rational primitive rows independent at 103 are retained and their span is normalized at 101 before computing the graded quotient. A zero graded piece proves that the monomial multiples span that entire degree over the rationals, hence the family contains no complex projective candidate. This argument works even if the numerator lives in an extension field.

| Tangential terms allowed | Homogeneous parameters including $t$ | Necessary quadrics | Quotient dimensions from degree three |
| --- | ---: | ---: | --- |
| Common quadratic on each triple | 20 | 62 | 300, 0 |
| One exceptional coordinate, checked separately at each of the six positions | 24 | 62 | 1,112, 841, 0 |

**Any fully invariant octic certificate must differ from the two common tangential quadratics in at least two coordinates, for every choice of those two quadratics.** Equivalently, if one triple has three equal tangential multipliers, the other triple must have three pairwise distinct multipliers. Subtracting a common Euler quadratic preserves every equality used in this statement. It applies on all component supports.

## Direct search with one numerator

The [full-system search](octic_1345_fit.py) also varied the tangential terms freely, solving the original 1,234 residual equations with the same 129 numerator coefficients in every row. Each row below used two real and two complex starts with a budget of 100 residual evaluations per fit. At $t=0$ the coefficient of $Y_0^3$ in $V_{Y_1}$ was fixed to one. This covers one affine chart of that hyperplane.

| Available components | Denominator coordinates including $t$ | Normalization | Smallest weighted residual norm attained |
| --- | ---: | --- | ---: |
| `12345`, omitting $X_0$ | 35 | $15000t=1$ | 0.220137122 |
| `01345`, omitting $X_2$ | 36 | $15000t=1$ | 0.245575142 |
| `012345`, usual Euler gauge | 36 | $15000t=1$ | 0.271053491 |
| `12345` | 35 | $t=0$ | 0.306884091 |
| `012345` | 36 | $t=0$ | 0.263282405 |

No fit produced a candidate. The norms use chart-dependent row weights. They give no lower bound on attainable residuals. The supports `01345` and `012345` describe the same denominator classes in different coordinates. Indeed every allowable $V_2$ is divisible by $X_2$, so subtracting $(V_2/X_2)E$ sets that component to zero. Euler addition changes $D$ by a multiple of $F$ and preserves the equations after the matching first-identity change to $N$. The support `12345` is a proper subfamily since $V_0$ can contain transverse monomials.

## Next construction

On `12345` try
$$
V=Q E_Y+P X_2\partial_{X_2}+R Y_0\partial_{Y_0}+T,\qquad T_0=0.
$$
Here $E_Y$ is the Euler field on the three $Y$ coordinates, $P,Q,R$ are independent invariant quadratics, and the remaining $T_i$ range over their transverse monomials. The two exceptional coordinates put a tangential difference on each triple. The coefficients of $P$ and $R$ vary freely, so proportional choices are included. Work first on $t=0$ and normalize one nonzero coefficient of $P$, keeping $R$ free and nonzero. Cover the four choices of coefficient of $P$. Seek an exact point or a finite algebra from which the denominator coordinates can be recovered. At each recovered denominator restore the common numerator and verify both identities against the pinned target. The general larger-support search remains open.

## Replay

From the repository root, with Python, NumPy, SciPy, SymPy, PyYAML and a C++17 compiler, run

```sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/octic_transverse_construction.py"
for i in 0 1 2 3 4 5; do python "$d/octic_transverse_construction.py" --exception "$i" || exit 1; done
for support in 12345 01345 012345; do python "$d/octic_1345_fit.py" --support "$support" || exit 1; done
for support in 12345 012345; do python "$d/octic_1345_fit.py" --support "$support" --zero-t || exit 1; done
```
