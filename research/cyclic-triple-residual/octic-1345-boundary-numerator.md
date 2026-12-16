# The common numerator cuts the half-weight boundary to a plane

For a fully diagonal-invariant octic certificate on support `1345`, normalize the denominator in the [half-weight chart](octic-1345-joint-quartic.md). On both scalar charts, every possible dyadic residue satisfies
$$
c_3=0,\qquad [c_0:c_1:c_2]\in\mathbb P^2(\overline{\mathbb F}_2).
$$
In particular the coefficient of $X_1^2$ in the center quadratic vanishes in residue. Moreover the 129 free numerator coefficients in the reduced ordinary system cannot all be integral in this normalization. Both conclusions hold over arbitrary finite extensions above two. The leading equations used here admit a projective numerator direction over every point of this plane. Whether any such point lifts is open.

## From the original equations to a projective numerator

With $x$ the 31 denominator parameters, the distinguished lift and cubic correction already solve $N(F)=AD$. The remaining identity modulo $F$ is $L(x)k+b(x)=0$. Here $k$ is a single vector of 129 coefficients, $L$ is linear and $b$ quadratic. The [Euler relations](octic-shear-pole-tests.md) remove 33 redundant Koszul coefficients over the fraction field. Polynomial remainder modulo $7F$ eliminates the free multiple of $F$ since the coefficient of $X_2^6$ is odd. Homogenize by writing $L(x)k+b(x)s=0$. Any characteristic-zero numerator gives a projective vector $[k:s]$ by scaling $(k,1)$ to integral coordinates with at least one unit. This also covers poles.

Set $x=W(c,\rho u)$, $\rho^2=2$, in the original rows before taking residues. The [replay](octic_1345_boundary_numerator.py) expands 1,234 ordinary coefficients in 4,495 columns for the linear and quadratic terms. It divides rows and row sums by $\rho$ only after the whole coefficient row vanishes in residue. Addition carries two binary layers forward since $2=\rho^2$. Eighteen $\rho$-digits give 1,232 independent leading coefficient rows. Initial ordinary coefficients are computed modulo $2^{14}$, beyond the required precision. Each retained row is therefore the reduction of an integral polynomial consequence over the valuation ring. This order of operations allows arbitrary higher digits of the denominator and numerator.

Now substitute the proven residue graph $u_{18}=c_0,u_{19}=c_1,u_{20}=c_2,u_{22}=c_3$ with all other normals zero. Give $k_j$ degree one and $s$ degree zero for the row-module calculation in the four $c_i$. Binary elimination checks the following individual monomials in its span.

| Total degree | Identities verified |
| --- | --- |
| 2 | $c_i^2s=0$ for $i=0,1,2,3$ |
| 4 | $c_3^3k_j=0$ for every $0\le j<129$ |

A center coordinate is a unit, so the reduced numerator has $s=0$. If $c_3\ne0$ then every reduced $k_j$ also vanishes, contradicting projective normalization. On $c_3=0$ take $s=0$ and set precisely the following zero-based entries of $k$ to one:
$$
39,54,67,76,83,90,111,117,120,126.
$$
Their column sum is zero separately on the coefficients of $c_0,c_1,c_2$ in **all** 1,232 rows. Thus the projection of this particular leading system is exactly the stated plane, including its nonbinary geometric points. This direction solves the reduced homogeneous system only.

## Replay

From the repository root, with Python, NumPy, SymPy, SciPy and PyYAML installed, run

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_1345_boundary_numerator.py
```

The research on this support is parked. The [larger-support construction](octic-transverse-construction.md) uses a separate characteristic-zero family.
