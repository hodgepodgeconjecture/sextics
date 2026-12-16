# Joint quartic test at the interior residue of support 1345

For the [fixed target](../../data/cyclic-triple-residual/instance.rec), every candidate on the fully diagonal-invariant octic support $1345=(X_1,Y_0,Y_1,Y_2)$ must have first normal order **$h=1/2$ at every dyadic place**. Consequently its absolute ramification index must be **even and at least eight** there. The coefficient $t$ and residue degree are arbitrary. The boundary and the overall certificate remain open.

The [preceding proof](octic-1345-index-six.md) already excluded $h>1/2$ for every $t$, and the interior $0<h<1/2$ for $t=0$. For $t\ne0$ it put the entire interior at the single projective residue $[e_{22}]$ on the chart $z=\rho u$, $\rho^2=2$. Here we exclude every integral lift of this point. The shared-numerator quartic gives an independent residue relation. The contradiction appears at the next local scale and is already present in the divided multiples of the 64 nonzero-$t$ quadrics.

## The missing relation

Let $\rho^2=2$. In the [half-weight chart](octic-1345-index-six.md), write $z=\rho u$ in the 31 coordinates $W(c,z)$. Use the 64 normalized integral quadrics $q_i$ for $t\ne0$. Their products by the 496 quadratic monomials give 31,744 rows. The [shared equation](octic-1345-shared-numerator.md) has 1,290 terms before the coordinate change. After substitution divide it by its minimum weight $\rho^{11}$, obtaining an integral quartic $H$. Its leading term by itself is $w_2w_4w_{14}w_{17}$.

Inserting $H$ before dividing the 31,744 products through six $\rho$-digits gave 29,728 independent leading rows, all zero at $e_{22}$. The [coefficient witness](octic-1345-joint-quartic-witness.json) supplies the missing row. It gives coefficients $s_{mi}$ in $(\mathbb Z/256)[\rho]/(\rho^2-2)$ satisfying
$$
  \rho^5 H+\sum_{m,i}s_{mi}\,m q_i = \rho^{14} R.
$$
To construct the witness, retain the cancellation steps for the original pivots, including their divisions through order five. Start with $\rho^5H$ and cancel its first nine successive coefficient layers after the initial shift, substituting each used pivot back into the original product rows. The next layer contains a new pivot. The stored residues suffice to lift the coefficients on the left integrally. The replay checks divisibility of all 46,376 coefficients and computes $R\bmod\rho$. It suffices to check divisibility by $2^7$ in both the real and $\rho$ parts and take the seventh binary digit of the real part. The reduced row has 5,703 nonzero terms. Its highest nonzero column corresponds to $(10,13,13,29)$ in the replay order. That column is absent from the preceding pivot set, so the row is independent. The coefficient of $w_{22}^4$ is zero.

The independent pairwise commutation relations among the quadratic multiples give the characteristic-zero upper bound $64\cdot496-\binom{64}{2}+1=29,729$ after adjoining $H$. The reduced rows attain it. Indeed the integral vectors in a fixed finite-dimensional fraction-field subspace form a saturated lattice over the valuation ring, and their reductions have dimension at most the fraction-field rank. Thus higher precision in this degree with these generators cannot yield a row nonzero at $e_{22}$.

## No integral lift of the surviving point

Work over a finite extension containing $\rho$, with $v(2)=1$. Set $w_{22}=1$ on the half-weight chart and let $x$ be the other thirty coordinates. They all have positive valuation at a lift of $[e_{22}]$. Each integral divided quartic $F_i$ has a constant coefficient divisible by $\rho$. Write $k_i=(F_i(0)/\rho)\bmod\rho$, and let $L_i$ and $Q_i$ denote its linear and quadratic terms reduced modulo $\rho$. The coefficient of $x_j$ is read from $w_jw_{22}^3$, and the coefficient of $x_jx_l$ from $w_jw_lw_{22}^2$. These coefficient reductions are binary. The seven-digit pivot replay retains the extra constant digit even for old rows divided five times. The explicit witness gives it for the new row as well.

The matrix $J$ of the $L_i$ has rank 17. Choose a binary matrix $B$ whose columns span its 13-dimensional kernel. Row-reduce the matrix with successive blocks $J$, the coefficients of $Q_i(Bs)$ in the 91 quadratic monomials in $s$, and $k_i$. Eliminate the first 17 pivots. With or without the new row, the remaining reduced matrix is the same: it has 31 rows, with final row $(0,\ldots,0,1)$. The first 30 homogeneous quadratic parts have no common nonzero zero over $\overline{\mathbb F}_2$, as the binary geometric cover verifies. This calculation yields two obstructions.

1. **No displacement of valuation below $1/4$.** Suppose the least valuation $r$ of a nonzero coordinate of $x$ satisfies $0<r<1/4$. Write $x=\tau y$ with $v(\tau)=r$ and $\bar y\ne0$. The constants are divisible by $\rho$ and the leading linear equations give $J\bar y=0$. For a binary combination canceling $J$, lift the coefficients of the combination to zero or one. The linear coefficients are then divisible by $\rho$ as well. Since $2r<v(\rho)=1/2$, division by $\tau^2$ shows that its homogeneous quadratic part vanishes at $\bar y$. Thus $\bar y=B s$ gives a nonzero common zero of the 30 quadrics, a contradiction. This argument permits intermediate fractional valuations.
2. **No displacement of valuation at least $1/4$, including zero.** Adjoin $\lambda$ with $\lambda^2=\rho$ and write $x=\lambda y$ with $y$ integral. Dividing the individual equations by $\lambda$ again gives $J\bar y=0$. For each combination canceling $J$, divide by $\lambda^2=\rho$. Its remaining residue equation is the corresponding combination of $Q_i(\bar y)+k_i=0$. The last reduced row is $1=0$, a contradiction for every $\bar y$, including zero.

All combinations used here are of integral lifts of the divided rows. The argument applies over arbitrary further ramification and residue extension. This closes the whole interior. Since $Eh$ is integral when $E$ is the absolute ramification index, $h=1/2$ forces even $E$. Combined with the index-six exclusion this gives $E\ge8$.

## The remaining boundary

Every candidate on the boundary, for arbitrary $t$, reduces to the same projective three-space. On the nonzero-$t$ chart this graph is exactly the geometric residue set of the joint degree-four equations with both a unit center and a nonzero normal. Its equations are
$$
  (u_{18},u_{19},u_{20},u_{22})=(c_0,c_1,c_2,c_3),
  \qquad u_j=0\quad(j\notin\{18,19,20,22\})
$$
where the second condition is on the normal coordinates only. The tuple $(c,u)$ is projective, so the equality uses the same scalar on both parts. Substitution of this graph kills all joint quartics as polynomials.

For the reverse inclusion the [graph replay](octic_1345_boundary_graph.py) restricts the forms to each space of the geometric quadratic cover and sets its first nonzero center to one. This produces 32 affine charts, which can overlap. For each product of a normal coordinate and a linear equation defining the graph, Gröbner reduction in characteristic two gives zero after at most four squarings. Thus these products vanish at every geometric point. At least one normal is nonzero at $h=1/2$, so all graph equations hold. A point of this residue space still needs an integral lift satisfying the original common-numerator identities.

For $t=0$ first use the 29,295 leading quartics from the 63 common quadrics. In the center charts with first nonzero coordinate 0, 1 or 2 the same product tests prove containment in the graph. On the charts with $c_0=c_1=c_2=0$, $c_3=1$, reduce the normal coordinates other than $u_{22}$ instead. They all vanish at every geometric residue on these charts. This leaves a line on which only $c_3$ and $u_{22}$ occur. The [specialized divided quartic](octic-1345-zero-t-divided-quartic.json) from the 66 zero-$t$ equations restricts there to $c_3^4+u_{22}^4=(c_3+u_{22})^4$. Hence $u_{22}=c_3$ there too. This proves the required containment for genuine candidates at $t=0$.

## Index seven and replay

The zero-$t$ chart already forces even index. For $t\ne0$ the [index-six proof](octic-1345-index-six.md) excludes first uniformizer order one at all remaining indices. At index seven this leaves precisely $h=2/7,3/7$, and only normal 22 may attain the minimum $a=7h$. Start the four centers at weight zero, normal 22 at $a$, and every other normal at $a+1$. The next-digit tests with the unknown uniformizer unit and unrestricted residue degree visit widths $(1,1)$ and $(1,1,1,1)$ respectively. Both end without a possible lift. This provides a separate check on the first previously open index.

From the repository root, use a temporary directory for the large integer export. The [replay](octic_1345_joint_quartic.py) rebuilds the dyadic model from the target.

```sh
export OPENBLAS_NUM_THREADS=1
p=research/cyclic-triple-residual
work=$(mktemp -d)
python -u "$p/octic_shared_quartic.py" --output "$work/shared-quartic.json"
python -u "$p/octic_1345_joint_quartic.py" "$work/shared-quartic.json"
python -u "$p/octic_1345_boundary_graph.py"
```
