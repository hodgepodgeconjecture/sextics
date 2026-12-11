# Eliminating the Jacobian branch on the proper five-component support

For the fixed cyclic triple residual and fully invariant degree-eight denominators on support `12345`, **every certificate must have nonzero Jacobian-ring class**. In the homogeneous denominator coordinates this says $q_1=0, t=q_0\ne0$. Thus one may set $t=1$ globally on the surviving certificate chart. The previous [finite-locus theorem](octic-five-component-finite.md) also gives $q_3\ne0$. The existence of a common numerator on this remaining chart is open.

## Specialization and reduction

Write $D=tD_*+V(F)$ modulo Euler adjustments. Specializing the original common-numerator system to $t=0$ before eliminating the numerator products gives [66 exact quadrics](octic-five-component-residues.md). The [replay](octic_five_component_zero_scalar.py) reconstructs them from the fixed instance. It uses the integral coordinate change from the residue proof with the slots for $q_1$ removed and $t$ set identically to zero. Write the coordinates as four centers $l=(a,b,c,d)$ and 31 normals $z$, numbered from zero. The slot $z_0=t$ stays zero at every stage. Normalize $v(2)=1$.

It suffices to exclude a lift over the algebraic closure of the dyadic field. The finite-locus theorem makes a complex candidate algebraic, so it has a place above two. The [previous residue proof](octic-five-component-residues.md) leaves the line $[a:0:c:0]$ and the point $P=[1:1:0:0]$. On the open line $ac(a+c)\ne0$ it gives $0<h=\min v(z_i)<1/2$ and $\overline{z/z_{10}}=e_{10}+e_{29}$. Set $a=1$ and keep $c$ free. The new quartics, after canceling their normal-linear coefficients, restrict in normal degree two to a space containing the constant one on this chart. This excludes the entire open line.

## The four remaining residues

Put $A=[1:0:0:0], C=[0:0:1:0], B=[1:0:1:0]$. In the table $e_j$ is a unit vector in the normal coordinates. For a stage with uniformizer $\pi$, the small case divides a positive normal displacement by a least-order coordinate when its order is below $v(\pi)/2$. The resulting vector must be nonzero. In the complementary case divide the displacement by $\sqrt{\pi}$ and allow zero residue.

| Stage | Centers tested | Small case | Complementary case |
| --- | --- | --- | --- |
| $\pi=2$ | $A,C,B,P$ | All normalized normals vanish | The residue is $Y(l)=ae_{22}+be_{23}+ce_{24}+de_{26}$ |
| $\pi^2=2$ | $A,P$ | All normalized normals vanish | The residue is $G(l)=a(e_2+e_{15})+b(e_3+e_{16})$ |
| $\pi^4=2$ | $A,P$ | At $A$ only the line through $e_4+e_{17}$ survives. At $P$ all normalized normals vanish | Empty at both points |

For the second row set $z=2^{1/2}(Y(l)+u)$. The earlier translated-scale obstruction forces $c=0$ in residue on this graph, excluding $C,B$. For the third row set $u=2^{1/4}(G(l)+w)$. Both substitutions use the actual moving centers. Center corrections can have arbitrary positive valuation.

At each stage the replay forms integral row combinations of the quadrics, their variable multiples, and the resulting quartics. All divisions are certified on full polynomials before taking restrictions. It cancels the pure-center binary term identically, then the terms linear in the normals. In the small case the remaining normal-quadratic term must vanish. In the complementary case the next pure-center digit enters with it. On the outer small chart the established cover restricts directions to the eight coordinates in `INFINITY`; quartics from the next chart at infinity apply there as well. A finite cover by binary linear subspaces and Gröbner tests on the residual equations verify the entries of the table over every residue field. In particular a vanishing test checks a polynomial power in the affine ideal. It does not enumerate rational residue vectors.

Finally suppose the last small case at $A$ lifts. Its least-order coordinate $w_4$ has $0<v(w_4)<1/8$. Scale all normals by $2^{1/8}$ in the homogeneous third-stage equations and divide integral row combinations. In these new projective coordinates a representative of the putative lift is
$$
 \big((2^{1/8}/w_4)l,\ w/w_4\big).
$$
Its residue is exactly $(0,e_4+e_{17})$. A divided quartic of this model takes value one there. This contradiction completes the exclusion for every ramification index on $t=0$.

From the repository root run

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_five_component_zero_scalar.py
```

## Exact graph on the surviving branch

Use the 63 denominator quadrics on the proper support together with the [64th quadric valid on the nonzero scalar chart](octic-five-component-residues.md). The [graph exporter](octic_five_component_graph.py) homogenizes the existing affine exports with respect to $q_3$. In these 64 rows, use fraction-free row elimination to cancel every monomial involving $q_8,q_{19},q_{20}$ except $tq_8,tq_{19},tq_{20}$. It produces three independent pivots and expands each combination back on all 630 homogeneous monomials to verify the identities. Repeat with all five indices $7,8,19,20,21$, retaining only $tq_7,tq_{21}$. Both pivots exist over the rationals.

Set $t=1$. The last two identities give $q_7,q_{21}$ as quadratics in the 29 free denominator coordinates. The first three then give $q_8,q_{19},q_{20}$. The only divisors in these five formulas are nonzero rational constants. Every choice of the 29 free coordinates extends uniquely to the graph. The remaining constraints on that graph are all 64 original quadrics, $q_3\ne0$, and the 1,234 ordinary rows with one shared numerator and scalar one. These equations preserve all actual candidates in both directions. The graph itself has dimension 29. Its subset satisfying the numerator equations projects to the finite denominator locus.

Run the [five-component finite exporter](octic-five-component-finite.md) and the [scalar exporter](octic-five-component-residues.md) to generate the two inputs, then run

```sh
d=research/cyclic-triple-residual
python "$d/octic_five_component_graph.py" five-component-affine.json five-component-additional.json --output five-component-graph.json
```

The JSON lists the free indices, evaluation order, rational reconstruction polynomials, all 64 quadrics, and the 1,234 common-numerator rows. In each reconstruction formula divide the polynomial named `numerator` by `divisor`. In the ordinary matrix, columns 0 through 128 multiply the reduced Koszul coefficients and column 129 has coefficient one. To obtain a univariate eliminant, impose the open condition on $q_3$ along with the ordinary equations. A projective kernel with scalar zero would be insufficient. Any recovered tuple still requires the original certificate identity and admissibility checks on the fixed sextic.
