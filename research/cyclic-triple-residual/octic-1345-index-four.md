# Dyadic ramification through index four on support 1345

For the [protected target](../../data/cyclic-triple-residual/instance.rec), the projective locus of the **63 original necessary quadrics** on the fully diagonal-invariant octic support $1345=(X_1,Y_0,Y_1,Y_2)$ has no point over any finite extension of $\mathbb Q_2$ of absolute ramification index at most four. The residue degree and the coefficient $t$ of the distinguished denominator are arbitrary. In particular this includes $t=0$. The equations already incorporate the ordinary numerator freedom. An obstruction to the denominator here holds even if one allows the numerator over a larger field.

The [replay](octic_1345_index_four.py) reconstructs the 63 quadrics from the two ordinary identities, before adjoining the [extra equation on the nonzero-$t$ chart](octic-1345-shared-numerator.md). It takes the saturated dyadic row basis in the coordinates $W(c,z)$ of the [difference projection](octic-1345-difference-projection.md). There are four center coordinates $c$ and 27 normal coordinates $z$. All coordinate indices below start at zero.

## The three orders at index four

Normalize a projective point in the $W$ coordinates. The geometric special fiber has a unit among the four centers and every normal has positive valuation. Write $v(2)=1$. Substituting $z=2u$ and taking the leading rows gives an empty geometric residue cover when a center is nonzero. This excludes $z=0$ and all points with $\min_i v(z_i)\ge1$. The first normal order $h$ is therefore strictly between zero and one. In a field of index four it can only be $1/4$, $1/2$ or $3/4$.

| First normal order | Numbers of coordinate charts at successive depths | Total |
| --- | --- | ---: |
| $1/4$ | 1, 2 | 3 |
| $1/2$ | 1, 3, 2, 2, 2, 2 | 12 |
| $3/4$ | 1 | 1 |

Every row ends with no possible child. At $1/4$ the first correction can only be supported on normal 22, or on normals $10,14,20,22$, in the two maximal coordinate supports. Neither child lifts. At $1/2$ both deepest branches require center 1 to be a unit and normal 19 to attain the minimum. The next test in each branch forces at least one of these requirements to fail. At $3/4$ the first test already contradicts the existence of a nonzero first normal.

## One step of the calculation

Let $E=v_\pi(2)$ and $a=Eh$, with $v_\pi(\pi)=1$. Initially give the center coordinates lower bounds $w_i=0$ and the normals $w_i=a$. At any node let $x=(c,z)$ in the $W$ basis and put $x_i=\pi^{w_i}p_i$ with integral $p_i$. A candidate needs a nonzero residue among both the centers of weight zero and the normals of weight $a$.

After an unramified extension one can choose the residue unit of $\pi$ so $2/\pi^E=1+\pi s\pmod{\pi^2}$. The residue $s$ is unknown. For a quadratic row, the weight of a coefficient of binary valuation $k$ at the monomial $x_ix_j$ is $Ek+w_i+w_j$. Choose minimum-weight pivots and cancel their columns by integral row operations. For each resulting row divide by its minimum power of $\pi$. Write $F_0,F_1$ for its first two coefficient planes when the unit is set to one. To restore the unit, multiply each minimum-weight term of $F_0$ by its $k$ modulo two to get the twist $G$. A necessary next-digit equation at the residue $p$ is
$$
 F_0(p)=0,\qquad J_{F_0}(p)y+F_1(p)+sG(p)=0.
$$
Here $y$ is the unknown next digit. For $E\ge2$ the contribution from evaluating the vanishing leading equation on unramified residue representatives is a multiple of two and hence vanishes modulo $\pi^2$. A coefficient at the minimum picks up $(1+\pi s)^k$ and accounts for the displayed twist.

On a binary linear covering space $p=Bv$ the replay eliminates the columns for $v_i y_j$ and $s v_i v_j$ as independent nuisance quantities. This weakens the constraints and yields necessary quadratic equations over the algebraic closure of the residue field. For each covering space still meeting the two nonzero requirements, let $S$ be the indices on which a residue coordinate can be nonzero. Every actual lift there satisfies $v_\pi(x_i)\ge w_i+1$ for $i\notin S$. This gives the next weight vector. The recursion uses only these coordinate inequalities and may forget other relations on the space. Testing a larger support tests all points on its contained coordinate supports as well. All branches terminate by incompatibility; an unchanged weight vector is an error in the replay.

At index three the same test gives chart counts $1,1$ for $h=1/3$ and $1$ for $h=2/3$. At index two it gives a single terminal chart for $h=1/2$. Index one has no admissible $h$.

## Replaying and continuing

From the repository root:

```sh
p=research/cyclic-triple-residual
OPENBLAS_NUM_THREADS=1 python -u "$p/octic_1345_index_four.py"
OPENBLAS_NUM_THREADS=1 python -u "$p/octic_1345_index_four.py" --all-supports
```

The second run also visits contained coordinate supports. Both runs rebuild the integral equations from the fixed target.

A number field defining any candidate denominator on this support must now have ramification index **at least five at every place above two**. A degree-five field would therefore have a single place above two with index five and residue degree one. At index five the first orders on the nonzero-$t$ chart are $1/5$ and $2/5$ by the earlier divided quartic. On the unrestricted 63-quadric model also test $3/5$ and $4/5$. A surviving residue still needs a lift and an exact common numerator.
