# The second octic residue at center valuation two-thirds

On the finite section $l_1=0$, normalize $v(2)=1$ and write $(a,b,c)=(l_0,l_2,l_3)$. In the chart $c=1$ above $Q=[0:0:1]$, the 62 necessary octic quadrics have empty geometric fiber whenever $v(a)\ge2/3$ and $v(b)=2/3$. The center can belong to any finite extension, and the normal coordinates can belong to an arbitrary further extension.

Consequently, **over a center field of absolute ramification index three, any solution on the section must have at least one center displacement of valuation exactly $1/3$**. Indeed, if both valuations are larger, they are at least $2/3$. Above $P$ this is already excluded. Above $Q$, the second displacement then has valuation $2/3$ or at least one. The calculation below treats the first possibility and the [moving-center argument](octic-moving-centers.md) treats the second. The residue degree plays no role.

## Two valuation calculations

In the previous moving-center model with both center weights $1/2$, the only possible point over $Q$ is at infinite slope. In that chart $h$ has valuation $H=1/2-s$, with $s=v(z_{27})<1/2$. The full point cone has scale zero, and only $h$ and the first moving center can attain the minimum. The latter has valuation at least $H$. Thus $H$ is the minimum and $H<1/4$, the threshold for scale zero. Every normal other than $z_{27}$ satisfies $v(z_j/z_{27})>H$. This gives
$$
1/4<s<1/2,\qquad v(z_j)>1/2\quad(j\ne27).
$$
In the weights below use $z_{20}-z_6$ and $z_{30}-z_{11}$ in place of $z_{20}$ and $z_{30}$. Both new coordinates still have valuation greater than $1/2$.

Let $r$ be the smaller of one and the minimum of those other normal valuations after the coordinate change. Give $a$ and $b$ weight $2/3$, allowing the normalized $a$ to vanish. The normalized $h$, $z_{27}$ and $b$ are units. When $r<1$ at least one other normalized normal is a unit. Compute the weights of the quadrics and of their products by the coordinates at homogeneous indices $0,33,34,2,6,9,13,15,19$. Indices $0,33,34$ correspond to $h,a,b$ and the other six are normal coordinates. Each cubic is an integral consequence of the original equations.

On $1/4<s<1/2$ and $1/2<r\le1$, the replay checks 324 strata. On all surviving charts it verifies
$$
1/3<s<1/2,\qquad 2r=1+s,\qquad \overline{z}_6^2=\overline{z}_{27}.
$$
Bars denote the residues after scaling by the assigned weights, using compatible roots of two. Every other normal of assigned weight $r$ has zero residue. In particular $z_6$ attains $r$ and all other normals apart from $z_{27}$ have strictly larger valuation. The replay checks each vanishing, including the displayed residue relation, by inverting the expression and obtaining the unit ideal over $\mathbb F_2$.

Now assign $z_6$ its own weight $r$ and $z_{27}$ weight $2r-1$. Let $\mu$ be the smaller of one and the minimum of the remaining normal valuations. The possible region is
$$
2/3<r<3/4,\qquad r<\mu\le1.
$$
The normalized $h,z_6,z_{27},b$ must all be units. If $\mu<1$, at least one of the remaining normals must also be a unit. Across all 296 strata the leading equations exclude every chart with these units. This proves the fiber assertion.

Both passes use exact rational polygons. The walls include all integer differences between the affine monomial weights. The cubic weights lie in $[0,3]$ and the cubic list includes $h$ times every quadric. Rectangle or polygon edges are included to test their boundary conditions separately. The first pass also explicitly splits at $s=1/3$ and $2r=1+s$. On each face, integral pivot choices and ties of least weight are constant. The cubic reducer discards a row whenever its least weight reaches eight, the known binary precision. All retained leading forms come from integral combinations and are sufficient for the exclusions.

## Reproduction

From the repository root, run the moving-center proof for its infinite-slope cone and then the two weight calculations.

```sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_moving_centers.py
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_third_index.py
```

Centers with a displacement of valuation $1/3$ remain open with arbitrary normal extensions. The [field-degree calculation](octic-section-degree.md) gives a separate obstruction when all coordinates lie in the same local field. The full geometric section and the protected certificate remain open.
