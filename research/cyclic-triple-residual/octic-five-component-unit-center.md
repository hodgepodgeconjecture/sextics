# Lifting the unit center on support 12345

For the fixed cyclic triple residual, take the proper invariant octic support $q_1=0$. At the isolated **residue** $P=[1:1:0:0]$ of the [finite section](octic-five-component-residues.md), normalize its first integral center coordinate $a=1$. Write
$$
m=\min(v(b-1),v(c),v(d)),\qquad h=\min_j v(z_j),\qquad v(2)=1.
$$
Allow infinite valuations. The residue field and finite ramification index are arbitrary. The [exact replay](octic_five_component_unit_center.py) proves:

- **Every lift with $m\ge1$ is impossible**, including the exact center and all centers defined over unramified extensions, even after allowing the other coordinates to ramify.
- For $1/2\le m<1$, a candidate must have $v(c),v(d)>1/2$, $h=1/2$, and $1/2<v(z_0)<3/4$. Its scalar $t=z_0$ is nonzero.
- Throughout the residue $P$, every lift with denominator coordinates in an extension of ramification index at most two is impossible. If $h<1/2$, then $0<m<h$ and the sole first normal direction is $e_0$.

These are necessary conditions for a characteristic-zero certificate. The [other residue line](octic-five-component-residues.md) is outside this calculation.

## The first two corrections

Use the coordinates, integral row divisions and geometric covers of the preceding [residue proof](octic-five-component-residues.md). Write $\rho^2=2$ and $Y(l)=a e_{22}+b e_{23}+c e_{24}+d e_{26}$. On the outer model impose the center only after forming the full weighted equations. On each chart of the geometric cover use its residual quadrics, normal-linear quartic terms, and the normal-quadratic terms after cancellation. Include the translated quartics at infinity for the small outer displacement. Polynomial powers in the affine ideals verify the following over every residue field.

For $h<1/2$ only $e_0$ survives. If $m\ge h$, translate $b=1+b'$ and scale $b',c,d$ and all normals by the same element of valuation $h$. The weighted initials of the 63 quadrics and their cubic multiples on this graph force the cube of the scalar-normal coefficient to vanish. This contradicts its normalization. For homogeneous degrees at most three, the possible slopes range from zero through three. In $0<h<1/2$ the sole interior weight-order breakpoint modulo integers is $1/3$. The replay tests representatives $1/4,1/3,2/5$.

For $h\ge1/2$, the outer quartics put $z/\rho$ in the following residue locus:
$$
e_{22}+e_{23}+u e_0+v(e_{26}+e_{28})+w e_{29},\qquad u(v+w)=0.
$$
Apply the original ordinary shared-numerator rows to both branches. In the reduced Koszul columns replace column 39 by the sum indexed by $(39,54,67,76,83,90,111,120)$ and column 117 by the sum indexed by $(117,126)$. Multiply the other Koszul columns by $\rho$ before the half-scale initial calculation. This is invertible over the valued field. Normalize the entire homogeneous numerator kernel vector after this change. Elimination of nonconstant monomials yields constant restrictions on that vector, and iteration leaves one projective coordinate in both branches. At $u=0$ one obtains $v=0$, and at $w=v$ one obtains $u=v=0$. The translated integral quartics restricted to $(P,w e_{29})$ contain $w^4$. Consequently $h=1/2$ and $z=\rho(Y(l)+u')$, with $u'$ of positive order.

Put $k=\min_j v_\rho(u'_j)$, where $v_\rho(\rho)=1$. Write $E=e_9+e_{26}+e_{29}$ and $G=e_2+e_3+e_{15}+e_{16}$. The translated cover at $P$ has the following necessary directions:

| Condition | Residue of the normalized inner correction |
| --- | --- |
| $0<k<1/2$ | $x e_0+y E$, with $(x,y)\ne(0,0)$, after dividing by a least-order coordinate |
| $k\ge1/2$ | $G+x e_0+y E$, after dividing by $\sqrt{\rho}$ |

In the second row the nonzero $G$ forces equality. The original coordinates at indices $0,9,2$ receive no $Y$ term. Thus in the first row at least one of $z_0,z_9$ has valuation strictly between $1/2$ and $3/4$, and in the second $v(z_2)=3/4$. Together with the $h<1/2$ case this excludes ramification indices one and two, without assuming an actual candidate is defined over a field containing the chosen roots.

## Uniform center disks

For $m\ge1/2$ put $b=1+\rho B,c=\rho C,d=\rho D$ in the full translated model and divide all available rows integrally. Keep $B,C,D$ free. The quartic terms on the small inner chart force $y=xC=xD=0$ on geometric points. Hence $x\ne0$ and $\bar C=\bar D=0$. On the critical chart they force $y=0$. Scale by $\sqrt\rho$, translate by $G$, and retain the complete $(1,B,C,D,x)$ residue chart. Its constant-order quartics generate the unit ideal. This gives the stated half-integral restriction.

For $m\ge1$ use $b=1+2B,c=2C,d=2D$ in the original 63 integral quadrics **before** scaling by $\rho$. Divide integral rows, then translate by $Y(P)$. The difference from $Y(l)$ has $\rho$-order at least two and leaves the two displayed inner directions unchanged. In this model the quartics force $x^2=y=0$ on both charts. The small chart is empty. On the critical chart scale by $\sqrt\rho$ and translate by $G$. The constant-order quartic restrictions on the four homogeneous center coordinates give the unit ideal on $a=1$, even with $B,C,D$ arbitrary. This excludes the whole disk.

From the repository root run:

~~~sh
OPENBLAS_NUM_THREADS=1 python research/cyclic-triple-residual/octic_five_component_unit_center.py
~~~
