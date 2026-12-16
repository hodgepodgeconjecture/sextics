# One residue line and one point for the full proper five-component support

Take the protected source $A=X_0^3Y_0^3$ and fully diagonal-invariant octic denominators on support `12345`. This is the full hyperplane $q_1=0$ in the standard Euler gauge. Write $[a:b:c:d]$ for the reduction of the four primitive dyadic center coordinates $[l_0:l_1:l_2:l_3]$. The [finite-locus theorem](octic-five-component-finite.md) places every complex denominator candidate on the affine chart $q_3=1$ and makes its coordinates algebraic. At every place above two its center must belong to
$$
 \{[a:0:c:0]\}\ \cup\ \{[1:1:0:0]\}.
$$
This holds over the algebraic closure of the residue field and allows arbitrary ramification. In particular $q_3=l_1$ is a unit in primitive coordinates only at the displayed point. Existence of a characteristic-zero common numerator remains open.

## Two scales of denominator equations

Delete $q_1$ and its normal from the established integral chart. The 35 remaining coordinates are four centers and 31 normals $z_0,\ldots,z_{30}$. Put $v(2)=1$ and $h=\min v(z_i)>0$, allowing infinity. The [residue replay](octic_five_component_residues.py) builds the 63 integral quadrics, all 2,205 variable multiples and 17 divided cubics. It uses their quartic multiples and combinations divisible coefficientwise on the full set of quartic monomials. Divisibility is checked before restriction to any chart.

At each stage write $\pi$ for its coefficient uniformizer. Record the binary normal-linear and normal-quadratic parts of each quartic and the next digit on the entire center. The binary pure-center parts vanish. Cancel the normal-linear coefficients identically on the center. If the least normal order is below $v(\pi)/2$, the resulting leading equation is the normal-quadratic part on a nonzero normalized displacement. Otherwise divide the normals by a square root of $\pi$. The leading equation includes the next pure-center digit and permits zero displacement. In both cases the initial normal-linear part must vanish.

First take $\pi=2$, with $\rho^2=2$. For $h\ge1/2$ put $U=z/\rho$ and $Y(l)=l_0e_{22}+l_1e_{23}+l_2e_{24}+l_3e_{26}$. On the graph $\bar U=Y(\bar l)$ translate $z=\rho(Y(l)+u)$ and repeat at $\pi=\rho$ with $u$ of positive order. This stage has 112 divided cubics. The translated model also restricts $h<1/2$. If $y$ is a least-order normal, its homogeneous coordinates $((\rho/y)l,z/y-(\rho/y)Y(l))$ reduce to $(0,\overline{z/y})$. Hence the first direction satisfies the translated quartics at infinity.

The two outer charts have covers by 34 and 23 binary linear spaces, and the translated charts by 33 and 35. On each space the replay keeps the restricted quadratic and quartic equations. It normalizes the first nonzero center parameter and verifies polynomial powers in the resulting affine ideal. Multiplication by each displacement coordinate tests the entire open set where at least one is nonzero. At the outer half scale use $U-Y$ for the complement of the graph. These calculations imply the following.

- For $h<1/2$, one has $b(a+b)=bc=dc=d(a+b)=da(a+d)=0$. If $d\ne0$, only normal 26 can be nonzero.
- Off the graph at the half scale, $c=b(a+b)=d(a+b)=da(a+d)=0$. If $d\ne0$, the difference from the graph is supported only in normal 26.
- On the graph, both translated charts force $c=0$. For $h<1/2$ on the open line $ac(a+c)\ne0$, the first normal direction is $e_{10}+e_{29}$.

## Shared-numerator tests

Use the 1,234 original ordinary rows modulo the fixed sextic in the 129 reduced Koszul coefficients $k$ and scalar $s$. An actual numerator yields a nonzero projective kernel vector. After changing column weights normalize this entire vector again, allowing $s=0$. The weighted independent rows come from integral row combinations and division by their common leading power.

**On the graph**, the row module contains $l_i^2s$ for every $i$ and $d^3 k_j$ for every $j$. Thus $d=0$. Since also $c=0$, the graph is a pencil over $[a:b]$. Replace Koszul column 39 by the sum of columns $39,54,67,76,83,90,111,117,120,126$, and scale the other 128 Koszul columns by $\rho$. At $a=0$ the resulting matrix has rank 130. On $a=1$, with $x=b/a$, the polynomial row module contains $x^2(x+1)$ times every numerator coordinate. Only slopes zero and one remain.

**Off the graph**, $d\ne0$ allows only $P=[1:1:0:1]$ or $Q=[0:0:0:1]$. Below the half scale the normal is $\lambda e_{26}$ with $\lambda\ne0$. At both points the pencil's row module contains $\lambda$ times every projective coordinate. At the half scale the pencil at $P$ contains all the unit coordinate rows. At $Q$ it has the same $\lambda$ annihilator, now allowing $\lambda=0$ for the coefficient of $U_{26}$. Only $Q$ with $h>1/2$ needs further checking.

The [unit-scale test](octic-five-component-finite.md) excludes $h\ge1$. For $1/2<h<1$, leading equations of the 63 quadrics and their cubic multiples at $Q$ restrict the normal to $x e_{22}+y e_{23}+w e_{26}$. Among the quartics cancel the next pure-center digit as well as the binary linear terms. At weight $2h<1+h$ this gives $x^2+y^2=0$. The constant ordinary rows on these directions leave two projective numerator coordinates. The remaining rows on that kernel span $(x,0),(w,0),(0,w)$. Thus $w=0$ and $x=y=\lambda\ne0$.

Raise the weight of every Koszul column by $1-h$, keeping scalar weight zero. The column weights before adding integer coefficient valuations are $1-h,1,0,h,2h$. The only interior change of order modulo integers is $h=2/3$, also the only interior breakpoint for the cubic multiples. The replay tests $3/5,2/3,3/4$. Within each open interval the ordering, pivot choices and integer shifts between rows with the same pivot column stay constant. In the resulting pencil $\lambda$ times each of the 130 coordinates belongs to the polynomial row module throughout each stratum. Scaling by a root of two leaves $\lambda$ an arbitrary nonzero residue. This excludes $Q$.

**On the remaining open line**, set $a=1$, $x=c/a$, with $x(x+1)\ne0$. Here $0<h<1/2$. Scale by the actual $z_{10}$ so the normalized normal is $e_{10}+e_{29}$. The constant Koszul kernel on the pencil has dimension three. Complete its basis to an integral matrix of odd determinant and raise the complementary column weights by $h$. The transformed pencil has an identically zero column corresponding in the original coordinates to the ten-entry pole above. Its row module contains $x^2$ times every other coordinate. The weights here have slopes zero, one and two with respect to $h$, so there is no breakpoint inside the open interval. Hence the leading reduced numerator is uniquely specified up to scale and has scalar residue zero. Higher corrections still have to satisfy both protected identities.

## Additional exact equations

Let $t=q_0$ be the coefficient of the particular denominator. The [scalar-chart replay](octic_five_component_scalar.py) recovers five numerator linear forms from the full five-component system. Eliminating them without division gives a primitive homogeneous cubic with 1,154 terms. At 101 it is independent of all 2,205 linear multiples of the 63 quadrics, and those multiples have full row rank. This certifies independence over the rationals as well.

At $t=0$ every surviving term of the cubic contains $q_{32}$ in the original parameter order. Divide out this factor on the hyperplane and solve over the rationals to express the quadratic restriction as a combination of the 63 quadratic restrictions. Subtracting the lifted combination times $q_{32}$ from the cubic gives $t$ times a primitive 616-term quadric, up to a nonzero rational factor. The replay checks the identity on every cubic coefficient. This gives 64 independent necessary quadrics at $t\ne0$. At $t=0$ specialize the original system first. It gives 66 independent quadrics after 1,413 nuisance pivots. Both quadratic ranks are certified at 101. These extra equations apply to an actual common numerator.

From the repository root, using the dependencies in [the handoff](HANDOFF.md), run

```sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
python "$d/octic_five_component_residues.py"
python "$d/octic_five_component_scalar.py" --output five-component-additional.json
```

The optional JSON uses original parameter indices with $q_1=0,q_3=1$. It includes the cubic, the additional quadric for $t\ne0$, and the 66 equations for $t=0$. Combine it with the affine numerator matrix when reconstructing and verifying a denominator.
