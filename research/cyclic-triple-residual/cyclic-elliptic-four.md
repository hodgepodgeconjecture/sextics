# Four distinct shared zeros at the paired plane

**Result.** Keep the [paired plane and smooth elliptic source](cyclic-elliptic-drop.md#1-the-rank-three-equation). Suppose the reduced sections $u,q$ have four distinct common zeros, $v$ is nonzero at all four, and the projected map is birational. The characteristic-zero family of elliptic normal curves through any lift on the fixed sextic has dimension at most **one**. This includes all distributions of the four points and all ramification of the coefficient lifts.

The [marked surface calculation](cyclic-elliptic-compatibility.md) handles one selected point in each fiber with the three finite fibers unramified. Here we check the other cases. In particular the argument allows a selected point to lie at a finite branch value. It gives no upper bound for repeated common zeros or other planes.

## 1. Selected and complementary divisors

Use the degree-two pencil $\mathcal K$, write $u=Ds,\ q=Dt$ and $x=s/t$, with $D$ cutting out the four selected points. In the notation of [the first divided system](cyclic-elliptic-drop.md#2-the-six-parameters), $R=st(s^2-t^2)$ is divisible by $D$. Call the zeros of $R/D$ complementary. A selected point at a branch value is complementary as well. Use the sections of $5\mathcal K$
$$
                  (U,V,W)=(R/D)(v,A,B).
$$
Write $r=x^3-x$ and $2U=x^4+g+Y b$ with $Y^2=H(x)$. Initially $H$ is a squarefree binary quartic. Birationality implies $b\ne0$, since $v/q=U/r$. We have
$$
      2(x^5 V+W)=U^2-x^4 U+r x^3.                                 \tag{1}
$$
At a selected point over infinity, [the local obstruction](cyclic-elliptic-drop.md#a-point-over-infinity) forces a branch point. In that case choose a cubic $H$ with infinity branched. At infinity $U$ vanishes at least once, so in all cases $\deg g\le4$. If infinity is selected, the vanishing there is exactly simple, so $b$ is cubic and we scale $Y$ to make it monic. If infinity is unselected, $U$ vanishes along its entire fiber and $\deg b\le2$.

At a finite selected point the local bounds in [the rank-three calculation](cyclic-elliptic-drop.md#3-local-constraints-for-any-four-distinct-shared-zeros) give $A=0$ on reduction except possibly at a branch over zero. At a selected infinity point $A=0$ by the first divided equation after removing $D$, since $R/D$ vanishes there. At a selected branch over zero, $B=0$ by that same equation.

In the frames $v=1$ put $D_4=\overline{C/e^4}$, where $e=5$. Its values vanish at all four centers, so $D_4=\gamma u+\delta q$. Its derivatives at finite centers in $z=q$ are $-B(0)^5$ by the order-four linear coefficient. This holds also in the exception over zero, since the additional term is proportional to $A(0) B(0)^3$. At infinity the derivative in $z=u$ is zero by (2) and the local calculation of [the compatibility note](cyclic-elliptic-compatibility.md#1-divisibility-at-the-moving-centers). It only needs $A(0)$ to vanish on reduction there.

It follows by taking fifth roots and using the equation for $B$ that at any finite selected point over $i$
$$
              U=i^4+\lambda i+m .
$$
Here $\lambda=0$ when infinity is selected, since then $\gamma=0$. Thus at a single selection in a fiber $g(i)=\lambda i+m$, including a branch where $U=0$ and $g(i)=-i^4$. At a full selection of two distinct points, $b(i)=0$ and $g(i)=i^4+2\lambda i+2m$. At an empty fiber $b(i)=0$ and $g(i)=-i^4$, even when the fiber is double, since $U$ vanishes on that whole fiber.

## 2. Distribution of the points

For a section $S=S_0+Y S_1$, denote its odd coefficient by $S_1$. Comparing odd coefficients gives
$$
                       g b=4(x^5 V_1+W_1).                          \tag{2}
$$
At each finite fiber $V$ vanishes on the full fiber except possibly at a selected branch over zero. Indeed it vanishes on the complement, and $A$ supplies the additional zero at a selected point. At infinity $V$ vanishes on the full fiber in either case. Thus $\deg V_1\le2$ and $V_1=k(x^2-1)$, with $k=0$ unless zero is a selected branch. Also $\deg W_1\le3$.

**No point over infinity.** Then $\deg W_1\le2$ and $\deg(gb)\le6$, so (2) forces $k=0$ and $\deg(gb)\le2$. Two full selections and one empty fiber would give three distinct roots of $b$. Thus there is one full selection and two singles. Since $b$ has a root, $\deg g\le1$ unless $g=0$. The two singles force $g=\lambda x+m$. The full selection would require $i^4+\lambda i+m=0$, contradicting the nonzero value of $U$ on a full selection.

**A point over infinity, with $k=0$.** Now $g$ is constant by (2) and monicity of the cubic $b$. There is a single finite selection somewhere, hence $g=m$. A full selection again gives a contradiction. We are left with one in each fiber. A finite selected point is branched precisely when $i^4+m=0$. If none is branched we are on the [marked surface](cyclic-elliptic-compatibility.md). The possibilities $m=0,-1$ are checked below.

**A point over infinity, with $k\ne0$.** Now zero is a selected branch, $m=0$ and $g(0)=0$. Suppose there is a full selection at $j=\pm1$ and an empty fiber at $-j$. Then $b=(x^2-1)(x-t)$ and by (2)
$$
                  g(x)(x-t)=4k x^5+\text{a linear polynomial}.
$$
The polynomial has zero constant term. At $j,-j$ the two values of the right side sum to zero, whereas $g(j)=1,\ g(-j)=-1$ give sum $2j$ on the left.

Thus again all three finite selections are single. Here $g=r(l x+n)$ since $g$ vanishes at the three marks. Equation (2) forces $(l x+n)b-4k x^4$ to be constant, so $l=4k\ne0$. With $t=-n/l$ one gets
$$
                   g=l r(x-t),\qquad b=x^3+t x^2+t^2 x+t^3 .
$$

## 3. Three small boundary systems

The even coefficient $V_0$ vanishes at all finite marks, also at a selected branch over zero because $V$ vanishes there. It is $r$ times a linear polynomial. The even coefficient $W_0$ has degree at most four since $W$ vanishes at the point at infinity. Therefore, putting $f=Hb^2$ and $J=f+g^2$, the high even coefficients of (1) require
$$
                       J_5=0,\qquad J_6+J_8=2,\qquad J_7+J_9=0 .
$$
Here are the remaining systems. In the table $b$ is an arbitrary monic cubic unless specified. The finite equations are on the unramified singles.

| Case | $H$ | $g$ | Other conditions |
|---|---|---|---|
| $k=0,\ m=0$ | $x(h_3x^2+h_2x+h_1)$ | $0$ | $f(\pm1)=1$ |
| $k=0,\ m=-1$ | $(x^2-1)(h_3x+h_2)$ | $-1$ | $f(0)=1$ |
| $k\ne0$ | $x(h_3x^2+h_2x+h_1)$ | $lr(x-t)$ | $f(\pm1)=1$, cubic $b$ as above |

The [replay](cyclic_elliptic_compatibility.py) pads the systems to eight variables by adding independent linear equations. It exhibits respectively 125, 41 and 124 distinct leading monomials. In each case every pair of variables supports a leading monomial. Thus at most one exponent in a surviving monomial can reach 15. The growth in degree at most $N$ is $O(N)$ and all three affine loci have dimension at most one. This estimate even permits degenerate parameters.

## 4. Scope of the bound

For each choice of parameters the curve, the selected points up to finite choice, the bundle and the three projected sections are recovered from $H,x,U$ and the divisor of $q$. The three correction sections are unique by [the rank-three argument](cyclic-elliptic-drop.md#1-the-rank-three-equation). The same count of presentation choices and passage to the horizontal closure as in [the dimension argument](cyclic-elliptic-compatibility.md#5-passing-back-to-actual-curves) apply. For this step use an auxiliary cubic presentation with three distinct unramified auxiliary marks, independent of any branch values of the recovered pencil. Such a presentation exists after residue extension, and translation matches the degree-six bundle as before. The argument using four intercepts uses two independent derivatives on the span of $u,q$. If infinity is unselected, use two finite points of different slopes. Such a pair exists since each fiber has degree two. The other conditions, including birationality of the projected map, hold on an open neighborhood. For the latter, after dividing by the common divisor, $v/q$ being different from its image under the pencil involution is an open condition.

Consequently the bound covers the entire stated four-distinct-point chart. Repeated zeros, fewer shared zeros, projections factoring through the pencil, other maximal isotropic planes and singular source reductions are outside this result.

## Replay

~~~sh
python research/cyclic-triple-residual/cyclic_elliptic_compatibility.py
~~~
