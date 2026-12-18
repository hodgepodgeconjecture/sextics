# Three lifting tests on a residual surface

**Construction for review in characteristic zero.** Use the [protected fourfold](../../data/cyclic-triple-residual/instance.rec) $X=(F=0)$ over $\mathbb C$, numerator $A=u^3x^3$ and hyperplane bundle $H$. Take a complete intersection $Y$ on $X$ which is the union of two surfaces $Z,W$. This gives a way to build a divisor singular along $W$ by working on the **other** surface $Z$.

Only a single section on $Z$ is needed, together with first infinitesimal neighborhoods in projective space. We give three linear tests. Two obstructions must vanish. The third must be **nonzero** after multiplication by $A$. When this works, the calculation supplies the algebraic divisor and its nonzero [support pairing](cyclic-prym-adjoint.md#1-the-section-on-the-adjoint-scheme). Thus the result would suffice for the [full wave equation (8)](cyclic-prym-wave.md#the-moving-term). No continuation of a formal branch would be needed.

There is a related construction with curves. On a split example retaining one of the mixed coefficients we obtain a nonzero pairing by lifting from a cycle of six curves. On the protected member we can arrange independent interpolation obstructions for all 67 labels **before** imposing the lift. There is no simultaneous success yet. [Replay](cyclic_prym_link.py). Prepared with OpenAI Codex assistance.

## The surface test

Let $P=\mathbb P^5$. Use hypersurfaces
$$
             (G_0,G_1,G_2)=(F,U,V),\qquad (d_0,d_1,d_2)=(6,a,b)
$$
of positive degrees. Suppose $Y=(F=U=V=0)$ is a reduced complete intersection surface. Use a partition of its components $Y=Z\cup W$, with both parts nonempty. Assume $Z$ is a local complete intersection. Take $W$ smooth for now. We also describe the weaker requirement for sufficiency below. Set
$$
 N=N_{Z/P},\quad K=\omega_Z,\quad
          \det N=K(6),\qquad n=a+b-\delta .
$$
Here $(j)$ means twist by $jH$. The integer $n$ is the desired divisor degree, taken positive. For any $c$ use the linear map
$$
 \Theta_c:H^0(Z,K(-c)\otimes N)\longrightarrow H^1(Z,K(-c))
$$
dual by Serre duality to
$$
 H^1(Z,\mathcal O_Z(c))\longrightarrow H^2(Z,N^\vee(c))               \tag{1}
$$
from restriction of $\mathcal O(c)$ on the first infinitesimal neighborhood of $Z$ in $P$ to $Z$. The use of projective space in (1) is important.

Use the conormal sections $dG_i$ along $Z$. For a single
$$
                 h\in H^0(Z,K^{\otimes 2}(-a-b-\delta))
$$
form the three columns
$$
   s_i=h\,dG_j\wedge dG_k\in H^0(Z,K(-\delta-d_i)\otimes N),
                 \qquad (i,j,k)\text{ cyclic in }(0,1,2),
$$
using $\bigwedge^2 N^\vee=N\otimes\det N^\vee$. Our test is
$$
 \boxed{\begin{aligned}
 \Theta_{\delta+a}(s_1)&=0,\qquad \Theta_{\delta+b}(s_2)=0,\\
                   A\Theta_{\delta+6}(s_0)&\ne0\quad\text{in }H^1(Z,K(-\delta)).
 \end{aligned}}                                                       \tag{2}
$$

It suffices that (2) hold. When $dF,dU,dV$ have rank at least two at every point of $Z$, (2) is also necessary for finding a degree-$n$ polynomial $D$ satisfying
$$
    dD|_W=\lambda\,dF|_W,\qquad
    A\lambda\notin\operatorname{im}\big[
                H^0(P,\mathcal O(n))\longrightarrow H^0(W,\mathcal O_W(n))\big].
                                                                         \tag{3}
$$
Here the first equality means the six partial derivative equations. This is a test for construction **via (3)**, without a claim that every support has such a smooth center.

For instance one can fix $Z,h,a=b$ and first take the linear space of equations $U$ containing $Z$ with
$\Theta_{\delta+a}(h\,dF\wedge dU)=0$. On this space test the alternating bilinear form with values in cohomology
$$
                 (U,V)\longmapsto A\Theta_{\delta+6}(h\,dU\wedge dV).
$$
If it is nonzero and the geometric hypotheses hold on a nonempty open of pairs, choose a general pair. One can also test just one scalar entry by contracting $A s_0$ with (1) for $c=\delta$ on a single class. This follows by naturality under multiplication by the ambient polynomial $A$.

The second row of (2) requires nonzero multiplication by $A$ from $H^1(\mathcal O_Z(\delta))$ to $H^1(\mathcal O_Z(\delta+6))$. Also, (1) at $c=0$ vanishes for smooth $Z$. Indeed $H^1(\mathcal O_Z)$ comes from constant sheaf cohomology by Hodge decomposition and this lifts to the thickening with the same underlying space. Thus in this case $\delta=0$ cannot work.

## Lifting and interpolation on opposite components

We first give the argument common to surfaces and curves. In this section allow $r=2,3$ hypersurfaces besides $F$, cutting a reduced complete intersection $Y=Z\cup W$ as above, with $W$ smooth of codimension $r$ in $X$. Write $Y_j,W_j$ for the thickenings by the $j$th powers of their ideals in $P$ and put
$$
          \mathcal B_j=\ker(\mathcal O_{Y_j}\to\mathcal O_{W_j}),
               \qquad \mathcal B_0=0 .
$$
These sheaves are supported on $Z$ since they are zero off $Z$. Write $\mathcal O_{W_0}=0$. The powers of the ideal of the complete intersection $Y$ are arithmetically Cohen–Macaulay. Indeed the successive graded pieces are direct sums of twists of $\mathcal O_Y$ by regularity of the sequence, with the same description on the affine cone. Thus restrictions of sections from $P$ to $Y_j$ are onto in all degrees. Also $H^1(\mathcal O_{Y_j}(i))=0$ for surfaces. For curves we retain the map to this group.

Multiplication by $F$ takes $\mathcal B_{j-1}(-6)$ injectively to $\mathcal B_j$, as is seen on the graded pieces for $Y$. For $m\ge r$ and $q=m-r+1$ take
$$
 \alpha\in H^1(\mathcal B_{m-1}(n-6)),\qquad
 \boxed{\begin{aligned}
  \alpha&\longmapsto0\text{ in }H^1(\mathcal O_{Y_{m-1}}(n-6)),\\
                    F\alpha&=0\text{ in }H^1(\mathcal B_m(n)),\\
       (A\alpha)|_q&\notin F H^1(\mathcal B_{q-1}(n-6))
                                         \text{ in }H^1(\mathcal B_q(n)).
 \end{aligned}}                                                        \tag{4}
$$
The vertical bar is induced by reduction to order $q$. When $q>1$ one may instead use the last test modulo the $F$ multiples of classes sent to zero in $H^1(\mathcal O_{Y_{q-1}}(n-6))$. This sometimes reduces the calculation.

To construct the divisor, the first condition expresses $\alpha$ as the boundary of a section $\lambda$ of $\mathcal O_{W_{m-1}}(n-6)$. Then $F\lambda$ on $W_m$ has boundary $F\alpha$. Thus the second condition gives a **global polynomial** $D$ of degree $n$ with
$$
                            D|_{W_m}=F\lambda .                         \tag{5}
$$
Let $W_{X,q}$ be the thickening using the $q$th power in $X$. The refined last test says exactly that $A\lambda$ cannot be interpolated on $W_{X,q}$ by a polynomial of degree $n$. In fact on $W_q$ the kernel of restriction to $W_{X,q}$ is $F\mathcal O_{W_{q-1}}(-6)$, with injective multiplication since $F$ is part of a regular sequence. Interpolation is therefore equivalent to $A\lambda$ agreeing on $W_q$ with a polynomial plus $F$ times a section on $W_{q-1}$. Take boundaries to obtain the assertion.

### Why this tests a genuine support

On $X$, $D$ vanishes to order at least $m$ along $W$ and its partials equal $\lambda F_i$ there through the $(m-1)$st power of the ideal, by differentiating (5) locally. For $D|_X$ reduced, the [adjoint ideal argument](cyclic-prym-adjoint.md#2-starting-from-a-center) applies. The blowup along $W$ has discrepancy $r-1$ and sees order at least $m$, so the adjoint scheme contains $W_{X,q}$.

Here too multiplicities are harmless. If $D$ is a multiple of $F$, the test fails by (5) and injectivity of multiplication. Otherwise write
$$
                D=F B+\prod_i D_i
$$
with lifts of prime factors on $X$, listing repetitions and absorbing a constant. This uses Lefschetz for the Picard group and projective normality. Suppose none of these prime divisors supports the class. Write $R_i$ for the product excluding the indicated occurrence. For each prime choose a polynomial interpolating $A$ times its adjoint section on its entire adjoint scheme. On a component of $W$ let the order of $D_i$ be $h_i$. The interpolating polynomial is valid through the ideal power $\max(0,h_i-r+1)$ there, by the same blowup. After multiplying by $R_i$ the accuracy suffices since
$$
                     \operatorname{ord}R_i+\max(0,h_i-r+1)\ge q .
$$
These are generic-order checks on smooth components, so give ideal-power membership by local freeness of the graded pieces. Add the products and $AB$ and differentiate the factorization to see this interpolates $A\lambda$, using $F_j$ a unit locally for some partial. This contradicts the last test in (4). In particular for $r=m=2$, (4) is precisely the required test for (3) since only $W$ itself is used. For sufficiency with $q=1$ one can allow $W$ reduced and require the jet statements only generically, provided the sections and lift used above are defined on the indicated schemes. For the surface test with $m=2$, use $W_2$ defined by the **symbolic** square in this more general case, taking the closure of the ordinary thickening at the smooth generic points without embedded components. There is still a restriction from $Y_2$ and multiplication by $F$ from $\mathcal O_W(-6)$ is well defined there by checking at these points. The generic derivative equalities on $W$ hold everywhere by reducedness. The factor argument needs orders only at smooth generic points.

## Proof of the three surface tests

Return to $r=m=2$ and put $T_0=6+a+b$. Use for $B=Z,Y$ the sheaves
$$
      L_B=\mathcal E xt^3_P(\mathcal O_B,\mathcal O_P)=\det N_{B/P},
      \qquad
      \mathcal D_B=\mathcal E xt^3_P(\mathcal O_{B_2},\mathcal O_P).
$$
Here $Z_2$ is the thickening by the square of the ideal of $Z$ in $P$. The conormal sequence for this thickening and its counterpart for $Y$ give
$$
        0\longrightarrow L_B\longrightarrow\mathcal D_B
               \longrightarrow L_B\otimes N_{B/P}\longrightarrow0 .    \tag{6}
$$
Indeed the two end sheaves before dualizing come from vector bundles on a codimension-three complete intersection locally, with sheaf Ext only in degree three by the Koszul complex. For $B=Z$, twisting (6) by $-6-c$ gives the boundary $\Theta_c$, up to the common boundary sign. This follows from Serre duality on $P$ applied to the sequence before dualizing, since $K_P=\mathcal O(-6)$ and only the degree-three sheaf Ext occurs. Multiplication of a lift in (6) by $G_i$ acts by contraction of its last entry with $dG_i$, landing in $L_B$ with the appropriate twist. This follows by dualizing the multiplication map factoring through the conormal sheaf.

The natural inclusions of $L_Z,\mathcal D_Z$ into $L_Y,\mathcal D_Y$ identify them with the subsheaves vanishing at the generic points of $W$. To see this, the Ext sheaves for $Z$ and $Z_2$ are respectively
$$
 \mathcal H om_Y(\mathcal O_Z,L_Y),\qquad
 \mathcal H om_{Y_2}(\mathcal O_{Z_2},\mathcal D_Y).
$$
This is the change of rings identity, since again the Ext sheaves for $Y,Y_2$ are concentrated in degree three. The Hom descriptions take the annihilators of the ideal of $Z$ and its square. The sheaves on $Y$ and $Y_2$ have no embedded associated points by (6) and local freeness of its ends on $Y$. Thus vanishing generically on $W$ suffices for the relevant annihilation, as the ideals act by zero at the generic points of $Z$. The same argument applies to $\mathcal O_Y$ and $\mathcal O_{Y_2}$. In particular
$$
                           \mathcal B_1=L_Z(-T_0).
$$

### Encoding a first-order equation by three lifts

We have $L_Y=\mathcal O_Y(T_0)$ and $N_{Y/P}=\bigoplus_i\mathcal O_Y(d_i)$. For each $i$ let $e_i$ be the lift in $\mathcal D_Y(-T_0-d_i)$ of the $i$th unit vector, with the bundle twists understood. This lift exists uniquely since $H^0,H^1$ of $\mathcal O_Y(-d_i)$ vanish. In particular $G_j e_i=\delta_{ij}$ in the simple layer where nonzero.

The map
$$
            \mathcal O_{Y_2}(n)\longrightarrow
                \bigoplus_i\mathcal D_Y(n-T_0-d_i),\qquad
                   D\longmapsto (D e_i)_i
$$
identifies its source with the tuples $t_i$ such that $G_j t_i=\delta_{ij}\tau$ for a common $\tau$ in $L_Y(n-T_0)$. Indeed the last entries of (6) prescribe $D|_Y=\tau$ in this trivialization. Lift it locally to $Y_2$. The three remaining errors are in the simple layers, so are corrected uniquely by adding $\sum_i G_i b_i$ to the lift, with $b_i$ the three errors in $\mathcal O_Y(n-d_i)$. This proves the sheaf identification.

Requiring the tuples to belong to the copies of $\mathcal D_Z$ cuts out $\mathcal B_2(n)$, by checking at the generic points of $W$. The copy $F\mathcal B_1(n-6)$ is precisely the simple layer in slot zero. Therefore a section of
$$
                         \mathcal B_2(n)/F\mathcal B_1(n-6)             \tag{7}
$$
amounts to three columns $s_i$ on $Z$ with $dG_j(s_i)=\delta_{ij}\tau$ and **actual global lifts** of columns 1 and 2 to (6) with their twists. The zeroth column needs only local lifts. The boundary of (7) in $H^1(\mathcal B_1(n-6))$ is the obstruction to that remaining lift, namely $\Theta_{\delta+6}(s_0)$. In particular it is killed by $F$. Conversely every class killed by $F$ arises in this way.

The three columns in (2) satisfy these contractions by the determinant identity. If the three rows $dG_i$ have rank at least two everywhere on $Z$, all triples of columns satisfying the contractions are obtained in this way. On the dense open of full rank this is the inverse matrix formula. Full rank holds generically on each component since $Y$ is reduced. Where the rank is two use a unit two-row minor to express $h$ regularly by one entry. The extensions agree by reducedness. This proves the assertions, including reconstruction of a polynomial by (4) and (5).

The argument also suggests a check with no rank assumption. Solve directly for three columns on $Z$, imposing their contractions and the two zero boundaries. Test the remaining boundary after multiplication by $A$. This works even if the rank drops along a whole curve.

## A cycle of six residual curves

Here is a small example of (4). In the original coordinates take
$$
 \begin{aligned}
 F_0&=P_1+P_2,\qquad
 P_1=7(u^6+v^6+T^6)+5u^3T^3,\qquad P_2=7(x^6+y^6+w^6),\\
 F&=F_0+5\big((uyw+vxy)T^3+u^3vxy+u^2w^2xy+uvy^3w\big).
 \end{aligned}
$$
In this section we use the scaled equation $F$. Take the three further equations $ux=vy=Tw=0$. The complete intersection is the union of eight plane sextics, by choosing one coordinate to kill in each pair. These curves are smooth, as are the fourfolds, by reduction modulo five. The coordinate choices give eight distinct components of total degree 48 as required, so the complete intersection is reduced. Use as $W$ the two curves obtained by killing the first triple or the second. They are disjoint. The other six form $Z$, a cycle with six points of intersection for every adjacent pair. Indeed the vertex labels belong to the cube with two opposite vertices removed. Only adjacent vertices give meetings, on the corresponding coordinate lines.

For $n=m=6$, let $\lambda$ on $W_5$ take the two constant values $0,1$ in that order. Take its boundary $\alpha$ as in (4). To evaluate $F\alpha$ it suffices to retain the part of $F$ of degree strictly between zero and six in the first triple. Indeed the two ideals on $P$ are $(I,F),(J,F)$ with $I,J$ generated by the two coordinate triples. They are complete intersections, so their powers are saturated by the graded-piece argument. In degree six products from their sixth powers cannot involve $F$. Thus (5) is equivalent to $F\in I^6+J^6$. The same argument applies to $F_0$. To evaluate the last test on $W_{X,4}$ take $A$ modulo
$$
                       I^4+J^4+(F).
$$
This follows by matching zero on one component and $A$ on the other, using saturation also of $(F)+I^4,(F)+J^4$. For example $F$ is a nonzero divisor modulo $I^4$ since it is nonzero on the plane and the quotient is Cohen–Macaulay with just that associated prime. Again the split equation works the same way.

For $F_0$ the lift exists, explicitly $D=P_1$. The numerator $A$ survives the last test since it has bidegree $(3,3)$. This proves a nonzero supported pairing by the construction. For $F$ the same numerator still survives, since none of the restored mixed terms has bidegree $(3,3)$. But these terms give a nonzero $F\alpha$. This identifies the part of the construction that has to change.

### Retaining all protected numerators in the interpolation test

Here is a check with all [67 labels](cyclic-prym-fixed.md#labels-and-consequences) on the actual $F$. Substitute the matrix in the [replay](cyclic_prym_link.py) times a column $(p_1,\ldots,p_6)$ for the six original variables. Use the same eight planes, now in the $p_i$. Since the matrix is the identity modulo five, the same smoothness checks work. Take $n=m=7$, $q=5$, and $\lambda$ with the two values $0,L=p_1+p_4$. Its boundary again meets the first condition in (4).

To check the last condition with the indicated refinement, project septics to bidegrees $(3,4),(4,3)$, thus reducing modulo the two fifth powers. Use the following cumulative lists of rows.

| Rows added | Rank |
|---|---|
| $p_i F$ | 6 |
| $L p_i\,\partial F/\partial p_j$ | 41 |
| $L$ times each of the 67 labels in the new coordinates | 108 |

These are maximal. Euler gives the shared row in the second step. The replay obtains the ranks at 1009 and 1013, so nonzero minors prove the claims over $\mathbb Q$. Thus even allowing the gradient rows, the 67 tests are independent. In particular every nonzero constant combination gives the required failure of interpolation on $W_{X,5}$. This is an intermediate calculation on representatives. The gradient rows need not themselves vanish since we have yet to solve the middle condition in (4).

Indeed projection of $p_i F$ to the six mixed bidegrees of septics also has rank six. Thus **no nonzero linear difference of the two values gives the lift**. Here $F$ cannot occur among seven factors in degree seven. As in the degree-six calculation, these tests are entirely on the stated ideals. The broader [two-curve test](cyclic-prym-two-curves.md) also uses powers and places constraints on the orders and factorization of a successful construction.

## Replay and next calculation

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_link.py
~~~

Use Python 3.10 or later with python-flint. Expect $6,41,108$ at both primes. The duality and support arguments require mathematical review.

For a surface construction use (2) to choose the two hypersurfaces **after** the surface and the section. A possible source of $H^1$ in positive twists is a union of two surfaces meeting along a curve whose sections fail to come from the surfaces. The two zero tests impose constraints on the normal derivatives at that curve. The objective is a common lift with one surviving pairing, allowing the actual divisor to have large degree.
