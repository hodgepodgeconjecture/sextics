# Two opposite motions to first order on a family of dimension 72

**Construction for review.** There is an irreducible family of $G$-invariant sextics of dimension **72** whose closure contains the 49-dimensional rotation-fixed system. On a general member we construct eight cubics presenting that member and two infinitesimal motions of opposite characters. Their alternating trace on the fourfold has nonzero invariant projection. They solve the fixed-polynomial equations over
$$
                         \mathbb C[s,t]/(s^2,t^2),
$$
including the $st$ coefficient. The change of the fourfold itself is algebraic, with no truncation.

This moves the [eight cubics](cyclic-prym-seventy.md) out of the 55-dimensional [cubic pullback locus](cyclic-prym-cubic-locus.md). In particular an actual algebraic surface of motions with such a trace on a general member here would suffice for the **protected certificate**. However, at a general presentation on our branch the two pure squares have independent tests in different characters and both fail. We also check the extra direction of character three. There is no certificate from the infinitesimal calculation alone. Prepared with OpenAI Codex assistance.

## Dividing by the deformation parameter

Use $\Phi,M,D$ and $G,\delta$ as in [the smoothing](cyclic-prym-seventy.md#notation). A column in $E(g,e)$ has in slot $i$ a cubic of $G$-weight $g+3\lfloor i/4\rfloor$ and $T$-exponent $e$ modulo three. Write $E(g)$ for the sum of its three blocks. Let $P(g,e)$ and $P(g)$ be the analogous spaces of sextics with weight $g$. Take a column $Z\in E(0)$, written in blocks as
$$
                    Z=(Y,L,R),\qquad Z(h)=Y+hL+h^2R.
$$
Here $Y$ starts at the lifted [singular seed](cyclic-prym-seventy.md#singular-seed-and-lifting). For a column $A=(a,c,d)\in E(1)$ likewise put $A(h)=a+hc+h^2d$. Make the same convention in every weight, including for $B\in E(5)$.

Write $[Z,A]_h$ for the three blocks of $D_{Z(h)}A(h)$ divided by $1,h,h^2$ respectively. This works for any two input weights. A product of blocks $i,j$ has multiplier one when $i+j<3$ and $h^3$ otherwise. In particular, at $h=0$ the equation $[Z,A]_0=0$ reads
$$
            D_Y a=0,\quad D_Y c+D_L a=0,\quad
            D_Y d+D_L c+D_R a=0.                                      \tag{1}
$$
Solve simultaneously
$$
                       [Z,A]_h=[Z,B]_h=0.                              \tag{2}
$$
These are 138 equations. The [replay](cyclic_prym_seventy_pair.py) specifies $L,R,A,B$ as vectors over $\mathbb F_{17}$. Within a block order by slot then descending lexicographic monomial in record order. The checks use the following ranks at $h=0$,
$$
 \begin{array}{c|rrrrrr}
    g&0&1&2&3&4&5\\ \hline
    \dim E(g)&104&60&60&104&60&60\\
    \dim P(g)&92&69&72&88&72&69\\
    \operatorname{rank}[Z,-]_0&92&59&60&87&60&59 .
 \end{array}
$$
The script checks (2) and rank **138** of its differential with respect to $(A,B,L,R)$ alone. Thus the point lifts for the indicated lifted $Y$ by an invertible minor, as in the smoothing. There is a smooth algebraic germ with $Y$ and $h$ free. All the indicated lower bounds hold on a dense open, where we can take $h\ne 0$. There the block scalings are invertible, so we have ordinary motions of the presentation $Z(h)$ fixing $\Phi(Z(h))$ to first order. In weights one and five the kernels are exactly the lines supplied. Surjectivity in weight zero solves for the coefficient of $st$, since its required image is $-D_{A(h)} B(h)$.

## Finding the displacement

Here is a way to find the example without solving (2) from scratch. Work modulo 17. First take $a,b$ in the two three-dimensional kernels of $D_Y$ on blocks $(1,0),(5,0)$. Use the initial 40 entries of each vector in the script. In each of the next two equations of (1) the derivative with respect to the new tangent block is injective. Its sizes are $22$ by $16$ and $10$ by $4$, respectively, for both characters.

Thus for the second equation of (1) there are twelve conditions on the 28 entries of $L$. They have rank twelve. On this 16-dimensional kernel the two middle tangent blocks are uniquely determined and linear in $L$. The last equation in the two characters then imposes twelve equations linear in $R$ with quadratic inhomogeneous terms in $L$. The linear map from the twelve entries of $R$ has rank eleven. Its one-dimensional cokernel leaves a single quadric on $L$ of **rank eleven**. The five directions from changing $v$ by a multiple of $hT$ and $T^3$ by $hT$ times an invariant quadratic independent of $T$ are in the radical. Indeed apply the substitutions to every column in the equations modulo $h^3$, keeping $T^3$ as a formal generator in the constant block. In degrees one and two the resulting expressions use $T,T^2$ and this generator without any carry. The substitutions preserve all solutions through these orders and translate $L$ by those five vectors. They are independent by the $uvw$ and $T^3$ terms of the seed. A homogeneous quadratic of rank at least three over the algebraic closure with zero set stable under such translations has these vectors in its radical.

This explains the search in `check_quadric`, which computes the ranks and the residual quadric. Only the explicit solution and the full differential check in (2) are needed for the lift.

## Dimension and trace

Near a general point with $h\ne0$, use the ordinary columns as coordinates and drop the now redundant parameter $h$. The incidence is smooth of dimension $104+120-138=86$. Mapping to the sextic, the differential has kernel exactly 14-dimensional. In fact $D_{Z(h)}$ on $E(0)$ has rank 92. Its 12-dimensional kernel consists of infinitesimal orthogonal changes in the two four-dimensional blocks, since the eight cubics are independent. These act on the entire incidence. Once we subtract them, the two velocities can only change by independent rescalings. Thus the irreducible image closure has dimension 72. It contains the rotation-fixed system because $Y$ varies freely at $h=0$ and $Y\mapsto\Phi(Y)$ there has rank 49 on the central blocks. Take the component containing the lifted smooth germ, and use density of $h\ne0$ in that germ. General fourfolds on this component are smooth since its closure contains the protected smooth member.

For trace, use [the two-slot minor](cyclic-prym-seventy.md#two-small-rank-tests) with the six other slots multiplied by **all** 56 cubics. The six slots give at most $336-15=321$ independent sextics. At $h=0$ the rank is 321 and appending the minor of the two central tangents gives 322 modulo 17. These lower bounds persist. Thus the determinant of the six spatial derivatives and the two motions survives modulo the gradient ideal. The weights of the eight slots sum to zero modulo six. The velocities have opposite weights and the determinant of the spatial coordinates is canceled by the residue volume. Hence this class is already $G$-invariant. Here we use the algebraic nonvanishing part of the trace test. Its conclusion about cohomology **supported on a divisor** would require genuine motions.

## The surface equations

At a general point write $U=Z(h)$, $V=A(h)$ and $W=B(h)$. Modulo constant changes of frame the entire fixed-polynomial tangent space has dimensions one in each of weights $1,3,5$ and zero elsewhere. Indeed for weight three the count gives at most $104-87-16=1$ after the 16 changes mixing the two blocks. It gives at least one since the trace just constructed is annihilated by the ideal of the eight entries. By the perfect socle pairing this forces a nonzero quotient in degree six of weight three. The polynomial trace has weight three, the socle has weight zero, and the weight-three image of that ideal is precisely $D_U E(3)$.

For a generator $C$ of the remaining tangent line of weight three modulo changes, consider in weight two the two classes
$$
      D_V V,\ D_W C \pmod {D_U E(2)}.
$$
They are independent. In weight four the same holds for $D_W W,\ D_V C$ modulo $D_U E(4)$. Products with changes of frame always vanish in the respective cokernels. For a constant infinitesimal isometry $K$ one has $D_{K U} V=-D_U(KV)$.

To check independence at general $h$, at zero take the kernel of $[Z,-]_0$ in weight three. The rank 87 there persists as equality at the lifted point and generically by the preceding upper bound, so this kernel lifts. For each test append to the 60 columns of the divided differential both the divided square and all products with this kernel, always using the indicated divided operation. In both cases the script finds rank **62** modulo 17. The passage to nonzero $h$ is valid because all these columns have the same output scaling. This proves the two assertions.

For a tangent with coefficients $p,q,r$ in front of $V,W,C$, the weight-two obstruction is represented by $p^2 D_V V+2qr D_W C$, and the weight-four obstruction by $q^2 D_W W+2pr D_V C$. Hence lifting to second order in one parameter requires $p=q=0$. This rules out a smooth surface of independent motions through a **general point of this presentation branch**. It leaves open special points, other presentations and different constructions on these same fourfolds.
