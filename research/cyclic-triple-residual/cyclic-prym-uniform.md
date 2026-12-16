# Connected spatial covers for every pair of Prym parameters

Fix $k=5/7$ and use the [coefficient map](cyclic-prym-sheets.md)
$$
 \ell=k(r^3+rd+cd),\qquad
 m=r^6+k((r^3+r^2)cd+rd^3),\qquad n=c^6+d^6 .
$$
Write $b=m-\ell^2/4$ and $D(p)=p^2-4p^3-4n+18np-27n^2$. As in the [two-moduli chart](cyclic-prym-leaves.md#straightening-the-five-points), order the three roots of $D$ and send them to $0,1,\infty$ by a fractional linear map $x$. Put $u=x(b)$, $v=x(m)$ and $S=x(\infty)$.

**Uniform connectedness.** Let $u,v$ be any two distinct points of the projective line over an algebraically closed field $K$ of characteristic zero. Keep $n$ variable. Over the field of the ordered roots with $\ell$ adjoined, the inverse spatial equations give a field of degree 72. This includes the cases where one or both points are in $\{0,1,\infty\}$, so that $D(b)$ or $D(m)$ may vanish identically. For two points outside the triple this remains true after adjoining the sixth root used to make the curve in the two-moduli chart constant.

The proof uses a single arithmetic fiber to rule out every proper subset of sheets with constant trace of $r$. It does not require a genericity condition on the curve along which the two moduli vary. The claim is a geometric argument for review. It leaves the protected certificate open.

## Ordered roots and the quadratic extension

We can relabel so that $u,v$ are finite. If just one point belongs to the triple, place it at zero. If both do, place them at zero and one. Write
$$
\begin{aligned}
 H &=t^2+t+1, & n&=\frac{t^2(t+1)^2}{4H^3},\\
 A&=\frac{t(t+1)(t^2+t+4)}{4H^2},&
 B&=\frac{(t+1)(4t^2+t+1)}{4H^2},&
 C&=-\frac{t(4t^2+7t+4)}{4H^2}.
\end{aligned}
$$
Then $D(p)=-4(p-A)(p-B)(p-C)$. This is the ordered-root field $K(t)$ because $n$ has degree six and the splitting field has degree six by the [cubic parametrization and discriminant](cyclic-prym-leaves.md#the-72-sheets-remain-connected-with-the-moduli-fixed). Use the order $A,B,C$. We have
$$
\begin{aligned}
 S&=\frac{B-C}{B-A}=-\frac{(2t+1)^3}{(t-1)^3(t+1)},&
 p(U)&=C+\frac{S(C-A)}{U-S},\\
 b&=p(u),\qquad m=p(v),&
 \ell^2&=\frac{4S(C-A)(u-v)}{(u-S)(v-S)}.                    \tag{1}
\end{aligned}
$$
In particular $p(0)=A$ and $p(1)=B$.

The degree-four map $S$ has ramification index three at one point over each of $0,1,\infty$ and no other ramification. Indeed
$$
       S'=\frac{2(t+2)^2(2t+1)^2}{(t-1)^4(t+1)^2}.
$$
At the two zeros of $H$ it takes the two distinct values solving $S^2-S+1=0$. Write $e$ for the number of $u,v$ in the triple. In the following counts a preimage means a distinct point of the $t$-line. The odd valuations of $\ell^2$ are as follows.

| $e$ | Locus by value of $S$ | Number |
|---|---|---|
| 0 | $0,1,\infty,u,v$ | 14 |
| 1 | $1,\infty$ and the unmarked value | 8 |
| 2 | $\infty$ | 2 |

Indeed $A-C=t(t+2)^3/(4H^2)$ has odd orders exactly over $S=1$, and both valuations of $S$ over zero and over infinity are odd. Formula (1) gives the table even when an unmarked value occurs at a zero of $H$. Thus $K(t,\ell)$ is quadratic over $K(t)$.

At $t=1$ there is one point over the $t$-line. In a uniformizer there, the orders are
$$
        \operatorname{ord}\ell=3,\qquad
        \operatorname{ord}(m-1/3)\ge4,\qquad
        \operatorname{ord}(n-1/27)=4 .                          \tag{2}
$$
Indeed $A-1/3=-(t-1)^2(t+2)^2/(12H^2)$, $p(U)-A=U(C-A)/(U-S)$ for finite $U$, and $n-1/27$ has a double zero on the $t$-line.

## A fiber with no vanishing proper subsum

At $(\ell,m,n)=(0,1/3,1/27)$ the 72 inverse points are simple and their $r$ coordinates are distinct. Vary $\ell$ alone through this point and let $a_i$ be the derivative of $r$ on sheet $i$. We claim that
$$
                 \sum_{i\in I}a_i\ne0
        \qquad(\varnothing\ne I\subsetneq\{1,\ldots,72\}).       \tag{3}
$$

Put $L=\ell/k$ and $U=L-r^3-rd$. With $m,n$ fixed at the indicated values take the resultant $R(r,L)=\operatorname{Res}_d(Q,N)$ of
$$
\begin{aligned}
 Q&=2r^6-5r^5+5L(r^3+r^2)-7/3+5rd^3-5r^3(r+1)d,\\
 N&=d^{12}+U^6-d^6/27 .
\end{aligned}
$$
These are the spatial equations after $c=U/d$. The weights of $r,L,d$ are $2,6,3$ and the weighted degrees are 12 and 36. Every resultant term has weight at most $12\cdot12+3\cdot36-3\cdot12\cdot3=144$ by the scaling rule in $d$. In particular $\deg_r R\le72$, $\deg_r R_L\le69$.

The [exact replay](cyclic_prym_uniform.py) gives the squarefree factor degrees of $R(r,0)$.

| Prime | Degrees |
|---|---|
| 11 | $2,2,2,2,8,10,12,34$ |
| 31 | $3,69$ |
| 41 | $1,3,4,5,59$ |

The degree and squarefreeness lift to characteristic zero. There is no root at $r=0$ and none of the recovered points can have $d=0$, since then $N=0$ forces $r=0$. Hence every resultant root gives an inverse point. The [finite flat degree 72](cyclic-prym-sheets.md#degree-and-trace) proves simplicity and uniqueness, including that the Jacobian is invertible. On these branches
$$
                   a_i=-\frac{R_L(r_i,0)}{k R_r(r_i,0)} .
$$
The derivatives are not all equal. Otherwise $R_L$ would be a constant multiple of $R_r$ at $L=0$ as polynomials by interpolation. The degrees would force $R_L$ to vanish there, whereas $R_L(1,0)=3$ modulo 11.

By Frobenius the Galois group over the rationals contains permutations of the displayed cycle types. It acts transitively since an orbit would have size a subset sum in both the first two rows, with 0 and 72 the only common possibilities. By taking a power in the third row there is a 59-cycle fixing the rest. All translates of its support intersect one another, and together they cover every sheet.

Suppose (3) fails. Some translate of the 59-cycle support must meet $I$ in a nonempty proper subset. Apply all powers of the corresponding conjugate cycle to the vanishing relation. The vector of derivatives on these 59 indices has constant cyclic convolution with the indicator of that subset, up to reversing the order. The indicator polynomial does not vanish at any nontrivial 59th root of unity, since the only rational polynomial of degree at most 58 vanishing there is a multiple of $1+X+\cdots+X^{58}$. Fourier inversion forces all 59 derivatives there to coincide. Applying the Galois group then makes every derivative equal. This proves (3).

## Trace of a component

Work over the smooth compact curve of $K(t,\ell)$. The inverse algebra is generically étale by (2) and the simple fiber. On any field component take the trace of $r$ to this base, summing its sheets. We show the trace is constant.

For an order on the base use its extensions normalized to agree on the base. In each extension let
$$
    M=\max\{0,-\operatorname{ord}(\ell)/6,
             -\operatorname{ord}(m)/12,-\operatorname{ord}(n)/18\} .
$$
Every sheet has $\operatorname{ord}r\ge-2M$. Otherwise take the maximum of the pole orders of $r,c,d$ divided by $2,3,3$ respectively and rescale by these weights in a further ramified extension. The leading residues would give a nonzero common zero of $k(r^3+cd),r^6+kr^3cd,c^6+d^6$, impossible for $k=5/7$.

Away from $H=0$ any pole in (1) lies above an unmarked value of $S$. On the quadratic curve the orders of $\ell,m$ are at least $-1,-2$ there and $n$ is regular. At $H=0$ away from such a value the orders of $\ell,m,n$ are at least $-1,-2,-3$, respectively, with no ramification in the quadratic curve. In both cases $2M<1$, so the trace has no pole, since its orders are integral. The only remaining case is a zero of $H$ at an unmarked value. Here $S$ is unramified and the quadratic curve is ramified. The orders are at least $-3,-6,-6$ on this curve, so the trace can have at most a simple pole. This accounts for at most two points, each fixed by the quadratic involution.

If $e=2$ there are no possible poles. Otherwise split the trace into even and odd parts under the involution. The even part has even orders at the fixed points and thus is constant. The odd part vanishes at every fixed point outside the possible poles, so its zero degree would exceed its pole degree unless it vanishes identically. This proves constancy in all cases.

At (2) every sheet lifts uniquely to the completed local ring. Its expansion through order three is $r_i+a_i\ell$ by (2). The component trace is the sum over a nonempty subset of these expansions. Constancy and (3) force the subset to be all 72 sheets. This proves uniform connectedness.

## The sixth root for two unmarked values

Now $u,v$ are outside the triple. Put $G=S(S-1)(S-u)^5(S-v)^4$. The odd valuations of $G$ on the $t$-line are at the ten points above $0,1,\infty,u$. Hence $K(t,\ell,\sqrt G)$ is biquadratic with third quadratic subfield ramified at the four preimages of $v$. It is unramified over $K(t,\ell)$ since the branch set of $G$ is contained in that of $\ell^2$ and the residue field is algebraically closed.

Apply the same trace argument on this biquadratic curve. All possible poles are simple and lie above the same at most two values of $t$. Average with the four characters. The invariant part has no poles since both possible values ramify. Each nontrivial part descends to its quadratic subfield, where it is odd. Only possible poles at branch points of that subfield can survive, since a pole at an unramified point of the subfield would pull back with order at least two. For the subfields with 14 or 10 branch points the previous zero count works. In the one with four branch points at most one possible pole is a branch point since $S$ takes distinct values at the two zeros of $H$. Thus the trace is again constant. Formula (2) still holds locally, proving connectedness over this biquadratic extension.

For the remaining cubic extension look at $t=0$. There $S-1$ has order one, $m,b$ vanish and the quadratic curve has $\operatorname{ord}\ell=1$ and $\operatorname{ord}G=2$. The coefficient point is the origin. It has twelve simple inverse points with nonzero $d$. Indeed set $z=c/d$, $R=r/d$. Then
$$
 z^6=-1,\qquad d=-(R+z)/R^3,\qquad
 (1+kz)R^2+((2-k)z+k)R+(1-k)z^2=0 .
$$
The replay checks that for each $z$ the quadratic has two distinct roots avoiding $0,-z$ and has nonzero leading coefficient. These are simple points by the successive eliminations. They give unramified sheets, also after adjoining $\sqrt G$. On any such sheet $\sqrt G$ has order one and cannot be a cube. Hence adjoining $G^{1/6}$ preserves degree 72 as claimed.

The same origin computation gives $\operatorname{ord}D(m)=\operatorname{ord}D(b)=4$ at these sheets in the quadratic extension. Indeed $p(U)-A$ and $p(U)-C$ have simple zeros on the $t$-line for either unmarked $U$, and $p(U)-B$ is a unit. For just one marked value placed at zero the unmarked evaluation still has order four there.

## Replay

From the repository root run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_uniform.py
~~~

The proof and SymPy replay were prepared with OpenAI Codex assistance.
