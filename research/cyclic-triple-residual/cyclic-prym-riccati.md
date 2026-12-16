# A Riccati system for the moving point

**Construction test and restrictions for review.** On the [negative sixth-root curve](cyclic-prym-one-pole.md), the direct scalar equation has a version with three free components and two first-order equations for the point. The dependence on the point is at most quadratic. This follows the [tangent field construction (5)–(6)](cyclic-prym-residues.md#a-formula-without-interpolation), using a field whose last component has degree two.

The most immediate vector fields furnished by **each of the 26 labels** fail this test, allowing even an algebraic point. There are two reasons. Transversality at $\ell=0$ forces a fractional order on a simple inverse sheet. For the other three types of fields, the proposed primitive would lift a curve of very small pole orders through the degree-72 map. Both restrictions leave open other vector fields and correction modulo the full operator space.

## The two equations

Use the [label table](cyclic-prym-leaves.md#representatives-with-a-holomorphic-last-factor) with $K=\mathbb C(r,c,d)$ and $k=5/7$. Set
$$
\begin{aligned}
 \ell&=k(r^3+rd+cd), & m&=r^6+k((r^3+r^2)cd+rd^3), &
 n&=c^6+d^6,\\
 R&=\ell/2,& b&=m-R^2,&
 D(p)&=p^2-4p^3-4n+18np-27n^2,\\
 f(p)&=(p-b)^5(p-m)^4D(p),& y^6&=f(p),&
 \Omega&=db\wedge dm\wedge dn .
\end{aligned}
$$
Use $b,m,n$ as independent coordinates unless specified. A negative test asks for exactness of $S\Omega\wedge dp/y$. Put
$$
 P(p)=4p^2+(36n-1)p-15n,\qquad
 W=(P(b),P(m),2n(27n-1)),\qquad
 \mu=5b/6+2m/3+1/24.
$$
For any spatial vector field $Z=(Z_b,Z_m,Z_n)$ form the following data. Divergence is taken in $\Omega$.
$$
\begin{aligned}
 Q&=\operatorname{div}Z-S,\\
 V&=QW/4+
   (2(1-3b)Z_n-bZ_b,\ 2(1-3m)Z_n-mZ_m,\ -9nZ_n),\\
 A(p)&=QP(p)/4+2(1-3p)Z_n=a_0+a_1p+Qp^2,\\
 M&=\operatorname{div} V-a_1-Q\mu+Z(\mu).
\end{aligned}                                                       \tag{1}
$$
Seek a finite point $t$ with $f(t)\ne0$ satisfying
$$
 \boxed{\quad
 \begin{aligned}
               Z(t)&=a_1-M+(Q-S)t,\\
               V(t)&=a_0+Mt+St^2 .
 \end{aligned}\quad}                                                 \tag{2}
$$
The coefficients of $Z$ and the point $t$ may be in a finite extension of $K$. A solution gives the primitive, after normalized trace, by contracting $\Omega\wedge dp/y$ with
$$
               \frac{\Xi}{p-t},\qquad
                  \Xi=V+pZ+A(p)\partial_p .
$$
One can also replace $S$ by $S+U$ for any $U$ in the sum of the [four operator images](cyclic-prym-leaves.md#an-equation-allowing-both-moduli-to-move) and subtract a primitive for $U$. The restrictions below concern the specified representatives and choices in (1).

Indeed, $\Xi$ is tangent to the branch graphs and
$$
             \frac{\Xi f}{6f}=2a_1+Q\mu-Z(\mu)+2Qp .
$$
Thus its divergence in the four-form density is $M+p\operatorname{div}Z$. Subtract the desired $S$ from the divergence of $\Xi/(p-t)$ and multiply by $(p-t)^2$. The quadratic term vanishes, and equating the linear and constant terms to zero gives (2). In particular the spatial field $V+tZ$ satisfies
$$
      (V+tZ)(t)=A(t),\qquad
      \operatorname{div}(V+tZ)=\frac{(V+tZ)(f(t))}{6f(t)} .             \tag{3}
$$
The second identity says that the residue two-form is closed.

## A restriction independent of the label

Suppose $S$ is regular at the generic point of $R=0$. This holds for every label. **No $Z$ over $K$ that is regular and transverse at this point can work**, even for algebraic $t$.

In fact the surface $R=0$ is integral, by solving $cd=-r^3-rd$ and primitivity of this linear polynomial in $c$. It is generically étale over $(m,n)$, and there are even [twelve simple sheets at the origin](cyclic-prym-uniform.md#the-sixth-root-for-two-unmarked-values). Use the coordinates $R,m,n$ and let $H$ be the restriction of $Z(R)$ to $R=0$, assumed nonzero. Write
$$
           W_*=P(m)\partial_m+2n(27n-1)\partial_n
$$
for the induced vector field of $W$ there. Since $\Omega=-2R\,dR\wedge dm\wedge dn$, the leading terms of (1) are
$$
\begin{aligned}
 Q&=H/R+O(1),\quad V(R)=(36n-1)H/8+O(R),\\
 (V(m),V(n))&=(H/(4R))(P(m),2n(27n-1))+O(1),\\
 M-a_1&=\frac{W_*H+(2m+90n-5/3)H}{4R}+O(1).
\end{aligned}                                                       \tag{4}
$$
For example $W(R)=R(4m-2R^2+18n-1/2)$, and the part of $V(R)$ besides $QW(R)/4$ is $-bZ(R)-R(Z(m)/2+3Z(n))$.

Use Puiseux expansions in $R$ over the algebraic closure of the surface field, with the tangential derivatives fixing $R$. If $t$ has negative order $\lambda$, the leading terms of the first equation force $\lambda=1$, impossible. Its constant coefficient must therefore be
$$
              t_0=(W_*H/H+2m+90n-5/3)/4 .
$$
This belongs to the surface field itself. Taking the order $-1$ terms in the second equation then gives
$$
                              W_*t_0=P(t_0).                         \tag{5}
$$

Choose a simple sheet at $(m,n)=(0,0)$ on this surface. Embed its function field into $\mathbb C(\xi)((q))$ by taking $n=q^2$, $m=\xi q+O(q^2)$ and extending $W_*$ as $q(27q^2-1)\partial_q$. Here $\xi$ is transcendental and constant for the derivation. The equation $W_*m=P(m)$ uniquely gives the series since the multiplier for the coefficient of degree $j\ge2$ is $1-j$. Substitution is injective on the completed local ring by the lowest terms of weights one and two, and the étale sheet has the same completion. In this field the derivation preserves nonnegative orders and does not decrease any order. By (5) there is no pole of $t_0$, and its constant term is either $0$ or $1/4$. Consequently the constant term of $W_*H/H$ is $5/3$ or $8/3$. But it equals the integer $-\operatorname{ord}_q H$. This proves the restriction.

For instance $S=\partial_\ell B$ with $B=h/J$, $J=\det\partial(\ell,m,n)/\partial(r,c,d)$ and $h$ a nonzero linear combination of $r,c,d$, suggests $Z=(B/2)\partial_R$ at fixed $m,n$. It is transverse. So is the field with the additional term $RB\partial_m$ at fixed $R,n$ for $S=(\partial_\ell+R\partial_m)B$. This includes the [quadratic multiplier $vx$](cyclic-prym-dual.md). The same obstruction persists on adding any regular tangential field at $R=0$.

## The other three coefficient derivatives

In $b,m,n$ coordinates put $E=2b\partial_b+2m\partial_m+3n\partial_n$. In each row take $B=h/J$, where $h$ is any nonzero constant linear combination of the factors of that row in the negative label table. We exclude these choices in (1).
$$
\begin{array}{c|r|l|l|l}
   (i,j)&\#& S & Z & Q\\ \hline
   (2,1)&15&(\partial_b+\partial_m)B&B(\partial_b+\partial_m)&0\\
   (3,1)&4&\partial_nB&B\partial_n&0\\
   (1,1)&4&-EB-5B&-BE&-2B
\end{array}
$$
The argument uses the fact
$$
                         K=\mathbb C(R,m,n,B).                      \tag{6}
$$
Indeed $h$ has weight less than 28 in weights $(2,3,3)$, so $B$ has trace zero by the [degree and trace formula](cyclic-prym-sheets.md#degree-and-trace). Being nonzero it does not lie in the coefficient field. The group $S_{72}$ in the [sheet calculation](cyclic-prym-sheets.md) acts doubly transitively, so the values on the 72 sheets are all distinct.

### Lifting a curve

Write $Y=(V+tZ)/B$. We will give two algebraically independent first integrals $I_1,I_2$ of $Y$, chosen from an explicit list in each row, and a coordinate $x$ with $Yx\ne0$. Work over the algebraic closure of $\mathbb C(I_1,I_2)$ as constants, choosing a field factor after this extension. The field with $t$ adjoined to $K$ is algebraic of finite degree over $\mathbb C(I_1,I_2,x)$. The other first integrals become constants too, since a nonzero derivation of a one-dimensional function field over algebraically closed constants has no further constants.

Let $L$ denote the small curve field over these constants given below. It contains $x,R,m,n,t,Yx$. We claim that the three spatial coordinates $r,c,d$ along the curve all belong to
$$
                              L(f(t)^{1/6}).                          \tag{7}
$$
To see this, write $\Omega=G\,dx\wedge dI_1\wedge dI_2$ before making the constants algebraically closed. The nonzero $G$ belongs to $L$ after extending constants. In the formulas below $b,m,n$ are rational expressions in $x$, the listed integrals and the indicated algebraic coordinate if present. Derivatives in $I_1,I_2$ of any other listed integral algebraic over them are also in the constant field. Differentiation of the algebraic coordinate uses its displayed equation. Hence the determinant giving $G$ is in $L$. Equation (3) is
$$
                       Y\left(\frac{G B\,Yx}{f(t)^{1/6}}\right)=0 .
$$
Thus $B$ is in (7), and (6) proves the claim.

Here is a common bound to apply to (7). At any place, write $\nu(g)$ for the nonnegative pole order of a function. Then
$$
 \max\left\{\frac{\nu(r)}2,\frac{\nu(c)}3,\frac{\nu(d)}3\right\}
   \le
 \max\left\{\frac{\nu(R)}6,\frac{\nu(m)}{12},\frac{\nu(n)}{18}\right\}. \tag{8}
$$
If the left side were strictly larger, rescale by a uniformizer to these weights, with a root if necessary. The leading terms would give a common nonzero zero of $r^3+cd,\ r^6+kr^3cd,\ c^6+d^6$, impossible for $k=5/7$. In particular pole orders at most $(1,2,3)$ on the right allow **no** spatial pole.

### The first two rows

For $(2,1)$, (1) and (3) give
$$
    (Yb,Ym,Yn,Yt)=(t-b,t-m,0,0),\qquad YR=-R/2.
$$
Use $x=R$ and the first integrals $t,n,(m-t)/R^2$. They include two independent ones since together with $R$ they recover $b,m,n$ and $Y$ is nonzero. Over the enlarged constants $L$ is rational in $R$. The value $f(t)$ is a nonzero constant times $R^{18}$. Thus (7) is just $L$ and $(R,m,n)$ are polynomials of degrees at most $(1,2,0)$.

For $(3,1)$ the corresponding formulas are
$$
 (Yb,Ym,Yn,Yt)=(2-6b,2-6m,t-9n,2-6t),\qquad YR=-3R .
$$
Use $x=R$ and the first integrals
$$
              \frac{m-t}{R^2},\qquad\frac{1-3t}{R^2},\qquad
              \frac{2-9t+27n}{R^3}.
$$
Again there are two independent ones. Here $27D(t)=4(1-3t)^3-(2-9t+27n)^2$, so $f(t)$ is a nonzero constant times $R^{24}$. Field (7) is again rational in $R$, now with degrees at most $(1,2,3)$. In each case (8) forces $r,c,d$ to be constant, contradicting the variation of $R$.

### The last row

For $(1,1)$ put $U(j)=(j+3n)/2-2jt$. We get
$$
 (Yb,Ym,Yn,Yt)=(U(b),U(m),n(1-3t),U(t)),\qquad YR=R(1/4-t).
$$
Set $x=t/R^2$ so $Yx=3n/(2R^2)\ne0$. The three first integrals are
$$
 H=\frac{m-t}{R^2},\qquad
 A_*=\frac{t^2-3n}{R^4},\qquad C_*=\frac{2t^3-9tn+27n^2}{R^6}.
$$
The formulas are
$$
 \begin{aligned}
   w^2&=x^3-3A_*x+C_*,\qquad R=\frac{w}{\sqrt3(x^2-A_*)},\\
   t&=R^2x,\qquad m=R^2(x+H),\qquad n=R^4(x^2-A_*)/3.
 \end{aligned}
$$
They show again that two independent first integrals exist. Moreover
$$
             R^{12}(4A_*^3-C_*^2)=27n^2D(t)\ne0
$$
so $L$ is the elliptic field in $x,w$. Up to a nonzero constant $f(t)=R^{30}/n^2$, and $n$ is a nonzero constant times $R^3 w$. Hence (7) requires just a cube root of $w$.

At infinity on the elliptic curve the pole orders of $x,w$ are two and three, so $R,m,n$ are regular. At each root of $x^2-A_*$ one has $w\ne0$, thus no further ramification there. For $A_*\ne0$ these roots are simple and the pole orders are at most $(1,2,3)$, giving the same contradiction by (8). If $A_*=0$, at $x=0$ the pole orders are $(2,4,6)$ since $H\ne0$. These are the only possible poles. By (8) the function $r$ is constant and $c,d$ have pole orders at most one there. But then $r^6+k((r^3+r^2)cd+rd^3)$ has pole order at most three, contradicting the order four of $m$. This finishes the three rows.

## Replay

Run from the repository root with Python 3.10 or later, SymPy, NumPy and PyYAML.
~~~sh
export OPENBLAS_NUM_THREADS=1
d=research/cyclic-triple-residual
for t in sheets dual uniform riccati; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~
The last replay checks (1)–(4), the special vector fields and the first integrals, curve equations and discriminants. The curve lifting and valuation arguments require mathematical review. Prepared with OpenAI Codex assistance. No successful point or Lean certificate is provided.
