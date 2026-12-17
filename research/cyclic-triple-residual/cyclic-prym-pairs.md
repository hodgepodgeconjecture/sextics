# A cubic in the Prym parameter after quartic pairing

**Equivalent test for review at the fixed member.** The [quartic pairs](cyclic-quartic-pairs.md) lead to a family of genus-four curves. Applying the [two finite traces](cyclic-prym-traces.md) to this family cancels the square root of the pair parameter. A cubic discriminant gives a polynomial of degrees $(12,12,8,3)$ in $(x,y,z,a)$. All 67 labels transfer, including the protected source itself. I have no rational primitive. Prepared with OpenAI Codex assistance.

The [`off-paired` construction by `fqlx`](https://github.com/hodge-computer/sextics/pull/325) suggested revisiting the curves on the pair space. Here the slice over a fixed pair parameter is a smooth weighted sextic threefold generically. Its [birational geometry](cyclic-quartic-birational.md) places restrictions on attempts to use genus one.

## Two short tests

Work over $\mathbb C$ with independent variables $x,y,z,a$. Write $k=5/7$, $w=z^2-4$, $D=w-4k^2a$. Take a cubic in a formal variable $R$,
$$
 \begin{aligned}
 Q={}&D\big(1+x^6+y^6-zR^3+kR^2xy+kRy^3\big)\\
     &+k^2 y^2\big(x^2+a(w(R+x)^2+4kx(R+x))\big),\\
 Q={}&q_3R^3+q_2R^2+q_1R+q_0,\qquad
 P=\operatorname{disc}_R(Q)/D,\\
 I={}&q_2^2-3q_3q_1,\qquad
 J=2q_2^3-9q_3q_2q_1+27q_3^2q_0 .
 \end{aligned}                                                        \tag{1}
$$
Thus $4I^3-J^2=27z^2D^3P$. Put $f_-=a^4(1+4a)^5P$. A protected certificate exists if and only if
$$
 \boxed{\quad
 \sum_{j=x,y,z,a}\left(\partial_j H_j-\frac{\partial_j f_-}{6f_-}H_j\right)
    =\frac{xJ}{P}
 \quad}                                                              \tag{2}
$$
has a solution by rational functions, with **arbitrary poles**. One can instead take
$$
                       \frac{400a^2+1739a+196}{a(1+4a)y}              \tag{3}
$$
on the right. At $y=0$, $P=-27z^2D^3(1+x^6)^2$ and $P_y=0$. Below is a primitive of the leading logarithmic residue of (3).

## A varying pair

Use $u,v,T,x,y,w_0$ in record order, with $v=1$, and now let $R=uw_0$, $U=u^3$, $W=w_0^3$, $t=T^3$. Write the fixed equation as
$$
 F=U^2+W^2+L U+E W+M,\qquad
 \begin{aligned}
  L&=k(t+xy),\quad E=0,\\
  M&=1+t^2+x^6+y^6+k(R^2xy+Ry^3+Ryt+txy).
 \end{aligned}
$$
We will also use first variations of $M,L,E$. The symbols $w,D$ from (1) stay separate from $w_0$. For a pair of roots of $U^2F$ over $T,x,y,R$, take their product divided by $R^3$ as $j$, and write
$$
 z=j+1/j,\qquad s=j-1/j,\qquad s^2=w .
$$
Then
$$
 \begin{aligned}
 U^2 F&=\left(U^2+\frac{jL-E}{s}U+jR^3\right)
         \left(U^2+\frac{E-L/j}{s}U+R^3/j\right)+U^2G,\\
 G&=M-zR^3+\frac{L^2-zLE+E^2}{w}=A t^2+B(R)t+C(R).
 \end{aligned}                                                       \tag{4}
$$
Thus $G=0$ on the pairs. With $M,L,E$ fixed as polynomials in the base coordinates, let $Q_j$ denote the first quadratic. At its two roots $r$, differentiating (4) in $j$ gives
$$
  \sum_{Q_j(r)=0}\frac{r}{(U^2F)'(r)}
   =-\frac1{G_j}\sum_{Q_j(r)=0}\frac{\partial_j Q_j(r)}{r Q_j'(r)}
   =\frac1{jG_j}.
$$
Primes here are ordinary $U$ derivatives with $W=R^3/U$. This is the simple residue trace, up to a common factor $1/3$ from the change of variables. It holds also with numerator $T^i$, $i=0,1$, as this is constant on the four roots. The incidence transpose returns twice the input because the four-root trace vanishes. See the [incidence argument](cyclic-quartic-pairs.md#the-six-pairs).

Use the [box labels](cyclic-prym-fixed.md#labels-and-consequences) $N$. Strip $T^i$, where $i$ is its exponent modulo three. Write $N/T^i=\dot M+\dot L U+\dot E W$ by pairing all possible $u,w_0$ factors. Each term has difference of exponents $0,3$ or $-3$. Vary $F$ by adding $\epsilon N/T^i$. The double pole with numerator $N$ is minus the first variation of the simple pole with numerator $T^i$. At the center
$$
                w\dot G=w\dot M+L(2\dot L-z\dot E).
$$
For these variations $A$ is independent of $R$, $\deg_R B\le1$ and $\deg_R C\le3$ to first order. To use a family one may discard all higher terms in $G$ at this step. Passing from the normal $j$ to the normal $T$ gives, up to a fixed sign and scalar, the simple density
$$
        \frac{dx\wedge dy\wedge dz}{s}\wedge \frac{T^i\,dR}{G_T}.
                                                                        \tag{5}
$$
Indeed $dj/j=dz/s$. Changing the lift of the parameter derivative alters the first variation of a top form by an exact differential. In particular one must vary (5) as a **form**.

## Normalizing the curve and canceling the square root

Write $B=B_1R+B_0$, $R_0=-B_0/B_1$, $g=C(R_0)$, $d=g/C'(R_0)$, $e^6=g/A$. The substitution $R=R_0+d\sigma$, $T=e\theta$ gives
$$
 G/g=\theta^6+\ell\sigma\theta^3+1+\sigma+m\sigma^2+n\sigma^3,\quad
 \ell=B_1de^3/g,\quad m=C''(R_0)d^2/(2g),\quad n=C_3d^3/g .
$$
Here $C_3$ is the cubic coefficient. The Jacobian of $(\ell^2,m,n)$ with respect to $(x,y,z)$ is nonzero at $(1,2,3)$, checked in the [replay](cyclic_prym_pairs.py). Thus the generic trace identities apply, and the curve has genus four. All normalizations can be made over a finite extension.

Use the auxiliary variable $p=m+A\lambda\ell^2$. With $\Delta_\lambda=\operatorname{disc}_R(C+\lambda B^2)$ we have
$$
 \operatorname{disc}_\sigma(1+\sigma+p\sigma^2+n\sigma^3)
         =d^6\Delta_\lambda/g^4 .
$$
Use the [two traces](cyclic-prym-traces.md#setting-and-result) and the [opposite line](cyclic-prym-traces.md#the-remaining-prym-line). For $i=0,1$ the factors from the left side of (5) in the curve variable are respectively $de/g$ and $de^2/g$. The transferred one-forms, up to nonzero constants, are respectively
$$
 \frac{B_1(9g C_3-(g/d)M_2)\,d\lambda}
      {[\lambda^2(1+4A\lambda)\Delta_\lambda^5]^{1/6}},
 \qquad
 \frac{d\lambda}{[\lambda^4(1+4A\lambda)^5\Delta_\lambda]^{1/6}},
 \qquad M_2=C''(R_0)/2+\lambda B_1^2.
$$
For example the numerator of the first normalized trace uses $9n-p$. Multiply by $de/g$ and $dp=\ell^2A\,d\lambda$ and divide by the sixth root of $\ell^6(A\lambda)^2(A\lambda+1/4)(d^6\Delta_\lambda/g^4)^5$. Substitution gives the first expression up to a constant. The reverse compositions have multiplier six before the harmless constants are suppressed.

For the variation allow $D=w(1-4a(A-1))$, which specializes to (1). Set
$$
 \lambda=\frac{aw}{D},\qquad
 1+4A\lambda=(1+4a)\frac{w}{D},\qquad
 \frac{\partial\lambda}{\partial a}=\frac{w^2}{D^2},\qquad
 Q=DC+awB^2,\qquad P=\frac{\operatorname{disc}Q}{D}=D^3\Delta_\lambda.
$$
Now $1/s$ from (5) cancels. The additional factors in front of the two forms are $wD$ and $1$ respectively, after replacing the discriminants and extracting the new twists. With $b_i=wB_i$ put
$$
 K=\frac{2I b_0-(q_2q_1-9q_3q_0)b_1}{D},
 \qquad f_+=a^2(1+4a)P^5 .
$$
Indeed $K=wD B_1(9g C_3-(g/d)M_2)$ by translating the cubic to $R_0$. Suppressing the new base volume $dx\wedge dy\wedge dz\wedge da$, the two densities are
$$
                         K/f_+^{1/6},\qquad 1/f_-^{1/6}.               \tag{6}
$$
The definitions of $Q,P,K$ give polynomials even to first order in every indicated variation. This follows by exact division in the replay. At the center $Q$ agrees with (1), where the two terms quadratic in $a$ in $DC+awB^2$ have canceled. The twists have degree six as extensions by the simple zeros of $P$ in $a$ away from the marks. The replay checks these on the same specialization of $x,y,z$.

## Transferring all the labels

For each label vary (6) at fixed $x,y,z,a$. With the connection on the left of (2) and the corresponding twist, the right sides, up to an overall sign, are
$$
 \begin{array}{c|c|c}
 i&\text{twist}&\text{right side}\\\hline
 0&f_+&\dot K-5K\dot P/(6P)\\
 1&f_-&-\dot P/(6P).
 \end{array}
$$
Every nonzero linear combination **within a row** is an equivalent test. Pullback and trace on each incidence commute with first variation modulo exact forms by the [absolute argument](cyclic-prym-traces.md#absolute-exactness-and-the-protected-density). In detail, extend derivations to the separable fields. Two lifts differ by a spatial vector field, whose Lie derivative of a top form is exact. All coordinate changes above were made on the whole form before varying and the surviving scalar factors are constant. Traces commute with spatial differentiation. Thus applying the reverse incidences gives a nonzero constant multiple of the original class. Finite extensions used to normalize the curve are harmless by normalized trace. Finally, projection of a primitive to the specified sixth-root character yields four rational functions in (2). This proves the equivalence by the [fixed-member theorem](cyclic-prym-fixed.md).

For the protected source $u^3x^3$, $\dot Q=2kx^3y(x+2ak(R+x))$, giving 136 and 12 terms in $\dot P,\dot K$, respectively. For $Tv^4x$, $\dot Q=xD$ and $\dot P=-2xJ$, proving (2).

## Scaling and the logarithmic residue

Use the [nine terms](cyclic-prym-scaling.md) given in the original variables by
$$
     yN_9=T\left(uF_u-TF_T+6(T^6-(u^3+y(uw_0+vx))^2)\right).
$$
Here $F$ is homogeneous with $v$ restored. Put $V=-3z\partial_z-6(a+1/k^2)\partial_a$. Direct substitution gives
$$
          y\dot Q=VQ+R Q_R+6Q,\qquad \dot D=0,\qquad VD=-6D .
$$
A cubic discriminant has coefficient degree four and scaling weight six in $R$, giving $y\dot P=VP+24P$. Write $h=a^4(1+4a)^5$. Subtracting the twisted divergence of $V/y$ from $-\dot P/(6P)$ gives
$$
 \frac{5-(a+1/k^2)h'/h}{y}
             =-\frac{400a^2+1739a+196}{25a(1+4a)y},
$$
proving (3).

In particular, for (3) the vector $25V/y$ reproduces the whole $1/y$ term in the twisted divergence. Its error is regular and vanishes at least to order one in $y$ at the generic point of that boundary. Indeed $P|_{y=0}=-27z^2D^3(1+x^6)^2$ has $V$-weight $-24$, and $P_y|_{y=0}=0$. This calculation leaves the global problem open. A useful way to keep the factorization while varying the cubic is to write $z^2=4(1+ak^2)b$ and hold $b$ fixed along $V$.

## Replay

~~~sh
d=research/cyclic-triple-residual
for t in quartic_pairs prym_traces prym_scaling prym_pairs; do
    python3 -B "$d/cyclic_$t.py" || exit 1
done
~~~

Use Python 3.10 or later with SymPy, NumPy and PyYAML. The [new replay](cyclic_prym_pairs.py) includes the changing quartic, both normalizations to sixth powers, open conditions on the curve, polynomial divisions and parity checks on all 67 labels, the two indicated single labels and the nine-term identity. The use of the field correspondences is a mathematical argument for review.
