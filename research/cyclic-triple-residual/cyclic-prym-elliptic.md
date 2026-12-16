# Four elliptic factors and a split cubic support

Use the [six-sheet equation](cyclic-prym-six.md) at $k=5/7$. After adjoining $q^3=c^6+d^6$ the two-dimensional coefficient cover has **birational coordinates on a product of two fixed elliptic curves**. A particular diagonal with the twisting elliptic curve makes the entire sixth root rational. Its inverse image has a depressed cubic model (5) below. One may also mix in a point from the Fermat curve by ordinary elliptic addition.

This note and the [exact replay](cyclic_prym_elliptic.py) were prepared with OpenAI Codex assistance. The support is a candidate. Splitting the radical does not prove the required Gysin image or exactness.

## Coefficient coordinates

Over $\mathbb C$ let $\omega$ be a primitive cube root of unity. Set
$$
      \lambda=1-\omega,\qquad \tau=3(1+2\omega),\qquad
      \lambda^2=-3\omega,\quad\lambda^3=-\tau,\quad\tau^2=-27 .
$$
Use $E\colon 4U^3-V^2=27$ with origin at infinity and $[\omega] (U,V)=(\omega U,V)$. Put
$$
 \begin{aligned}
  n&=q^3=c^6+d^6,\qquad
  z^6=D=p^2-4p^3-4n+18np-27n^2,\\
  S&=q+3q^2,\qquad Q=q(1+3q+9q^2),\\
  L(p)&=p+S,\qquad M(p)=(1+6q)p+6q^2+9q^3=(1+6q)L(p)-Q.
 \end{aligned}
$$
The useful identity is $D=M(p)^2-4L(p)^3$. Consider the following three points of $E$.
$$
 \begin{aligned}
 E_0&=(U,V)=\left(\frac{1-3p}{z^2},\frac{2-9p+27n}{z^3}\right),\\
 E_\infty&=(U',V')=\left(\frac{p^2-3n}{q^2z^2},
                       \frac{2p^3-9pn+27n^2}{q^3z^3}\right),\\
 E_*&=(U_*,V_*)=\left(\frac{\lambda^2 L(p)}{z^2},
                       \frac{\tau M(p)}{z^3}\right).
 \end{aligned}                                                       \tag{2}
$$
The reversed point $E_\infty$ uses the discriminant of the reversed cubic. The three satisfy
$$
                         E_0+E_\infty=[\lambda]E_* .
$$
Indeed the chord from $E_0$ to $E_\infty$ has slope $2(p^2+pq+q^2)/(qL(p)z)$. The sum has coordinates
$$
 \left(\frac{L^3+D}{L^2 z^2},-\frac{M(L^3-2D)}{L^3 z^3}\right).
$$
For a general point $(u,v)$ the chord to $(\omega u,-v)$ gives
$$
 [\lambda] (u,v)=
 \left(\frac{u^3-27}{\lambda^2 u^2},\,
            \frac{v}{\lambda^3}\left(1+\frac{54}{u^3}\right)\right)
$$
and substitution proves the claim.

**Linear inverse.** Use $E_0,E_*$ as coordinates. Set
$$
  X=1/z,\qquad Y=3q/z,\qquad G=U+3U_*/\lambda^2,\qquad J=V_*/\tau .
$$
Then $G=X^2+XY+Y^2$ and
$$
       (3U-G)X+GY=V,\qquad (G-U)X+(G-2U)Y=3J .                       \tag{3}
$$
The determinant $-2(G^2-3UG+3U^2)$ is generically nonzero. Indeed the wedge computation below proves $E_0,E_*$ independent. Solve (3) and take
$$
              z=1/X,\qquad q=Y/(3X),\qquad p=(X^2-U)/(3X^2).
$$
This proves birationality. It also gives a way to use $E_0,E_\infty$ instead. The map from $E_0,E_*$ to those two points has degree three, since $[\lambda]$ has kernel $\{O,(0,\tau),(0,-\tau)\}$.

### The two endpoints

For completeness the cubic inverse for $E_0,E_\infty$ itself has the form
$$
   w=\frac{X-(V+\tau)/(2U)}{Y},\quad
   t=\frac{X-(V-\tau)/(2U)}{Y},\quad
   w^3=\frac{V'+\tau}{\tau-V},\quad wt=\frac{U'}{U}.
$$
Thus $Y=\tau/(U(t-w))$ and $X=(V+\tau)/(2U)+wY$. To verify it use
$$
 \begin{aligned}
     Y^3&=X^3-3UX+V,\\
     Y^2 U'&=UX^2-VX+U^2,\\
     Y^3 V'&=-2U^3+6U^2X^2-3UVX+V^2-VX^3 .
 \end{aligned}
$$
Over fixed $E_0$ the first equation gives a smooth plane cubic, since the discriminant on the right is $27(4U^3-V^2)=729$. The map to $E_\infty$ satisfies $dU'/V'=-dX/Y^2$ on this fiber.

There are two simple loci. The relation $V'=V$ is $p^3=n$, as in the [weighted sextic construction](cyclic-prym-fano.md). The relation $V'=-V$ is
$$
        p^3-9np+n+27n^2=0 ,
$$
equivalently $p=-q-3q^2$ for a choice of $q^3=n$. On taking $p=q$ in the first and $p=-q-3q^2$ in the second we have $U'=U$ in each case. The respective discriminants are
$$
        q^2(1-3q)^3(1+q),\qquad q^2(1+3q+9q^2)^2 .
$$
In particular the latter separates into the branches $z^3=\pm Q$.

## The fourfold and its differential

Adjoin $\xi^6=a^2(a+1/4)$, fixing a cube root $\kappa^3=2$. The other two elliptic factors are
$$
 \begin{aligned}
   E_F&\colon C^3+B^3=1,\qquad (C,B)=(c^2/q,d^2/q),\\
   E_\xi&=\left(3\omega X_4/\kappa^2,-\tau Y_4\right)\in E,\qquad
       X_4=a/\xi^2,\quad Y_4=a/(2\xi^3).
 \end{aligned}
$$
Here $X_4^3+Y_4^2=1$, with inverse $\xi=X_4/(2Y_4)$ and $a=X_4^3/(4Y_4^2)$. Both factors have $j=0$, the first by the Fermat cubic model.

Put $\ell=k(r^3+rd+cd)$, $m=r^6+k(r^3cd+r^2cd+rd^3)$ and $p=m+a\ell^2$. Thus the cover in $(r,c,d,a,q,z,\xi)$ has degree **24** over $E_0,E_*,E_F,E_\xi$. Indeed (3) gives $p,q,z$ uniquely. Choose the two square roots $c,d$ independently and then one of the six $r$ sheets. All these operations are on a general open. The field is connected since $c^6+d^6$ has simple zeros as a polynomial in $c$ over $\mathbb C(d)$, the covers for $z,\xi$ have independent simple branch divisors on the $(p,a)$ base, and the $S_6$ argument for $r$ still applies on a general $p$-line after adjoining $q$.

Write $\eta_0=dU/V,\ \eta_\infty=dU'/V'$. The differential transformation is
$$
 \begin{pmatrix}\eta_0\\ \eta_\infty/q\end{pmatrix}
    =\frac1{3z^5}
       \begin{pmatrix}9n-p&2(1-3p)\\
       2(1-3p)&(4p^2-p-3n)/n\end{pmatrix}
           \begin{pmatrix}dp\\dn\end{pmatrix}.
$$
The determinant of the displayed polynomial-fraction matrix is $D/n$. Thus
$$
  \eta_0\wedge\eta_\infty=\frac{dp\wedge dn}{9q^2z^4},\qquad
  \eta_0+\eta_\infty=\lambda\,dU_*/V_* .
$$
In particular $E_0,E_*$ are independent, as used in (3). Put
$\eta_F=dC/B^2$ and $\eta_\xi=\xi\, da/(a(a+1/4))=6\,dX_4/Y_4$.
Since $dn\wedge\eta_F=-12cdq\,dc\wedge dd$, their product is
$$
 \eta_0\wedge\eta_\infty\wedge\eta_F\wedge\eta_\xi
      =-\frac{4cd\,\xi}{3qz^4 a(a+1/4)}
                          dp\wedge dc\wedge dd\wedge da .               \tag{4}
$$
When using this formula for the 67 densities one must retain the factor $1/P'(r)$ from [the six-sheet calculation](cyclic-prym-six.md). Averaging away the $r$ sheet loses the class.

## Moving split graphs

In the product coordinates the inverse above a graph
$$
     E_\infty=[\alpha]E_0+[\beta]E_F+[\gamma]E_\xi+\delta
$$
splits into three graphs for $E_*$ precisely when
$$
      \alpha+1,\ \beta,\ \gamma\ \in (\lambda)\subset\mathbb Z[\omega] .
$$
Here identify the Fermat cubic with $E$ by a fixed isomorphism, take the three coefficients in $\mathbb Z[\omega]$ and $\delta$ a constant point. This is a statement about the degree-three map between products of elliptic curves. It is proved by dividing the right side after adding $E_0$ by $[\lambda]$, including the three choices of division of the constant. Conversely a section would give, on a general slice in each factor, a division of the corresponding translated endomorphism by $[\lambda]$. Rational maps on a smooth projective curve into an elliptic curve extend everywhere. A coefficient outside $(\lambda)$ has norm prime to three, whereas the degree of a nonconstant such composition must be divisible by three. This proves the criterion. One must check separately that the desired branch meets the open of (3).

For example take the individual branch $E_\xi=E_*$. On this branch
$$
             a=-\frac{L^3}{M^2},\qquad
             a+\frac14=\frac{D}{4M^2},\qquad
             \xi=\frac{Lz}{\kappa M}.
$$
Thus $\xi z^5=LD/(\kappa M)$ is rational over $p,q$. In fact the graph in the original [plus cover](cyclic-prym.md) has the following presentation. Put $T=\ell L(p)/M(p)$, a new auxiliary variable. Then
$$
 \boxed{\quad
  q^3=c^6+d^6,\qquad Q T^3-M(m)T+\ell L(m)=0,\qquad
  p=\frac{m-S T^2}{1+T^2},\qquad y=\frac{DT}{\kappa}.
       \quad}                                                       \tag{5}
$$
Indeed $p-m=-T^2 L(p)$ gives the formula for $p$. Substituting it into $TM(p)=\ell L(p)$ gives exactly the cubic. Conversely these two identities on their common open give the required $a$ and $y=\ell\xi z^5$. In (3) the factors $E_0,E_*$ are still independent on the graph and the general sextic in $r$ has nonzero leading coefficient. Hence the open conditions here leave an actual family. The opposite root $a(a+1/4)z/\xi$ is rational there as well.

A branch mixing the Fermat curve can be taken just as explicitly on a finite cover. For instance put $\nu^2=q$ and take $E_N=(3(d/\nu)^2/\kappa^2,\tau(c/\nu)^3)$. Then $E_N\in E$ and
$$
                 E_\xi=E_*-E_N
$$
selects one division of $E_0+E_\infty=[\lambda] (E_\xi+E_N)$. Here one uses ordinary elliptic addition in (2), recovers $a,\xi$ from $X_4,Y_4$ and retains the six-sheet equation $P(r)=p$. These recipes supply alternatives for the supported-class search. They do not assert that a restriction or trace pairing on a smooth projective model is nonzero.

## Marking the cubic and its two quartics

Here is another source of exactly the reversed point in (2). In this section $t$ is a new parameter. Put
$$
  e=t(t+1),\qquad E_t=t^2+t+1,\qquad j=(t-1)(t+2)(2t+1),
  \qquad n=\frac{e^2}{4E_t^3}.
$$
An ordering of the three roots of $D(p,n)$ is
$$
 (p_1,p_2,p_3)=\frac1{4E_t^2}
       \left(e(t^2+t+4),\ (t+1)(4t^2+t+1),\ -t(4t^2+7t+4)\right).
$$
For two coefficients $\alpha,\beta$ define
$$
 \begin{aligned}
 a_0&=(2t+1)^3,\qquad b_0=(t-1)^3(t+1),\\
 N&=\alpha a_0-\beta b_0,\qquad \mathcal A=\alpha\beta(\alpha+\beta),\\
 H&=3(N')^2-4NN'',\qquad G=NH'-HN'.
 \end{aligned}
$$
Primes fix $\alpha,\beta$. The discriminant of the quartic $N$ is $-314928\,\mathcal A^2$ and
$$
              G^2-H^3/3=62208\,\mathcal A N^3 .
$$
Consequently for $s^2=N,\ R^6=-2304\,\mathcal A,\ \chi^3=1/12$ the point
$$
   (\widehat U,\widehat V)=\left(\frac{\chi H}{R^2 N},\frac{G}{R^3s^3}\right)
              \in E,\qquad \frac{d\widehat U}{\widehat V}
                        =\chi R\frac{dt}{s}                            \tag{6}
$$
gives a nonconstant elliptic map when $\mathcal A\ne0$. All identities in this section are on general opens.

Choose a mark $h$ and suppose
$$
       \alpha : \beta=(p_3-h)(p_1-p_2):(p_1-h)(p_2-p_3).
$$
Substitute this ratio **after** the differentiations in (6). Set $s_h=\chi R e j/(4E_t^2 s)$. Then
$$
  s_h^6=n^2 D(h,n),\qquad
  (\widehat U,\widehat V)=\left(\frac{h^2-3n}{s_h^2},
                      \frac{2h^3-9hn+27n^2}{s_h^3}\right).             \tag{7}
$$
To verify, use the two displayed entries of the ratio as the actual coefficients. Direct substitution gives
$$
 \begin{aligned}
  N&=-\frac{e j^3}{16E_t^4},&
  \mathcal A&=\frac{e j^3 D(h,n)}{256E_t^6},\\
  H&=\frac{3j^4(h^2-3n)}{4E_t^4},&
  G&=-\frac{3j^6(2h^3-9hn+27n^2)}{16E_t^6}.
 \end{aligned}
$$
The formulas give (7), and homogeneity gives every common scaling. Thus the quartic has produced the reversed point at $p=h$, with its specified sixth root. The differential in (6) is relative to the quartic coefficients, and is not a formula for arbitrary variation of the mark.

To see which marks occur, take the fractional linear coordinate
$$
                 X=v\frac{p-m}{p-b},\qquad b=m-\ell^2/4 ,
$$
and write $A,B,C$ for the images of $p_1,p_2,p_3$. Inverting the cross ratio gives
$$
 \begin{aligned}
  \mathcal Q&=(A-B)a_0-(B-C)b_0,&
  \mathcal N&=C(A-B)a_0-A(B-C)b_0,\qquad v=\mathcal N/\mathcal Q,\\
  b&=\frac{(A-B)a_0 p_1-(B-C)b_0 p_3}{\mathcal Q},&
  m&=\frac{C(A-B)a_0 p_1-A(B-C)b_0 p_3}{\mathcal N}.
 \end{aligned}
$$
In fact $4E_t^2(p_1-p_2)=b_0$ and $4E_t^2(p_2-p_3)=a_0$. The two quartics $\mathcal Q,\mathcal N$ therefore use exactly $h=b,m$ respectively.

Let $\delta=(A-B)(A-C)(B-C)$ and $F(X)=J(X-A)(X-B)(X-C)$. Then
$$
    F(v)=-\frac{J e j^3\delta^2}{\mathcal Q^3},\qquad
    m-b=\frac{e j^3\delta}{4E_t^2\mathcal Q\mathcal N}.
$$
For a sixth root $y_v^6=F(v)/v^2$ we get
$$
                     \mathcal N=-J\delta\, E_t^2\ell^2/y_v^6 .
$$
After adjoining $\sqrt{-J\delta}$ over the cubic coefficients this directly gives a square root of $\mathcal N$. With the coefficient roots held fixed, a primitive sixth-root action on $y_v$ acts on that square root by the sign and hence on (6) by inversion. This character distinction matters for any proposed trace.

## Replay

From the repository root run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_elliptic.py
~~~

The SymPy checks include the two cubic invariants, the differential determinant, both inverses, the diagonal sum and support, and the covariant and cross-ratio identities of (6)–(7). The degree and character arguments require mathematical review.
