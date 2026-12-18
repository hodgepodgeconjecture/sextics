# Raising and lowering the pole order on the spatial cone

**Equivalence and propagation for review.** Use just the two spatial polynomials $L,M$ of the [fixed instance](../../data/cyclic-triple-residual/instance.rec). A single second-order operator, modulo divergences tangent to both polynomials, works for **both** rotation characters and all 67 labels. This is the same Euler–Poisson–Darboux operator that occurred in the [moving-sheet construction](cyclic-prym-darboux.md), now with no restrictions on the rational poles.

An $\mathfrak{sl}_2$ action lets us construct a solution starting from a relation at **any derivative order**. In the opposite direction we can use higher pole numerators. At pole order four, spatial polynomials times $1$ or $T$ span all 67 protected directions of type $(1,3)$. A relation for **one** of them with nonzero Jacobian class suffices. A split example in each character really uses the second derivative. The protected certificate remains open.

This extends the [strict projection lemma](cyclic-prym-strict.md#a-projection-lemma) and the [scalar pencil](cyclic-prym-scalar.md). The aim, as in the [off-paired proof](https://github.com/hodge-computer/sextics/blob/01e2d01b0cf5a2fba39c1446c5fc478a3decb18f/data/off-paired/solution.md) by `fqlx`, is to propagate one relation without expanding a large denominator. This note and the [replay](cyclic_prym_ladder.py) were prepared with OpenAI Codex assistance.

## The equation

Write $z=(u,v,x,y,w)$ for the spatial variables, and
$$
\begin{aligned}
 k&=5/7,\qquad L=k(u^3+uyw+vxy),\\
 M&=u^6+v^6+x^6+y^6+w^6+k(u^3vxy+u^2xyw^2+uvy^3w),\\
 P&=M-L^2/4,\qquad F=T^6+LT^3+M.
\end{aligned}
$$
Take $j=0,1$ and a source $T^j(A+T^3 B)$ of degree six. For the original source use $j=0$, $A=u^3x^3$ and $B=0$. Define
$$
 d=6-j,\qquad \mu=(2-j)/6,\qquad \rho=1-2\mu .
$$
Use homogeneous rational functions of $z$ over $\mathbb C$. For each integer $a$ work modulo
$$
      \{\operatorname{div}S:S(L)=S(M)=0,
                S\text{ has component degrees }a+1\}
$$
in degree $a$. Divergence uses ordinary spatial volume. Denote the quotient by $\mathcal B_a$, using $\equiv$ for equality in it. Multiplication by $L,M$ descends.

Lift $\partial_L,\partial_M$ to commuting homogeneous fields $U,R$ on $z$ by fixing any three spatial coordinates completing $L,M$ to a transcendence basis. For instance one can use $x,y,w$. Define on densities
$$
 Xf=\operatorname{div}(f U),\qquad Df=\operatorname{div}(f R),\qquad
 Y=X+\tfrac L2 D .
$$
Thus $Y$ differentiates in $L$ keeping $P$ fixed. The operators $X,Y$ lower degree by three, $D$ by six. The desired equation is
$$
\boxed{
\begin{aligned}
 \mathcal R_\mu H &\equiv A_*,
 &\mathcal R_\mu&=X^2+\tfrac L2 DX+\mu D
                =YX+\mu D=XY-\tfrac\rho2 D,\\
 A_*&= A+\frac{(4M-L^2)XB-(2\mu+1)LB}{4(\mu+1)},
 &\deg H&=d+6 .
\end{aligned}}                                                       \tag{1}
$$
This is equivalent to a certificate with the stated source. The derivatives on the right act on the whole density, including the Jacobian of the chosen coordinates. No assumption about pole support or vanishing of relative residues is made.

For a lift $V$ with density operator $\nabla_V$ and a tangent field $S$,
$$
 \nabla_V(\operatorname{div}S)
       =\operatorname{div}\big([V,S]+(\operatorname{div}V)S\big).
$$
The field on the right is tangent when $V$ projects to the two-dimensional base. Thus the operators descend, and changing the lifts leaves them unchanged on the quotient. The commutators include $[X,D]=0$, $[X,Y]=D/2$. An important weight identity on $\mathcal B_a$ is
$$
             E=MD+\tfrac L2 X,\qquad E f\equiv \frac{a-4}{6} f.       \tag{2}
$$
Indeed $MR+(L/2)U$ differs from the spatial Euler field divided by six by a tangent field. Its density operator is $E+3/2$.

## Reconstructing strict fields

The strict projection in the cited lemma and projection under $T\mapsto\zeta T$ give the form
$$
      U_z=T^j(V+T^3 W),\qquad U_T=T^{j+1} e .
$$
An additional $T^3$ term in $e$ allowed by the cutoff vanishes by the highest power in $U(F)$. Put $Z_1=V,\ Z_2=V-LW/2$, $a_i=Z_i(L)$ and $c=(a_1-a_2)/L$. Expanding $U(F)$ and the divergence gives exactly
$$
\begin{aligned}
 Z_1(M)&=A,& Z_2(P)&=A-LB/2,& e&=-W(L)/6,\\
 \operatorname{div} Z_1&=\rho c,&
 \operatorname{div} Z_2&=(\rho-1)c .
\end{aligned}                                                        \tag{3}
$$
Here the first display uses subscripts on the total certificate field, separate from the spatial lift $U$. Conversely $W=2(Z_1-Z_2)/L$ and the displayed identities imply $\operatorname{div}W=0$ and recover the strict field.

Modulo tangent divergences (3) becomes
$$
       X a_1+D A\equiv \rho c,\qquad
       Y a_2+D(A-LB/2)\equiv(\rho-1)c .
$$
Subtract to obtain $2Xc\equiv D(a_2-B)$. By (2),
$$
 h=\frac{L(a_2-B)+4Mc}{2\mu}
       \quad\Longrightarrow\quad
       X h\equiv a_2-B,\quad D h\equiv 2c .
$$
Here $a_2$ has degree $d-3$ and $c$ has degree $d-6$. In particular
$$
                       \mathcal R_\mu h\equiv -D A-X B .              \tag{4}
$$

Conversely, given (4), set $a_1=Yh+B$, $a_2=Xh+B$, so $c=Dh/2$. Choose a tangent field $S$ with $\operatorname{div}S=\mathcal R_\mu h+D A+X B$. Then use
$$
  Z_1=a_1U+A R-S,\qquad
  Z_2=a_2(U+LR/2)+(A-LB/2)R-S.
$$
The same correction works in both equations. Thus (4) suffices with actual rational fields.

To incorporate the mixed term use
$$
            D A_*\equiv D A+X B-\frac{\mathcal R_\mu(LB)}{2(\mu+1)} .
$$
In fact (2) gives $L X^2 B\equiv2(\mu-1)XB-2M D X B$. Substituting proves the identity. Consequently (4) is equivalent to
$$
      \mathcal R_\mu\big(-h-LB/(2(\mu+1))\big)\equiv D A_* .          \tag{5}
$$
A solution of (1) supplies one of (5) by $D$. All tangent corrections can be tracked by the bracket formula and (2). We next invert this step.

## The raising identity

Write $p=4M$, $q=4M-L^2$ and
$$
  \partial_p=D/4+X/(2L),\qquad \partial_q=-X/(2L),\qquad
  e_0=\partial_p+\partial_q=D/4 .
$$
The coefficients here multiply on the **left**. These derivatives commute and have the indicated commutators with $p,q$. Then
$$
 \begin{aligned}
 -\tfrac14\mathcal R_\mu&=(p-q)\partial_p\partial_q
                         -\mu\partial_p+(1/2-\mu)\partial_q,\\
 J&=p^2\partial_p+q^2\partial_q+(1/2-\mu)p+\mu q,\qquad
 K=J+p+q .
 \end{aligned}
$$
In particular the first row for $j=0$ is the [moving-weight equation](cyclic-prym-darboux.md#a-scalar-construction-rule) acting on a potential. Here (1) is an inhomogeneous equation in the entire spatial field modulo tangent divergences.

The commutators are $[E,e_0]=-e_0$, $[E,J]=J$, $[e_0,J]=2E+1/2$. For $K$ the last constant is $5/2$. These give the two $\mathfrak{sl}_2$ actions, with opposite signs on one of the root vectors. The following identities follow by multiplication using the commutators with $p,q$,
$$
 \mathcal R_\mu J=K\mathcal R_\mu,\qquad
 K D=-\mathcal R_\mu\circ L^2+4(E+1/2)(E+1).                        \tag{6}
$$
Composition with $L^2$ means first multiply by $L^2$.

Let $f$ have weight $t=(\deg f-4)/6$. If $\mathcal R_\mu b\equiv D f$, then
$$
              \mathcal R_\mu\frac{J b+L^2 f}{4(t+1/2)(t+1)}
                      \equiv f                                         \tag{7}
$$
whenever $t\notin\{-1/2,-1\}$. This completes the proof of (1) from (5). More generally, at all weights $\mu+\mathbb Z$ we have an equivalence for every $r\ge0$,
$$
         f\in\operatorname{im}\mathcal R_\mu
                \quad\Longleftrightarrow\quad
         D^r f\in\operatorname{im}\mathcal R_\mu .
$$
One direction uses commutation with $D$ and the other repeats (7). All images here are on the graded quotient.

## Three ways to produce a relation

It suffices that $A_*$ be a sum of elements in the same degree, each killed in the quotient by a positive power of **one** of $D,X,Y$. Different summands can use different operators.

For $D$ apply (7) repeatedly. If $X^n f\equiv0$, write $f\equiv\sum_{i<n}L^i f_i$ with $X f_i\equiv0$. Subtract $L^{n-1}X^{n-1}f/(n-1)!$ and continue by induction. Then
$$
    \mathcal R_\mu(L^i f_i)
         \equiv i(i-1)L^{i-2} f_i+(\mu+i/2)L^i D f_i .
$$
Apply powers of $D$ and repeat downwards in $i$ to put $D^{\lfloor i/2\rfloor+1}(L^i f_i)$ in the image. For $Y$ use $\mathcal R_\mu=Y^2-(L/2)DY-(1/2-\mu)D$, giving the nonzero coefficient $-(1/2-\mu+i/2)$. The argument also works at the higher degrees below.

## Higher poles and a finite detection test

Let $r\ge1$ and $f$ be a **spatial polynomial** of degree $6r-j$ such that $T^j f$ is a numerator in the protected sector, meaning $f$ has weight three modulo six under $(2,0,3,3,1)$ on $z$. Suppose
$$
     T^j f\notin \operatorname{Jac}(F),\qquad
     f\in\operatorname{im}\mathcal R_\mu\quad\text{in }\mathcal B_{6r-j}.
                                                                        \tag{8}
$$
Then a protected certificate exists.

Indeed, use the numerator at pole order $r+1$. With the ambient volume, the divergence of the spatial field $T^j f R/F^r$ identifies the class of $rT^j f/F^{r+1}$ with that of $T^j D f/F^r$. This is also the projective identity by contraction with the total Euler field, since the primitive is homogeneous of weight zero as a form. The identity holds on the open where the additional spatial denominators are units. Continue to the double pole $T^j D^{r-1} f$, up to a nonzero constant. It is legal generically on $F=0$. By commutation the new spatial coefficient belongs to the image of $\mathcal R_\mu$. The reconstruction for $B=0$ still applies to a rational spatial source. A strict field gives an exact form by taking its divergence after division by $F$. Thus the original residue restricts to zero in field cohomology.

By the Griffiths Jacobian description the original class is nonzero in the indicated graded piece. For $r=3$ this already detects a nonzero $(1,3)$ projection. More generally the [absolute irreducibility over finite extensions](cyclic-prym-global.md) suffices even for $r=2$. To spell out the implication, a nonzero projected class supported on a divisor belongs to the projection of the sum of Gysin images from resolutions of its components. This uses the usual purity and localization argument as in the [fixed-member proof](cyclic-prym-fixed.md). The maps can be taken over a number field, spreading and specializing as in the [single-support proof](cyclic-prym-single.md#the-projected-rank). Nonzero projected image in Betti cohomology gives nonzero projected image in étale cohomology by comparison. It therefore fills the sign, by irreducibility. The projected images are supported on the union of the translates, hence support a nonzero protected $(3,1)$ direction. The fixed-member criterion now applies. This use of the comparison argument concerns the projected Gysin images, with no algebraicity assumption on individual cohomology vectors.

Here is the size of the test in (8). Use $S=\mathbb C[u,v,x,y,w]$ and $J_G$ for the ideal in $S$ of the five partials of $G$. In the $T$-exponent $j$ modulo three, remove $T^j$ and use the basis $1,Z$ with $Z=T^3$. In the Jacobian quotient $Z^2=-LZ/2$ on this summand by $F_T$. The remaining module relations are
$$
                       (M_i,L_i),\qquad (0,P_i)
$$
for each spatial partial. Projection to the first component gives a quotient $S/J_M$ with kernel $(S/J_P)(-3)$. In fact a syzygy among the $M_i$ is Koszul since $M$ is smooth, and $M_i L_j-M_j L_i=P_i L_j-P_j L_i$. Both $M$ and $P$ are smooth by reduction at five. Consequently, to test nonmembership in (8) first try $f\notin J_M$. If $f=\sum g_i M_i$, test $\sum g_i L_i\notin J_P$.

The cokernel of the spatial numerators in this module is $(S/(J_L+J_M))(-3)$, by killing the first component. Modulo $J_L$, all partials of the mixed part of $M$ vanish. Thus this is a rank calculation with just the fifth powers and $J_L$. The total dimensions follow by counting box monomials in the two graded quotients using their regular sequences. Equivalently use flat deformation to the diagonal at fixed group character. The replay verifies the ideal membership and the ranks over $\mathbb Q$. Each pair in the table gives spatial rank out of the full dimension.

| $r$ | $j=0$ | $j=1$ |
|---|---:|---:|
| 1 | 37 of 41 | 25 of 26 |
| 2 | 119 of 119 | 118 of 119 |
| 3 | 26 of 26 | 41 of 41 |

In particular (8) at $r=3$ leaves a choice of representative for **any** direction in the last row. The table alone says nothing about the second condition in (8).

## Split examples with a nonzero first derivative

Take the [smooth comparison](cyclic-prym-scalar.md#a-nonzero-source-requiring-the-scalar-term)
$$
     L=u^3,\qquad N=v^6+x^6+y^6+w^6,\qquad M=L^2+N .
$$
Use $A=0$ and $B=uvw$ for $j=0$, $B=vx$ for $j=1$. Both $T^3uvw$ and $T^4vx$ survive in the Jacobian quotient. Their binary factors in $u,T$ have degree below five and their other factors survive the four fifth powers.

Here take $R=E_{v,x,y,w}/(6N)$ using the Euler field on the indicated variables, $U=\partial_u/(3u^2)-2LR$. Then $D B=0,\ X B=(2\mu-1)B/L$, so
$$
      A_*=\frac{B}{\mu+1}\left((2\mu-1)\frac M L-\mu L\right),
 \qquad D A_*=\frac{2\mu-1}{\mu+1}\frac B L,\qquad D^2 A_*=0 .
$$
The first derivative stays nonzero in the quotient. Over the algebraic closure of the field of $L,M$, the relative volume with numerator $B/L$ is proportional by a nonzero base constant to $(vw)$ or $(vx)$ times the four-variable volume divided by $dN$ on $N=M-L^2$. It has simple pole at infinity with nonzero holomorphic two-form residue, as in the scalar comparison. Thus it cannot be relatively exact. Tangent divergences would give relative exacts by contraction of that volume.

An explicit solution from the resulting two powers of $M$ is
$$
 H=\left(\frac{ML}{2\mu(\mu+1)}
           -\frac{L^3}{2(\mu+1)(2\mu+1)}\right)B .
$$
Indeed (1) holds directly. Reconstruction gives $a_1=a_2=0$ and the strict field $T^{j+3} B R$. These examples use a splitting absent on the protected member.

## Replay and next construction

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_ladder.py"
~~~

Use Python 3.10 or later with SymPy. This checks the operator identities, the split fields and the table. The cohomological and propagation arguments are for review.

Look for (8) directly, or decompose a surviving numerator into a sum of the three kinds above, allowing rational terms. For example $Xf\equiv0$ asks for a divergence-free rational spatial field preserving $M$ and taking $L$ to $f$. Indeed subtract a tangent field from $fU$. The analogous statements for $Y,D$ use the other two lifts. Even one relation with a nonzero detection test suffices.
