# A right side independent of the ruling variable

**Reduction for review.** Use the [K3 switch](cyclic-prym-rulings.md) at the fixed $k=5/7$. We can put a **holomorphic** differential on either discriminant curve, multiplied by the same rational function of two base coordinates. There is no derivative in the modulus of the curve left in the source. The resulting field problem for the [protected instance](../../data/cyclic-triple-residual/instance.rec) is still open.

## The equation

Use
$$
 \begin{aligned}
  A&=1+ak^2,& E&=kCD+2ak^2(1+C)D,\\
  J&=k(CD+D^3)+ak^2(1+C)^2D^2,& N&=C^6+D^6,\\
  H&=A+EB+JB^2,& S&=L^2+N,\qquad M=L^2+A,\\
  Q&=(EJL)^2-4SE^3L-4J^3ML^2-27S^2M^2+18SEJML .
 \end{aligned}
$$
Make either choice of $(x,P)$ in
$$
 \begin{array}{c|l}
 x&P\\\hline
 L& L^2 Q\\
 B& B^6 H^2-4H^3-4NB^{12}+18NB^6H-27N^2B^6 .
 \end{array}
$$
Take $f=a^4(a+1/4)^5 P$. In the four independent variables $x,C,D,a$ the test is
$$
 \boxed{\displaystyle
   \sum_{i=x,C,D,a}\left(\partial_i H_i-\frac{\partial_i f}{6f}H_i\right)
          =\frac{400a^2+1739a+196}{a(4a+1)D}.}                       \tag{1}
$$
Allow arbitrary rational poles over $\mathbb C$. Either test is equivalent to existence of a protected certificate. The two choices have different finite covers, with equivalent field exactness by the switch. In the older coordinates $r,c,d,a$ of the [26-label equation](cyclic-prym-dual.md#moving-the-coordinate-with-the-graphs), one can keep that $g_-$ as the twist and replace $D$ on the right of (1) by $d$. Indeed $B=1/r,\ C=c/r,\ D=d/r$ and
$$
      \frac{dB\wedge dC\wedge dD}{D z_B}
                  =-\frac{dr\wedge dc\wedge dd}{d z_{\rm old}} .
$$

## A 19-dimensional family

Use the box labels of the negative character. As in the [six-sheet table](cyclic-prym-six.md#first-take-the-trace), write $w^3 N_{\rm box}=h(r,c,d)s^i T^j$ and set $b=\deg h$, $h_0=h(1,C,D)$. Denote the discriminant form by $\sigma=dx/z_x$, $z_x^6=P$, and take $\chi^6=a^4(a+1/4)^5$. The following coefficient velocities all give tests
$$
                  \dot\sigma\wedge\frac{dC\wedge dD\wedge da}{\chi},
   \qquad \dot\sigma=-\frac{\dot P}{6P}\sigma,                         \tag{2}
$$
where $\dot P$ varies the four coefficients $(A,E,J,N)$ at fixed $x$.

| $(i,j,b)$ | $h_0$ in order | $(\dot A,\dot E,\dot J,\dot N)$ |
|---|---|---|
| $(2,1,4)$ | $1,C,D$ | $(0,h_0,0,0)$ |
| $(2,1,3)$ | $C,D,C^2,CD,D^2,C^3,C^2D,CD^2,D^3$ | $(0,0,h_0,0)$ |
| $(3,1,5)$ | $CD^4,C^2D^3,C^3D^2,C^4D$ | $(0,0,0,h_0)$ |
| $(1,4,1)$ | $1,C,D$ | $2ak h_0 (0,1,(1+C)D,0)$ |

For $x=B$ the common volume factor is $-1/B$. The $p,n$ derivatives of the log discriminant each gain $B^6$, becoming respectively the $H,N$ derivatives. Thus the first three rows follow from $B^{5-b}h_0$. The last row has the additional factor
$$
                 2a\ell=2ak(1+(1+C)DB)/B^3 .
$$
This proves the table up to one common sign. For $x=L$ use the differentiated ruling switch. The labels are independent by the [fixed-member theorem](cyclic-prym-fixed.md). Hence exactness for any nonzero constant combination of these 19 rows counted with their different monomials suffices, and conversely a protected certificate gives all those relations.

## Trading coefficient motion for a scalar

Put $e=(A,E,J,N)^t$ and form the matrix
$$
            M_0=(e_C,\ e_D,\ e_a,\ W),\qquad W=(6A,5E,4J,6N)^t .
$$
For a velocity column $Y$ from the table, solve
$$
               Y=M_0 (v_C,v_D,v_a,t)^t.                            \tag{3}
$$
The determinant is nonzero and affine linear in $a$, as checked in the replay. The last column comes from scaling $B$ with weight one and $L$ with weight three. In fact the full discriminants have weights 18 and 30 in that order, so in both cases $\sigma$ has weight $-2$.

Consequently (2) is equal modulo absolute exact forms to
$$
 R\,\sigma\wedge\frac{dC\wedge dD\wedge da}{\chi},\quad
 R=-2t-\partial_C v_C-\partial_D v_D-\partial_a v_a
                      +v_a\left(\frac2{3a}+\frac5{6(a+1/4)}\right).  \tag{4}
$$
For the last column, scaling only the coefficients acts on $\sigma$ as $-2\sigma$ minus the Lie derivative along the scaling of $x$. That Lie derivative is relatively exact and its multiplier $t$ is independent of $x$. For the other three columns integrate by parts in $C,D,a$ at fixed $x$, retaining the derivative of $1/\chi$. This gives (4), with rational primitives for each discarded term.

The useful solution of (3) is
$$
     (v_C,v_D,v_a,t)=
        \left(-\frac CD,-1,-\frac{6A}{k^2D},\frac1D\right).         \tag{5}
$$
Indeed this gives $Y$ in the table span. The following are its coefficients, in table order within each row.
$$
 \begin{aligned}
 &(-12,\ 3k-12,\ 0),\\
 &(2k,\ -6,\ 0,\ -12,\ k,\ 0,\ -6,\ 0,\ 0),\\
 &(0,\ 0,\ 0,\ 0),\\
 &(-2k,\ -3k,\ 0).
 \end{aligned}
$$
It is a combination of nine nonzero terms. Substituting (5) into (4) gives
$$
     D R=5-\frac{4A}{a k^2}-\frac{5A}{k^2(a+1/4)}
          =-\frac{400a^2+1739a+196}{25a(4a+1)} .
$$
Dropping the nonzero constant and projecting a primitive to the character of $1/(\chi z_x)$ proves (1).

### A factorization on the original sextic

Write $N_9$ for precisely the above combination in the original coordinates $(u,v,T,x,y,w)$ and $L_*=u^3+y(uw+vx)$. Direct expansion gives
$$
        \frac{yN_9}{T}=uF_u-TF_T+6(T^3-L_*)(T^3+L_*) .
$$
In particular, modulo exact projective forms away from the poles, its double-pole density has the representative
$$
       \frac{T}{y}\left(\frac{6(T^6-L_*^2)}{F^2}-\frac1F\right)\Omega .
$$
Indeed the degree-one field $(T/y)(u\partial_u-T\partial_T)$ has divergence $-T/y$. Apply the [homogeneous divergence identity](../../docs/01-certificates.md#the-key-equation). The representative retains both poles in $F$ and does not supply a primitive. The same combination can be tested with the [two-modulus operators](cyclic-prym-leaves.md#an-equation-allowing-both-moduli-to-move).

### The cancellation is unique in the table

Here is a finite rank certificate for the simplification. Put $m=\det M_0$, and take $a_0=-m(0)/m_a$ as a rational function of $C,D$. After clearing $m^2$, the coefficient of the possible double pole of (4) at $a_0$ is
$$
       \left.(m_C,m_D,m_a,0)\operatorname{adj}(M_0)Y\right|_{a=a_0}.   \tag{6}
$$
Indeed all the other terms vanish on multiplying by $m^2$ and evaluating, since $a_0$ is generically finite and different from $0,-1/4$. At the eighteen samples
$$
             C=i,\qquad D=i^3+13i^2+977,\qquad 1\le i\le18,
$$
the 18 by 19 matrix of (6) has rank 18 modulo 1009, with all divisions defined. Thus the kernel over $\mathbb C$ of constant combinations killing (6) identically has dimension at most one. Formula (5) realizes this kernel and removes the entire extra pole. This calculation concerns the particular expression (4), without any bound on other possible primitives.

## Exact residue on the split fiber

On the $L$ ruling the remaining coordinate pole $D=0$ has a split degeneration
$$
    Q|_{D=0}=-27(L^2+C^6)^2(L^2+1+ak^2)^2.
$$
Over this divisor the sixth-root equation splits into two cubic equations. The residue of the form with coefficient $R$ in (4) is exact on each. Indeed in coordinates $L,C,a$ use the vector field
$$
                U=3L\partial_L+C\partial_C+\frac{6A}{k^2}\partial_a .
$$
It scales $S|_{D=0}$ and $M$ with weight six. Thus on either branch $U(z_L)=5z_L$, while the ordinary divergence of $U$ is ten. For $\beta=dL\wedge dC\wedge da/(\chi z_L)$ one gets
$$
             d(\iota_U\beta)=\left(5-\frac{6A}{k^2}
                           \frac{\chi'}{\chi}\right)\beta ,
$$
which is the residue up to order of the wedge factors.

On the full fourfold, applying the same calculation with $U/D$ to the volume with coefficient $1/(\chi z_L)$ gives the coefficient
$$
             R-\frac{U(Q)-24Q}{6D Q}.
$$
The correction has a numerator divisible by $D^2$, since $E,J$ vanish at $D=0$ and $N-C^6=D^6$. This removes the explicit coordinate pole while leaving a moving discriminant pole. A further exact identity is
$$
        R\,\frac{da}{\chi}
          =\frac1D\left(d_a\left(\frac{6A}{k^2\chi}\right)
                                -\frac{da}{\chi}\right).
$$
It does not integrate (1) by itself because $\sigma$ depends on $a$. In particular the remaining elliptic differential must be retained.

## Replay

Use the ruling checks and then the [scaling replay](cyclic_prym_scaling.py) from the repository root with Python 3.10 or later and SymPy.

~~~sh
d=research/cyclic-triple-residual
for t in dual k3 rulings scaling; do
    python3 -B "$d/cyclic_prym_$t.py" || exit 1
done
~~~

The program checks the label list, scaling weights, solution (5), rational simplification, rank and degeneration. The equivalence uses the previous mathematical arguments for review. Prepared with OpenAI Codex assistance. No Lean proof is asserted.
