# A second derivative test for a moving elliptic mark

**Criterion for review.** Work on the [fixed frame](cyclic-prym-frame-mark.md). A binary polynomial for the marked directions gives an exact test using global sections on the frame threefold alone. The right hand side to interpolate is its second derivative along the elliptic curve. For degree at least two, a nonzero pairing requires a singularity already on the **direction cover**, before taking the cube root. For a single rational direction there is a linear test in just the nonpositive summands of a bundle on the projective line.

This note and its [algebraic replay](cyclic_prym_mark_hessian.py) were prepared with OpenAI Codex assistance. No mark giving a nonzero pairing has been found.

## The test on a binary polynomial

Let $B$ be any smooth projective complex threefold, $\Omega$ a holomorphic three-form on $B$ and
$$
 E=\{U^3=S^3+R^3\},\qquad
 t=R/S,\qquad \eta=(S\,dR-R\,dS)/U^2.
$$
On the chart $S=1$ put $u=U/S$. Let $M$ be a line bundle on $B$ and take
$$
 s=\sum_{j=0}^N s_j S^{N-j} R^j,\qquad s_j\in H^0(B,M),\qquad N\ge1.
$$
Assume the coefficients have no common zero. Let $P\subset B\times\mathbb P^1$ and $D\subset B\times E$ be the two zero loci of $s$. Assume $s$ has distinct geometric roots over the function field, none at the branch points $t^3=-1$. Thus $P,D$ are finite flat and reduced. Resolve $D$ by $J$, using all components, and denote its maps to $B,E$ by $r,e$. Write $s(t)=s(1,t)$ and define
$$
                 H_s=(1+t^3)s''+2t^2s'.
$$

The following conditions are equivalent.

1. The pairing $\int_J \theta\wedge e^*\eta\wedge r^*\overline\Omega$ vanishes for every holomorphic two-form $\theta$ on $J$.
2. There is one binary form $A$ of degree $N-1$ with coefficients in $H^0(B,\omega_B\otimes M)$ for which the rational top form
$$
                 \frac{\Omega H_s-A(1,t)}{u s'(t)}                  \tag{1}
$$
is regular on the part of $J$ over $S\ne0$, and the same holds over $R\ne0$ after exchanging $S,R$. Use the local coordinate $S/R$ and $U/R$ there and reverse the two binary forms $s,A$.

All coefficients in (1) are pulled back to the indicated model. A valuation test on a resolution suffices. A constant root at $t=\infty$ is treated entirely in the second chart. In the frame application take the three-form from the [product calculation](cyclic-prym-frame-product.md). A failure of (1) would give a protected certificate. Conversely a successful mark of the [marked cubic criterion](cyclic-prym-frame-mark.md#the-marked-cubic-criterion) yields such a failure. Indeed, after framing, take all conjugate projective directions over the frame field, choose the resulting squarefree binary polynomial and resolve the coefficient map to its projective space, pulling back $\Omega$. Adding the three cube roots over each direction gives $D$. Any further finite cover can be removed by the trace of its holomorphic two-form. In the other direction a pairing on $J$ gives one on the original evaluation graph by the compact identity there. A birational change of $B$ does not affect either assertion.

## Why a second derivative occurs

Write $v$ for the vector field on $E$ dual to $\eta$. In local frames of $M$ and $\mathcal O_E(N)$ one has on $D$
$$
 v(s)=u^2s',\qquad v^2(s)=u H_s
$$
in the first chart, with a minus sign in the first formula in the second chart. In changing a local equation by $s\mapsto gs$ the rational cochain $v^2(s)/v(s)$ changes by $2v(g)/g$. Here $v(s)$ is nonzero on every generic component by the assumptions. These differences are pulled from $E$, since $v$ differentiates only along that factor. They give a nonzero multiple of the generator of $H^1(E,\mathcal O_E)$. In fact under multiplication by $\eta$ the cocycle is, up to sign, twice the logarithmic differential of the transitions of $\mathcal O_E(N)$. Its first Chern number is $3N\ne0$ before the factor two.

The first condition is equivalent by Serre duality to
$$
               r^*\Omega\cdot e^*[\overline\eta]=0
                     \quad\text{in }H^1(J,\omega_J).
$$
Consequently it asks whether the rational cochain $\Omega v^2(s)/v(s)$ agrees modulo regular top forms with a single rational top form on $J$. This follows also from the exact sequence of rational top forms modulo regular ones. Work componentwise if necessary.

By adjunction a local section of $\omega_D$ with numerator $a$ in the local frame of $\omega_B M\boxtimes\mathcal O_E(N)$, using $\eta$ for the elliptic canonical bundle, is represented generically by $a/v(s)$. The cochain therefore consists of sections of $\omega_D$. For the resolution $\pi$ the inclusion $\pi_*\omega_J\subset\omega_D$ follows from the duality trace, an isomorphism on the smooth dense open and injective since the source is torsion-free. Thus a global rational top form matching the cochain is a global section of $\omega_D$, even if $D$ is nonnormal.

Use $U\mapsto\omega U$ with $\omega$ a primitive cube root. The displayed cochain has character $\omega^2$ on these charts, so the matching top form may be projected to this character. One can take an equivariant resolution. In
$$
  0\longrightarrow\omega_B\boxtimes\omega_E
   \xrightarrow{\ s\ }(\omega_B M)\boxtimes\omega_E(N)
   \longrightarrow\omega_D\longrightarrow0
$$
the first term has only the characters $1,\omega$ in cohomological degree one, by the product formula. Thus the desired global section lifts. Its numerator has character $\omega$ because $\eta$ has character $\omega$. Every such degree-$N$ section on the plane cubic is $U A(S,R)$ by the equation of $E$. Subtracting it gives exactly (1), up to a harmless overall sign in the second chart. This proves the equivalence.

## A necessary singularity before taking the cube root

Suppose $N\ge2$. Assume that $\Omega/s'(t)$ extends regularly to a resolution of the direction cover $P$ over the first chart, and likewise in the reverse chart. This holds in particular for a smooth direction cover or one with rational singularities, since these are local sections of $\omega_P$ by adjunction and in the rational case the resolution pushes its canonical sheaf onto $\omega_P$.

Then (1) **always holds**. For $N\ge3$ take $A(1,t)$ to be $\Omega$ times the remainder of $2t^2s'$ modulo $1+t^3$, and homogenize to degree $N-1$. For $N=2$ take $s=a+bt+ct^2$ and use
$$
         H_s+2c+2at=4c(1+t^3)+2t s,\qquad A(1,t)=-2(c+at)\Omega .
$$
In both cases on the first chart the difference $\Omega H_s-A(1,t)$ on $D$ is a multiple of $\Omega(1+t^3)$. Thus (1) is a regular function times the pullback of $\Omega/s'$, since $(1+t^3)/u=u^2$. One may take a common resolution mapping to the chosen resolution of $P$. At $S=0$ the other chart has $U/R$ a unit, and all reversed coefficients of $A$ are multiples of $\Omega$. The same regularity follows directly there.

The hypothesis is on the actual polynomial cover in $B\times\mathbb P^1$. Replacing it by its normalization before this test can lose the obstruction.

## A test on the base line when the direction is rational

For $N=1$ assume the direction $f\colon B\to\mathbb P^1$ is nonconstant. A constant direction has zero pairing. Use $s=-aS+bR$ with $f=a/b$ and $M=f^*\mathcal O(1)$. Resolve the fibers over $\alpha^3=-1$ to simple normal crossings on $B$, pulling back all the data. Set
$$
        D_\alpha=\lfloor f^*(\alpha)/3\rfloor,\qquad
        F=f_*\omega_B,\qquad
        V_\alpha=\operatorname{im}\big(
             (f_*\omega_B(-D_\alpha))_\alpha\longrightarrow F|_\alpha
                                      \big)
$$
using the stalk in the source and the vector space fiber in the target. The torsion-free sheaf $F$ is a vector bundle. The divisor of $b$ is the fiber at infinity.

Condition (1) is precisely the existence of $A\in H^0(\mathbb P^1,F(1))$ such that in the affine trivialization of $\mathcal O(1)$
$$
                   A(\alpha)\equiv2\alpha^2\Omega(\alpha)
                                     \pmod{V_\alpha}
                \qquad(\alpha^3=-1).                                  \tag{2}
$$
Indeed the congruence downstairs is $A\equiv2\alpha^2 b\Omega$ modulo $D_\alpha$ on $B$. Over a component of multiplicity $m$ the pulled-back top form divided by $u$ has order $e(h+1)-1-em/3$, for downstairs order $h$ and ramification $e=3/\gcd(3,m)$. This gives $h\ge\lfloor m/3\rfloor$ and suffices over crossings by the [logarithmic calculation](cyclic-prym-contact.md#proof-of-2). Here $f^2-\alpha^2$ vanishes to order at least $m$. The sheaf $f_*\omega_B(-D_\alpha)$ contains $F(-\alpha)$, giving the fiber description in (2). There is no connectedness assumption on the general fibers.

For an explicit small linear test split $F$ into line bundles on $\mathbb P^1$. Use the standard affine frames in this splitting. Write subscripts $0,-1,\le-2$ for the respective summands. The section $\Omega_0$ is constant. Then (2) holds if and only if there exist $w_\alpha\in V_\alpha$ with
$$
  (w_\alpha)_{\le-2}=0,\qquad
  (w_\alpha)_{-1}\text{ independent of }\alpha,\qquad
  \sum_{\alpha^3=-1}\alpha(w_\alpha)_0=6\Omega_0.                    \tag{3}
$$
In fact the positive summands of $F$ interpolate three arbitrary values after twisting by one. On the zero summands the three prescribed values $2\alpha^2\Omega_0+(w_\alpha)_0$ must come from an affine linear function. This is exactly the sum in (3) since $\sum\alpha=\sum\alpha^2=0$ and $\sum\alpha^3=-3$. The negative summands give the first two requirements.

In particular a successful direction requires a nonzero zero-degree component of $\Omega$. It also requires, at each of the three fibers, a component of multiplicity $m\ge3$ on which $\Omega$ has order less than $\lfloor m/3\rfloor$. If any one target in (2) is zero modulo $V_\alpha$, one can use an affine linear multiple of $\Omega$ fitting the other two values. If $\Omega$ vanishes along any entire scheme fiber then it is the product of a section of $F(-1)$ and a linear form, so its zero-degree component vanishes.

## Replay

From the repository root run

~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_mark_hessian.py
~~~

The replay checks the chart and cochain identities, the interpolation and the three-value rank. The geometric statements are for review and no Lean verification is claimed.
