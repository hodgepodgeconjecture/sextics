# Comparing the cubics at two shared values

**Example for review.** The [elliptic primitive](cyclic-prym-wave-osculation.md#an-elliptic-primitive) also gives a relation directly on the [second pencil](cyclic-prym-wave-seven.md). This version explains a difference between two choices of the second cubic. Here the two elliptic coordinates move independently, yet the output disappears under the seven-dimensional projection. In the osculating construction the output survives the projection. The [replay](cyclic_prym_wave_split.py) uses the [coefficient calculation](cyclic-prym-wave-coefficients.md). Prepared with OpenAI Codex assistance.

## A split difference

Use two spatial variables and a fixed cubic $S$. Let a varying cubic $Q=p+lZ+mZ^2+n_3 Z^3$ satisfy
$$
    Q-S=Z[F+N(Z-u)^2],\qquad F=-Nv^2,\qquad c_\pm=u\pm v .
$$
The constant coefficient $p$ is fixed. Write $W=(\operatorname{disc}Q)^{-1/6}$ with subscripts denoting coefficient derivatives. For $c=c_\pm$ use the two points from the elliptic primitive, for $Q$ at $c$ and $S$ at $c$, using $q=Q(c)=S(c)$ in place of the shared value. Assume the denominators are nonzero and put $Y_S^6=\operatorname{disc}S$. The same computation gives the exact two-form
$$
 \begin{aligned}
 K(c)&=d\left(\Psi/Y_S-\frac{W Q'(c)}{3q}\,dc\right)\\
   &=\left[W_p(dl+c\,dm+c^2 dn_3)+W_l(dm+c\,dn_3)+W_m dn_3\right]\wedge dc .
 \end{aligned}
$$
Indeed translate $Q$ by $c$ and use the coefficient identity in (6) of the primitive calculation modulo $dc$, where $dq=0$. In the translated coefficients the first three derivatives are $W_p,W_l-cW_p,W_m-2cW_l+c^2W_p$. The coefficient differentials after the constant term are $dl+2c\,dm+3c^2dn_3,dm+3c\,dn_3,dn_3$ modulo $dc$. This gives the displayed expression. Its $W_p$ term vanishes by the shared value and fixed $p$.

Using $dn_3=dN$ and $dm=-2d(Nu)$ gives
$$
        \frac{K(c_+)-K(c_-)}2
              =-dF\wedge\left[ W_l\,d(u/v)+\frac{W_m}{v}\,d\log v\right].
                                                                         \tag{1}
$$

## The specialization

Keep $x,A$ fixed in the [nonic coordinates](cyclic-prym-wave-nonic.md#the-polynomials-and-the-test) and write $w=y^2,\ h=1/t,\ \sigma^2=1-A$. Denote the cubic there divided by $w$ by $Q_0(R)$ and put
$$
 a_0=A/(1-A),\qquad P=y^2+A+kx,\qquad
 C=(k+2a_0)x,\qquad j=k+2a_0 x,\qquad d=A^2-\sigma^2 y^2 .
$$
Then
$$
 \begin{aligned}
 Q(Z)&=h^6 Z^3 Q_0(t^2/Z)=S(Z)+Z[\sigma^2 M^2-(AM-j)^2/y^2],\\
 S(Z)&=-4(Z^3+a_0 x^2Z+1+x^6),\qquad M=h^3 Z+hP+C .
 \end{aligned}
$$
The split parameters are
$$
 F=\sigma^2 j^2/d,\quad N=-d h^6/y^2,\quad
 u=(Aj/d-C-hP)/h^3,\quad v=\sigma y j/(d h^3).
$$
At $A=-3,\sigma=2,x=2,h=5,y=3$ modulo $1009$, the determinants in $h,y$ for the cube of the first elliptic coordinate of the point from $Q$, paired with $c$ itself, are $342,978$ in some order. Thus the two maps really vary independently.

With $W_0=(\operatorname{disc} Q_0)^{-1/6}$ the transformed discriminant gives $W=t^2 W_0$. For $q_j=[R^j]Q_0$ one has $W_l=t^4\partial_{q_2} W_0$ and $W_m=t^6\partial_{q_1}W_0$. Substitution in (1) gives
$$
      -\frac{2\sigma^3 j}{d}\, t^2 (3\partial_{q_1}+P\partial_{q_2})W_0
                   \,dy\wedge dt .
$$
One can multiply this by a function of $x,A$ and wedge with $dx\wedge dA$. Exactness descends by normalized trace when the expression is defined over the smaller field.

In the normalized second pencil the coefficient direction is proportional to $P_1=(R+3)Rv^2$, now with the symbols of [the polynomial quotient](cyclic-prym-wave-coefficients.md#a-polynomial-quotient). Indeed the rescalings use $R_{\rm norm}=P R$ and $v_{\rm norm}=t/(f/4)^{1/6}$. For the normalized $Q,a,b,c,E$ there, direct expansion gives
$$
 4(b^2-c)P_1=-6 Q_R-3(2R Q_R-3Q)-(2vQ_v-3Q)
                       -4bv(EQ-3Q)-6a(R+3)R^2 .
$$
The first four terms are proper exacts and the last is a nonzero multiple of one of the removed elliptic classes. This identifies the projection of the relation.
