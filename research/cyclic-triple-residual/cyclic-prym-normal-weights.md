# Closed weights in the normal coordinates of four moving marks

**Construction for review.** Four moving elliptic points on a threefold give a test by one symmetric matrix $S$ of rational functions. The moving weights can be reconstructed by a single differentiation. Their closedness is exactly
$$
                  \boxed{\displaystyle \sum_{i,j=1}^3
                      \partial_{p_i}\partial_{p_j}S^{ij}=0 .}         \tag{1}
$$
The coordinates $p_i$ are algebraic functions. The prescribed trace is an algebraic contraction with another symmetric matrix. We give an equivalent test for the **full** [protected problem](cyclic-prym-wave.md#the-moving-term) allowing motion of just the fourth point over finite extensions and finite sums. The [four critical values](cyclic-prym-critical-marks.md) supply the initial points. There is a [compact example below](#a-compact-example-with-a-nonzero-trace) where the fourth point is essential and a scalar restriction fails.

This uses the [wedge criterion](cyclic-prym-wedge.md), the [trace of holomorphic weights](cyclic-prym-elliptic-poles.md#necessity-from-compact-support) and the [elliptic frames](cyclic-prym-frame-product.md) from the isotrivial construction credited to `benediamond`. No solution of (1) with the required contraction on the protected member is known here. Prepared with OpenAI Codex assistance.

## Coordinates and reconstruction

Work in the function field of a complex threefold. Let $\omega_1,\ldots,\omega_4$ be closed algebraic one-forms, the first three independent. In the application they are pullbacks of the same invariant differential by maps to one elliptic curve. Define
$$
                   \omega_4=\sum_i p_i\omega_i .
$$
Assume $dp_1,dp_2,dp_3$ are independent. These are affine coordinates of the normal to the threefold in the four local integrals of the forms. Write
$$
     \nu=dp_1\wedge dp_2\wedge dp_3,\qquad
     \omega_i=\sum_j B_{ij}\,dp_j\quad (i\le3).
$$
Then $B$ is invertible and symmetric by $d\omega_4=0$. Write $\partial_i=\partial_{p_i}$. For any symmetric $S$, set
$$
 \begin{aligned}
       V_i&=\sum_j\partial_j S^{ji},\qquad
       \theta_4=\iota_V\nu,\\
       \theta_i&=\sum_j S^{ji}\iota_{\partial_j}\nu-p_i\theta_4
                                                   &&(1\le i\le3).
 \end{aligned}                                                       \tag{2}
$$
Treat the entries of $V$ as vector components in $p$. With $D S$ denoting the left side of (1), direct differentiation gives
$$
   d\theta_4=(D S)\nu,\qquad d\theta_i=-p_i(D S)\nu,\qquad
   \boxed{\displaystyle \sum_{i=1}^4\omega_i\wedge\theta_i=(B:S)\nu.} \tag{3}
$$
Here $B:S=\sum_{ij}B_{ij}S^{ij}$. The last identity holds even if the weights are not closed. In the first three derivatives the $dp_i\wedge\theta_4$ terms cancel the column divergences.

Conversely let all four $\theta_i$ be closed. Expand $\theta_i+p_i\theta_4$ for $i\le3$ in the contraction basis to get a matrix $S$, temporarily without symmetry. Its column divergences are the coefficients of $\theta_4$. Its double divergence vanishes. Symmetrization preserves both the double divergence and the contraction. Thus (1)–(3) recover exactly the possible **sums** with closed weights. Individual weights can change under symmetrization.

## An equivalent test with a moving fourth point

Take the frame threefold $B_{\rm fr}$, its [specified holomorphic form](cyclic-prym-frame-product.md#a-normalized-frame) $\Omega$ for $vx$, and a finite extension $K$ of its field on which four elliptic marks $P_1,\ldots,P_4$ meet the independence conditions above. The [critical mark calculation](cyclic-prym-critical-marks.md) checks these conditions on the protected member. Fix the first three. In each summand choose a finite extension $K_a/K$, a point $Q_a$ of the fixed elliptic curve over $K_a$, and replace the fourth point by
$$
                      P_4+[m_a]Q_a,\qquad m_a\in\{1,2,3,4\}.
$$
Use a choice for which the normal coordinates are independent and compute its own $p,B,\nu$ in each summand. Then the following test is necessary and sufficient for a protected certificate.
$$
  \boxed{\displaystyle
      D_a S_a=0,\qquad
      \sum_a\operatorname{Tr}_{K_a/K}\big((B_a:S_a)\nu_a\big)=\Omega .} \tag{4}
$$
Only finite sums are needed. Ordinary traces are used. There is no pole bound or regularity requirement on the entries. One can also allow an exact top form in the last equation.

In fact (2)–(3) give sufficiency by the [field wedge test](cyclic-prym-wedge.md). Pass to a common normal extension and expand every trace as a sum of embeddings. For necessity that same result gives a sum of products of elliptic differentials and closed two-forms, equal to $\Omega$ as forms after a finite extension. Enlarge it to include $K$. For one product with point $Q$ and weight $\theta$, write the differential of $Q$ as $\sum q_i\omega_i$. For the new fourth point the normal coordinates are $p_i+m q_i$. The determinant of their differentials is a polynomial in $m$ of degree at most three with nonzero constant coefficient. Hence one of the four choices works. Subtract the product for the original fourth point from that for the new point, each with weight $\theta/m$. This gives exactly the required product, using the zero point for an unchanged mark in (4). Apply the converse to (3) separately to these products. Taking normalized trace down to $K$ proves necessity, absorbing constant degrees into $S_a$.

The fixed four points alone give a sufficient test. The moving fourth point in (4) is what proves necessity. No reduction to four prescribed poles in the original wave coordinate is asserted.

## A scalar test and two diagonal corrections

Use local primitives $\xi_i$ of $\omega_i$ only to name derivations, with $\xi_1,\xi_2,\xi_3$ as coordinates. Their dual derivations $\nabla_i$ are defined algebraically by the coframe and commute by closedness. Put
$$
    h_{ij}=\nabla_j p_i,\qquad j_h=\det h,\qquad
    \mu=\omega_1\wedge\omega_2\wedge\omega_3,\qquad
    \Omega=G\mu .
$$
Thus $h$ is the Hessian of $\xi_4$ in the first three coordinates, $B=h^{-1}$ and $\nu=j_h\mu$. For a constant diagonal matrix $C$ define
$$
 S(G,C)=\frac G{j_h}\frac{h C+C h}{2},\qquad
 L_C G=\operatorname{div}_{\xi}(h^{-1} C\nabla G).
$$
Then
$$
      (B:S(G,C))\nu=(\operatorname{tr} C)G\mu,\qquad
            (D S(G,C))\nu=(L_C G)\mu .                              \tag{5}
$$
Indeed $h/j_h$ is the cofactor matrix of $\partial\xi/\partial p$. Its columns have zero divergence in $p$, by differentiating the products of two closed $\omega_i$. Thus the column divergence of the unsymmetrized matrix $G h C/j_h$ is $C\nabla G/j_h$. Taking the second divergence and changing volume from $\nu$ to $\mu$ gives (5).

The scalar choice is $C=I/3$. It fixes the contraction, leaving $L_I G=0$ to check. Two further choices $\operatorname{diag}(1,0,-1)$ and $\operatorname{diag}(0,1,-1)$ allow other functions in the $G$ slot **without changing the contraction at all**. In (2) with these formulas a constant rescaling $\omega_i\mapsto c_i\omega_i$ rescales $\theta_i$ by $1/c_i$ for each $i$. This follows by the diagonal change $p_j\mapsto(c_4/c_j)p_j$ and holds for every diagonal $C$. In particular using normalized elliptic differentials at a test point is harmless.

For the scalar choice, the condition $L_I G=0$ is intrinsic to prescribing the scalar matrix of contractions with the first three marks. Indeed if
$$
             \omega_j\wedge(\theta_i+p_i\theta_4)=\delta_{ij}G\mu/3
                      \qquad(i,j\le3),
$$
then the matrix before symmetrization is forced to be $S(G,I/3)$. The general symmetric matrix in (4) has five free entries after contraction.

## A compact example with a nonzero trace

Take five copies $P_i=(x_i,v_i)$ of $E:v^3=1-x^3$, with invariant differential $\eta_i=dx_i/v_i^2$. On a surface $S$ in the first three and a curve $C$ in the last two impose
$$
                  x_3=2x_1 x_2,\qquad x_5=2x_4.
$$
Use the compact closures. The surface is a smooth ample divisor of multidegree $(3,3,3)$ on $E^3$. Here are details. On the three projective lines of $x$ coordinates the graph equation has degree one in each. At finite coordinates a singularity upstairs would require $v_3=0$, hence $x_1,x_2\ne0$, and also $v_1=v_2=0$, which is impossible. Over infinity the maps $x_i$ there are unramified. For example with $a=1/x_1$ the equations in the two charts of the last factor are $a x_3=2x_2$ and $a=2x_2/x_3$. At $a=0$ one can use $x_2$ near zero in the first equation and $a$ in the second. With both first coordinates infinite use $1/x_3=(1/x_1)(1/x_2)/2$. The curve is smooth since the two branch sets in the $x_4$-line are disjoint. The covers are connected by the independent branch factors in their cubic equations.

The two-form and three-form
$$
        \theta=\eta_1\wedge\eta_2/v_3^2,\qquad
        \Psi=\eta_5\wedge\theta
$$
are holomorphic and nonzero on $S$ and $S\times C$. At a generic zero of $v_3$, the projection to the first two factors has ramification index three, cancelling the denominator. Other divisors give no poles.

Take the quotient by $(v_3,v_5)\mapsto(\omega v_3,\omega^{-1}v_5)$, for a primitive cube root $\omega$. The top form $\Psi$ descends to $\Psi_0$ on a smooth projective model, by trace of holomorphic forms. Use the four marks with differentials
$$
              \eta_1,\quad\eta_2,\quad\eta_4,\quad\eta_3+\eta_5 .
$$
The fourth mark is the elliptic sum. It alone with weight $\theta$ gives $\Psi$ since $\eta_3\wedge\theta=0$ by dimension on $S$. The weight transforms by $\omega$, and the surviving elliptic factor by $\omega^{-1}$. The **ordinary trace is $3\Psi_0$**. This class remains nonzero in field cohomology by injectivity on holomorphic top forms. Thus the construction gives a nonzero compact product with genuinely moving conjugates.

The first three marks alone cannot give $\Psi$, even with closed meromorphic weights, further finite covers and exact corrections. By trace back to $S\times C$ and the [bottom weight argument](cyclic-prym-wedge.md#necessity-and-arbitrary-poles) it would suffice to use holomorphic two-forms. In detail the span of the three specified one-forms is the holomorphic part of the sum of three pullbacks of $H^1(E)$. Use this rational Hodge structure in the first slot of the cup map before taking the bottom weight and type $(3,0)$. By weak Lefschetz all one-forms on $S$ come from $E^3$. In the surface slot $\theta$ has character $(1,1,1)$ under the three rotations of the $v_i$, impossible for a product of two such one-forms. In the curve slot $\eta_4$ and $\eta_5$ are in different characters. Projection to these characters in Künneth proves the claim.

The normal coordinates are
$$
    p_1=2x_2 v_1^2/v_3^2,\quad p_2=2x_1 v_2^2/v_3^2,\quad
    p_3=2v_4^2/v_5^2.
$$
The Hessian has a two-by-two block on the surface and one entry on the curve. At $x_1=x_2=0$ take $v_1=v_2=v_3=1$. The first block has diagonal zero and off-diagonal entries 2, and the curve entry is generically nonzero since $p_3$ is nonconstant. For $G=p_3/v_3^2$, even $C=\operatorname{diag}(0,0,1)$ in (5) works. Its only vector component in the divergence is $1/v_3^2$, independent of the curve variable.

In contrast the scalar choice fails here. The first block is constant to order two and $1/v_3^2=1+(16/3)x_1^3 x_2^3+\cdots$. Thus $L_I G$ has leading term $48p_3 x_1^2x_2^2$ at the chosen surface point. The two independent variables of this calculation are on the surface. The third mark alone supplies no correction to that leading term. The example shows how the trace-preserving freedom in (5) can matter globally. There is no identification of this auxiliary surface with one on the protected member.
