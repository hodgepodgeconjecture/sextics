# A scalar equation allowing arbitrary relative residues

**Reduction for review.** The [two-moduli equation (6)](cyclic-prym-leaves.md#an-equation-allowing-both-moduli-to-move) characterizes a primitive with zero relative residues. There is an explicit additional scalar summand which makes the test equivalent to field exactness with **arbitrary** poles. Its data involve one squarefree polynomial over the spatial field and a linear first-order condition in its quotient ring. No sixth roots or splitting field are required for the test. The problem of choosing the data to represent a nonzero label combination remains open. The [vertical theorem](cyclic-prym-vertical.md) rules out zero-residue solutions of the label equations.

## The equation

Use the same 26 negative labels $S$ and the same right-hand side space
$$
 \mathscr I=T_0 K+P_{bm}^*K+P_b^*K+P_m^*K,\qquad K=\mathbb C(r,c,d).
$$
Write $\Omega=db\wedge dm\wedge dn$ and use $\partial_i$ in $b,m,n$ order, holding $p$ fixed. Recall
$$
 f=(p-b)^5(p-m)^4D(p),\qquad D(p)=p^2-4p^3-4n+18np-27n^2,
 \qquad y^6=f,\qquad \phi=dp/y .
$$
Let $H\in K[p]$ be monic, squarefree and coprime to $f$. Take $k=(k_b,k_m,k_n)\in K^3$ with $\sum_i\partial_i k_i=0$. Choose three numerators $R_i$ of degree less than $\deg H$, and determine $A$ of degree less than $\deg H$ by
$$
 H'A+\sum_i R_i\partial_i H\equiv0\pmod H .
$$
Primes mean $p$-derivatives. The choice $H=1$ means $R_i=A=0$. Define
$$
 L_i=R_i/H-pk_i,\qquad M=A/H,\qquad
 E=\sum_i\partial_i L_i+M'
   -\frac{\sum_i L_i\partial_i f+Mf'}{6f}.
$$
The only further condition on the data is
$$
 \boxed{\quad E\text{ is regular at }H .\quad}                         \tag{1}
$$
The congruence for $A$ already cancels double poles, so the condition is linear of order at most one in the $R_i$ for fixed $H$.

Now take the unique polynomial $Q=ap^2+ep+g$ satisfying
$$
 D'Q\equiv -L_n\partial_n D-M D'\pmod D
$$
and put
$$
 \mu=\frac56 b+\frac23 m+\frac1{24},\qquad
 h_i=L_i(i)-M(i)-Q(i)\quad(i=b,m),\qquad h_n=0 .
$$
For these data define
$$
 \mathcal R(H,R,k)=-\frac56 k_b-\frac23 k_m-e-a\mu-\partial_b h_b-\partial_m h_m .
$$
Then $S\Omega\wedge\phi$ is exact in the function field if and only if
$$
 \boxed{\quad S\in\mathscr I+\mathcal R(H,R,k)
             \quad\text{for some data satisfying (1)}.\quad}        \tag{2}
$$
The term $-pk_i$ permits poles at infinity. Taking $H=1$ and $k=0$ recovers the previous sufficient equation. One can gather the poles of several summands into a single squarefree $H$.

## Producing the primitive

For the five roots $c=b,m,\rho_1,\rho_2,\rho_3$ of $f$, where the $\rho_j$ are the roots of $D$, let $a_c=5/6,2/3,1/6,1/6,1/6$ respectively. Thus $\sum a_c=2$ and $\sum a_c c=\mu$. Since $E$ is regular at $H$, its finite poles are simple and confined to these five roots. The coefficient of $1/(p-c)$ is
$$
 a_c\left(\sum_i L_i(c)\partial_i c-M(c)\right).
$$
For $c=\rho_j$ this equals $a_c Q(c)$ by implicit differentiation. The constant term at infinity is $-5k_b/6-2k_m/3$ and there is no linear term, by the divergence condition. Use the polynomial identity
$$
 \sum_c\frac{a_cQ(c)}{p-c}\,\phi
    =-d_p(Q/y)-(e+a\mu)\phi ,
$$
obtained by expanding $Q(p)-Q(c)$, together with $\partial_i\phi=a_i\phi/(p-i)$ for $i=b,m$. It follows that
$$
 \mathcal R(H,R,k)\phi=
  \sum_i\partial_i\big((L_i-h_i)\phi\big)+d_p\big((M+Q)/y\big).
$$
In particular the correction has the explicit absolute primitive
$$
 \sum_i (\iota_{\partial_i}\Omega)\wedge (L_i-h_i)\phi
   -\frac{M+Q}{y}\Omega .                                            \tag{3}
$$
This proves sufficiency using the zero-residue result.

## Recovering the data from any primitive

Project a primitive to the character of $\phi$ using the deck action. Write it as
$$
         \sum_i (\iota_{\partial_i}\Omega)\wedge\omega_i+F\Omega
$$
with rational relative one-forms $\omega_i$, using the fixed lift $dp$. Then $\sum_i\partial_i\omega_i=S\phi+d_pF$ has zero residues on the generic proper curve. Every $\omega_i$ has zero residue above a branch point since the nontrivial inertia fixes each point above it individually and the character is faithful.

After finite splitting, consider any remaining finite pole over $p=t$ and choose a sheet $Y_t^6=f(t)$. The quantities
$$
                g_i(t)=Y_t\,\operatorname{res}_{(t,Y_t)}\omega_i
$$
do not depend on the chosen sheet by character equivariance. They are Galois compatible, hence belong to $K(t)$. Let $H$ be the monic squarefree polynomial of all finite $t$ where some such residue is nonzero. Interpolation gives unique $R_i$ over $K$ with $R_i(t)=H'(t)g_i(t)$. Likewise over infinity choose $y/p^2\to\kappa$, $\kappa^6=-4$, and put $k_i=\kappa\operatorname{res}_{\infty,\kappa}\omega_i\in K$. Indeed $-p\phi$ has residue $1/\kappa$ on this sheet. Thus $\omega_i-L_i\phi$ has zero residues on the proper curve.

Differentiation at fixed $p$ preserves the condition of having zero residues. Locally, a form with zero residue is a derivative of a formal Laurent series after finite extension. Differentiating this identity gives another such derivative since the extended partial commutes with relative differentiation. Equivalently, changing the lift adds a relatively exact differential. Consequently
$$
 E\phi=\sum_i\partial_i(L_i\phi)+d_p(M/y)
$$
has zero residues. At a root of $H$, the pole of $E$ is at most simple by the congruence for $A$ and $\phi$ is nonvanishing and regular, forcing (1). At infinity $E=-p\sum_i\partial_i k_i+O(1)$, forcing the divergence condition. Subtract (3) from the projected primitive. Its remaining relative one-forms have zero residues because $h_i\phi$ is holomorphic. The previous characterization now places $S-\mathcal R$ in $\mathscr I$, proving necessity.

## What a moving root contributes

One may work independently at the irreducible factors of $H$. For a root $t$ let the partials include the motion $\partial_i t=-\partial_i H(t)/H'(t)$, with the numerator differentiated before evaluation. Then $M$ has partial fraction coefficient $\sum_i g_i(t)\partial_i t$ at $t$. Condition (1) is exactly
$$
 \sum_i\partial_i g_i(t)-\frac16\sum_i g_i(t)\,\frac{\partial_i(f(t))}{f(t)}=0.       \tag{4}
$$
Indeed this is the simple pole coefficient of $E$. Over the finite field extension adjoining $t$ and $Y_t$, the two-form
$$
      \theta=\sum_i\frac{g_i(t)}{Y_t}\,\iota_{\partial_i}\Omega
$$
is therefore closed. Its class modulo field exact forms is what matters for (2). In fact, the primitive for this root begins with $\theta\wedge\tau$ for $\tau=Y_t\phi/(p-t)$, since traces sum the partial fractions. If $\theta=d\eta$, replace $\theta\wedge\tau$ by $\eta\wedge d\tau$ modulo an exact three-form. The relative one-form coefficients of $d\tau$ have zero residues because those of $\tau$ are constant on all sheets. The remaining terms of (3) already have zero relative residues. Taking traces, normalized for the auxiliary sixth root, puts this entire summand in $\mathscr I$. For infinity the same argument uses $\tau=-\kappa p\phi$ and $\theta=\sum_i(k_i/\kappa)\iota_{\partial_i}\Omega$.

Thus one can search for a correction genuinely beyond the previous equation by choosing a moving root and a closed two-form in (4) which survives field exactness. This is a necessary distinction for such a correction, with no assertion that a surviving two-form contributes to a particular label.

## A formula without interpolation

For construction one can use just one algebraic point at a time. See the [criterion for one irreducible pole](cyclic-prym-one-pole.md) for why this suffices. Use $t$ a root of $H$ and $g_i=R_i(t)/H'(t)$ as above. Write
$$
 \begin{aligned}
 P(p)&=4p^2+(36n-1)p-15n,\qquad R_0=2n(27n-1),\\
 W&=P(b)\partial_b+P(m)\partial_m+R_0\partial_n,\qquad
 X=D(b)\partial_b+D(m)\partial_m .
 \end{aligned}
$$
Set $v=\sum_i g_i\partial_i$ and
$$
 G=\frac{g_n}{R_0},\qquad
 w=\frac{v(t)-GP(t)}{D(t)},\qquad
 h_i=\frac{g_i-GP(i)-wD(i)}{i-t}\quad(i=b,m).
$$
Then the correction with zero infinity vector is the trace from $K(t)$ to $K$ of
$$
 \boxed{\quad -4G+(4t+4\mu-1)w-\partial_b h_b-\partial_m h_m .\quad}  \tag{5}
$$
Indeed the polynomial $Q$ for this root is
$$
          Q=\frac{G(P(p)-P(t))+w(D(p)-D(t))}{p-t}
$$
since each root $c$ of $D$ has $v(c)=GP(c)$. In particular $a=-4w,e=4G+(1-4t)w$. Partial fractions and linearity now give (5).

Equivalently one may choose $t,G,w,h_b,h_m$ first. Put
$$
 \begin{aligned}
 V(p)&=GW+wX+(b-p)h_b\partial_b+(m-p)h_m\partial_m,\\
 B(p)&=GP(p)+wD(p),\qquad \Xi=V(p)+B(p)\partial_p .
 \end{aligned}
$$
Then $\Xi$ is tangent to all five branch graphs over the splitting field. Require
$$
       V(t)(t)=B(t),\qquad
       \operatorname{div}V(t)=\frac{V(t)(f(t))}{6f(t)} .             \tag{6}
$$
Here $V(t)$ is the vector field obtained by substitution, with total derivatives including the motion of $t$ in both equations. The first condition says the pole is invariant under $\Xi$. The second is exactly (4) for $v=V(t)$. Under (6) the divergence with density $\Omega\wedge dp/y$ of $\Xi/(p-t)$ is the expression inside (5). This follows directly from (3) since the spatial and last components are $L_i-h_i,M+Q$ for this root. Thus in addition to testing compact residues one can try to arrange the scalar (5) directly, allowing the adjoint terms of $\mathscr I$.

## Replay

Use Python 3.10 or later with SymPy.
~~~sh
python3 -B research/cyclic-triple-residual/cyclic_prym_residues.py
~~~
The replay checks the identities for reduction and moving poles, including a quadratic moving denominator and a pole at infinity. The field argument requires mathematical review. Prepared with OpenAI Codex assistance. No protected primitive or Lean proof is supplied.
