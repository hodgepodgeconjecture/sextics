# Prescribing the six residues of a moving pair

**Local construction for review over the protected coefficient.** In the [tangent pair criterion](cyclic-prym-wave-tangent-pair.md) take a specific point of degree at most two. One branch contributes at each tangent above the six target slopes. We construct a closed two-form on the pair with **exactly** the local values for $C_3=1,C_1=0$. It is regular there over the generic $z,a$. It has logarithmic poles elsewhere, so this does **not** prove the compact criterion. The calculation specifies what to preserve when searching for a holomorphic two-form. Prepared with OpenAI Codex assistance.

## A point and a differential

Use $\mathbb C$, with $z,a,\lambda$ independent and all notation as in [equations (1)–(4)](cyclic-prym-wave-tangent-pair.md#tangent-coordinates). Write
$$
 g=a_3,\qquad h=a_2,\qquad H_\circ=H(1),\qquad
 H_a=\left(\partial_a-\frac{(\partial_a B)\lambda^2}{2p}
                      \partial_\lambda\right)H_\circ .
$$
The operator holds $s,z$ fixed. Take
$$
 P=-h/g,\quad
 \left(g-\frac{a_{-3}}{P^3}\right)(E^2-P)
       +\left(h-\frac{a_{-2}}{P^2}\right)E
       +a_1-\frac{a_{-1}}{P}=0.                                      \tag{1}
$$
Use both roots of (1) with their traces, also if the quadratic splits. Set
$$
   L_0=-\frac{p(4-H_\circ^2)}{12s^2 h^2 H_a},\qquad
   y=\frac{g^2\delta L_0}{b_0},\qquad
          \sigma=\frac{dy}{1-y^6}\wedge\frac{dz}{z}.                   \tag{2}
$$
At $t_1,t_2$ take $\sigma,-\sigma$, respectively. In (2), $\delta b_0\sigma$ is defined over the unordered pair field. Indeed $y^6$ and $dy/y$ are in that field and $\delta b_0 y=g^2\delta^2 L_0$. Thus the twelve choices of order and sheet give identical terms in the sum for the pair, which we average as in [the test](cyclic-prym-wave-tangent-pair.md#the-test). The change $\beta$ fixes (1) and (2) in the coordinates $\lambda,z,a$ with $z$ negated, including $dz/z$. We average over this change too.

## Local calculation

Work over the algebraic closure of $\mathbb C(z,a)$, retaining the absolute differentials. The six slopes $s=\xi$, $\xi^6=-1$, give twelve distinct values of $\lambda$. At each of them $g$ has a simple zero and $p,h,H_a,4-H_\circ^2$ are units. A witness is $z=211,a=1$ modulo $1009$, where all twelve points split. The [replay](cyclic_prym_wave_tangent_pair.py) checks their simplicity and these units. This proves the generic assertions since the leading coefficient, discriminant and corresponding resultants after clearing unit denominators specialize to nonzero elements. All $a_i$ are regular there.

Equation (1) has one finite root and a second with $E\sim-h/g$. Indeed at $g=0$ the finite equation has linear coefficient $h$, and for $e=gE$ the equation multiplied by $g$ reduces to $e(e+h)=0$. Thus it is generically separable and the local branches are unramified. We can use $g,z,a$ as parameters. The following orders are normalized by $\operatorname{ord}(g)=1$, with $dg$ placed first in the residue.

* For finite $E$, the two $t_i$ are asymptotic to the two choices of $\sqrt{h/g}$ by $g t^2=gEt+h$. Then $H\sim h^2/g$, $b_0$ has order $-1/3$, and $y$ has order $11/6$. The coefficients of $\sigma$ have order at least $5/6$. Those of $\eta_e$ have order at least $-1/3$ by [formula (2)](cyclic-prym-wave-tangent-pair.md#tangent-coordinates). Multiplication by $x_i$ loses at most $1/2$, so both $x_i\eta_e\wedge\sigma$ are regular and have zero residue, also on the ramified cover.
* For the large $E$ choose the order with $t_1\sim-h/g$ and $t_2\to 1$. This follows by sum and product, since $P/E\to 1$. Hence $\delta\sim-h/g$, $H$ restricts to $H_\circ$, $b_0$ is a unit, and $y/g$ restricts to $-h L_0/b_0$. All these expansions take place on unramified branches.

In particular (1) is admissible generically on every component, and the weights are regular above all twelve places. At the large root, using $x_1-x_2=\delta/p$ and $dH\wedge dg\wedge dz=H_a\,dg\wedge dz\wedge da$ on the divisor in the coefficient sense, we obtain
$$
 \begin{aligned}
 \operatorname{Res}_{g=0}\big((x_1-x_2)\eta_e\wedge\sigma\big)
     &=\frac{2Z}{3\theta}\frac{h^2 L_0 H_a}{p z(4-H_\circ^2)}\,
                                                        dz\wedge da,\\
 -\frac{Z^2\theta}{6}\operatorname{Res}_{g=0}
              \big((x_1-x_2)\eta_e\wedge\sigma\big)
     &=\frac{1}{108\xi^2}\,dz\wedge da .
 \end{aligned}                                                        \tag{3}
$$
In the first line all factors on the right are restricted to the divisor. The derivative here is at fixed $g,z$, which on $g=0$ is the derivative at fixed $s=\xi,z$. Every place with $x=\infty,u/x\to\xi$ is included, since then $\lambda$ is finite and $s\to\xi$. Counting both tangents gives
$$
                         m_\xi=\frac{1}{54\xi^2}
$$
in the local recipe of [the slope calculation](cyclic-prym-wave-slopes.md#the-construction-problem). This is the contribution above each of the six slopes, independently of what happens elsewhere. It uses the mixed part of the weight. In fact at the contributing places its restriction to the divisor vanishes.

One may replace $L_0$ by $L_0+gF$ for any $F\in\mathbb C(\lambda,z,a)$ regular at these places, keeping (3) unchanged. Multiplication of $L_0$ by $s^{-2}$ instead prescribes $C_3=0,C_1=1$ there.

## What is missing

Every component of the finite cover has a place over $g=0$ as above, and $y$ has positive order there while it is nonzero in the field. Thus $y$ is nonconstant on each proper geometric generic curve. It attains the sixth roots of unity. There are genuine logarithmic poles of (2) there because the logarithmic residues are nonzero multiples of $dz/z$ even with ramification. More precisely
$$
                \sigma=\frac16\sum_{\nu^6=1}\nu^{-1}
                              d\log(1+\nu y)\wedge d\log z .
$$
As in the [weight calculation](cyclic-prym-wave-trace.md#propagation-and-weights), such classes after Gysin have weight six and cannot alone give a nonzero weight-four contribution. Additional poles prevent inferring the full shape of the slope trace from (3). There is no assertion here of a nonzero class modulo the adjoints from (2). The open step is to obtain a holomorphic weight, allowing changes of (1), with nonzero traced residues.

## Verification

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_tangent_pair.py"
~~~

Use Python 3.10 or later with SymPy and python-flint 0.9. This checks the coordinate identities, pair equation, degree-seven discriminant witness, an ordinary pair, both leading equations and the twelve simple local calculations. The compact comparison and the necessity argument in the [pair criterion](cyclic-prym-wave-tangent-pair.md) require mathematical review.
