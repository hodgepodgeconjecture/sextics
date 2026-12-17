# A coefficient test for a constant period on the secant surface

**Sufficient construction for review at the fixed member.** The [moving secants](cyclic-prym-wave-secants.md) give a series of two-forms on one affine surface. One can combine the 26 labels, using a different cycle for each. The goal is to keep the constant term and kill the positive multiples of three. We give an all-order formula requiring only the original secant lift, and a sufficient test using integral Taylor expansions at a **single prime**. A moving double cover below passes this test by a binomial identity.

On the protected input the [replay](cyclic_prym_wave_periods.py) finds a combination at one point modulo 13 keeping order zero and killing the selected coefficients through order 78. Order 81 gives $12$ modulo 13. Thus the combination fails even for the longer finite list with the same functional. These are first Cartier calculations. **No all-order functional or [protected certificate](../../data/cyclic-triple-residual/instance.rec) has been obtained.** Prepared with OpenAI Codex assistance.

## The lift and a common test for 26 labels

Use [the secant chart (1)–(5)](cyclic-prym-wave-secants.md#resolving-the-leading-pole) with $\kappa=-Z$, $Z^3=z$. Take the full smooth affine surface $\Sigma$ of unordered cusp pairs with $Z,m_0,\theta$ adjoined at the central secant. Use the open conditions of that chart, excluding vanishing base denominators and branch factors and keeping the transverse pairs where the chart works. This can be done by localizing the individual point equations, taking the free interchange quotient and adjoining the indicated roots. In particular one need not require a condition on the other ten cusps at a selected pair. We may omit $j+1/j=z$ since the formulas do not use it, passing to the finite cover for the line correspondence. Use all components.

The secant lift has parameters $\epsilon,z,a$, where $\epsilon=1/r_2$. Write $s=s(\epsilon)$ and $m=m(\epsilon)$ with $m^3=1+s^6$, $m(0)=m_0$. The elliptic parameter and differential are
$$
       u=1/p_0=\epsilon m/Z,\qquad
       p_1=-\frac{(1-u^3)^{1/3}}u,\qquad
       \eta_e=dp_0/p_1^2=-\frac{du}{(1-u^3)^{2/3}} .
$$
Use the root equal to 1 at zero in the last two expressions. The formal neighborhoods in $u$ are identified with the product by keeping $z,a$ fixed. This follows from the unit Jacobian in [the lift](cyclic-prym-wave-secants.md#resolving-the-leading-pole), also for the simultaneous coefficient deformations. For any of the [26 variations](cyclic-prym-wave-targets.md#the-26-right-sides) write $\dot s_N$ for the derivative at **fixed $\epsilon,z,a$**.

The relative form with $\eta_e$ first satisfies
$$
 \begin{aligned}
 w_N(u)&=\frac{\Omega_N}{\eta_e}
         =\frac{\left.\dot s_N\right|_u}{3Zm\theta}\,dz\wedge da
             =\sum_{j\ge0}w_{N,j}u^j,\\
 w_{N,j}&=\boxed{\ \frac{Z^{j-1}}{3\theta}
                [\epsilon^j]\frac{\dot s_N}{m^{j+1}}\ dz\wedge da\ }. \tag{1}
 \end{aligned}
$$
Here $\left.\dot s_N\right|_u$ means differentiating at fixed $u,z,a$ instead. The first equality for its coefficient follows by using $r_2=m/(Zu)$ at fixed $s$ in [the line formula (4)](cyclic-prym-wave-lines.md#the-seven-equations) and $ds=s_u\,du$ against the two base differentials. For the second, at fixed $u$ the slope velocity is
$$
                   \frac{\dot s_N}{1+\epsilon m_\epsilon/m}.
$$
In the residue for coefficient $j$, $du/u=(1+\epsilon m_\epsilon/m)\,d\epsilon/\epsilon$ cancels this denominator. This proves (1), including order zero. All coefficients are regular on the same affine open. In particular the coefficient extraction in (1) uses no factorials.

Take the vectors of de Rham classes
$$
            W_j=([w_{N,j}])_N\in H^2_{\rm dR}(\Sigma)^{26}.
$$
Then the following condition is sufficient for existence of the certificate:
$$
                \boxed{\quad W_0\notin
                        \operatorname{span}_{\mathbb C}\{W_{3k}:k\ge1\}.\quad} \tag{2}
$$
Indeed an annihilating functional on the positive columns can be projected to the $m_0\mapsto\omega m_0$ character that sees $W_0$, since $W_j$ has multiplier $\omega^{-j-1}$. Thus a functional witnessing (2) can kill all positive columns. By de Rham comparison it consists of integrations over compact singular cycles with complex coefficients, one for each label. The cycles can be taken piecewise smooth. On a neighborhood of their compact images, implicit lifting transports them analytically to the nearby surfaces for small $u$. Local lifts agree as germs by uniqueness and can be used on a common small disc by compactness. They give locally constant homology classes in the smooth projective fibers over a punctured disc, using resolutions which preserve the smooth chart. We can shrink the disc away from the other bad values. Integration has the Taylor coefficients given by (1).

It follows that the sum of their periods is a nonzero constant. Apply the [constant period argument](cyclic-prym-mark-fiber.md#the-fixed-input-and-its-minimal-operator) to the direct sum. Explicitly, evaluate the differential module generated by the vector of relative forms on the given flat functional. It takes the generator to a nonzero constant and kills every positive covariant derivative. Hence it gives a trivial quotient over the function field, since the derivatives generate the module and have rational connection relations. Semisimplicity gives an invariant functional on the whole system and invariant cycles realize it by global degree-two classes. Only type $(0,2)$ contributes. Consequently at least one label on some component has a nonzero [marked pairing](cyclic-prym-wave-fiber.md#localizing-the-marked-pairing), which suffices by the line correspondence. Equivalently take a disjoint union with copies for the different labels. This reasoning does not require extending the initial affine cycles across a singular fiber, or assuming that all periods come from the secant surface.

## A check using the prescribed scalar

Let $V_0=-3z\partial_z-6(a+1/k^2)\partial_a$, $k=5/7$, and put
$$
                  B(a)=\frac{400a^2+1739a+196}{a(1+4a)}.
$$
For the [nine-term input](cyclic-prym-wave-lines.md#one-moving-point-for-the-prescribed-scalar), $\dot s=V_0s-\epsilon s_\epsilon$ at fixed $\epsilon$, since $\dot r_2=V_0r_2-r_2$ at fixed $s$. At fixed $u$ the derivative is $V_0s$ in those coordinates, using $V_0 Z=-Z$. For $j>0$ one has
$$
 [w_{N_9,j}]=-\left[
       \frac{B(a) Z^{j-1}}{75j\,\theta}
               [\epsilon^{j-1}]\frac{s_\epsilon}{m^{j+1}}\,dz\wedge da
                         \right].                                    \tag{3}
$$
Indeed take a local primitive $\mathcal S$ of $ds/m$. Its $j$th coefficient in $u$ is $Z^j[\epsilon^{j-1}]\,(s_\epsilon/m^{j+1})/j$ by differentiating and changing variables in the residue. These positive coefficients are algebraic, so one may integrate $V_0$ by parts on them. The divergence of $V_0$ against $dz\wedge da/(Z\theta)$ is $B(a)/25$. This proves (3) in algebraic cohomology. The primitive itself need not be algebraic.

## A local arithmetic construction of the functional

Use an affine model of the open over a localization of a number ring. Choose a prime $p$ and charts over finite extensions of $\mathbb Q_p$ where the coordinates and inverted elements of this model have integral expansions in $X,Y$, with inverted elements units. In the present application one can use $X=z-z_0$, $Y=a-a_0$ and a transverse residue pair with the displayed open conditions, lifting the pair and the radicals by Hensel. No smooth model of the whole compactification modulo $p$ is required for the following sufficient test.

For $h\ge1$ take any finite combination $\ell_h$ of the functionals on two-forms in the different slots
$$
                  f\,dX\wedge dY\longmapsto
                         [X^{b p^h-1}Y^{c p^h-1}]f,\qquad b,c\ge1,     \tag{4}
$$
with integral weights in $\overline{\mathbb Q}_p$. The points and positive integers may vary, using a single affine integral model. Write $\ell_h(W_j)$ for evaluation on the **representatives** in (1). Use the valuation $v_p(p)=1$. It suffices that along some sequence $h\to\infty$
$$
      v_p(\ell_h(W_0))\ \text{is bounded above},\qquad
      v_p(\ell_h(W_{3k}))\longrightarrow+\infty\quad
                                         \text{for each fixed }k>0 . \tag{5}
$$
Even a bound depending on $k$ in the rate of convergence is allowed.

To see this, failure of (2) would give a finite relation with coefficient 1 on $W_0$ modulo vectors of exact forms. It descends to the number field by base change of vector spaces. Since the open is affine, the primitive one-forms are regular on it. Their expansions have bounded denominators uniform over the chosen charts, by clearing constant denominators in this fixed finite list of sections over the integral model. But (4) on $d(P\,dX+Q\,dY)$ uses coefficients multiplied by $bp^h$ or $cp^h$. Therefore the exact terms have valuations at least $h-O(1)$, uniformly even in the number of summands by the ultrametric inequality. This contradicts (5).

Alternatively one can use first-level tests at infinitely many different primes, with unit value for order zero and zero modulo $p$ for every fixed positive order eventually along that sequence. A fixed relation would reduce outside finitely many primes. A single finite list at $h=1$ does not suffice. For example $X^{p-1}Y^{p-1}dX\wedge dY$ is exact in characteristic zero, even though (4) at $b=c=h=1$ gives 1. Modulo $p$ the coefficients (4) are those selected by the iterated Cartier operator, before taking roots. For related period maps modulo integers see [Dwork crystals I, Section 5](https://arxiv.org/abs/1903.11155) and [II, Section 4](https://arxiv.org/abs/1907.10390) by F. Beukers and M. Vlasenko.

## A moving double cover where (5) works

Use three elliptic curves with equations
$$
            V^2=1+s^3,\quad W^2=1+q^3,\quad
                           U^2=(u-2)^4+u-2 .
$$
Adjoin $a^2=s-u$ and take a smooth projective model. The top form
$$
       H=(1+1/a)\,\frac{ds}{V}\wedge\frac{dq}{W}\wedge\frac{du}{U}
$$
is holomorphic. At a finite zero of $s-u$ this follows by ramification, since the two finite branch sets are disjoint. At a pole of just one coordinate the multiplier is bounded. Near common poles choose local coordinates $s=x^{-2}, u=y^{-1}$. Write $v^2=y(y-x^2)$, so $1/a=xy/v$. The term uses $xy\,dx\wedge dy/v$ up to a unit. The singularity is $A_3$, by completing the square in $y$, and $dx\wedge dy/v$ extends on its resolution. For example in coordinates $ij=x^4$ the residue is a constant times $dx\wedge di/i$, regular on the minimal resolution by the invariant volume on the cyclic quotient.

Divide by $du/U$. At $a=q=u=0$ use $V=W=1$ and the expansion
$$
             w(u)=\frac{2(a+1)\,da\wedge dq}
                         {\sqrt{1+(a^2+u)^3}\sqrt{1+q^3}} .
$$
Let $p\equiv1\bmod 6$, away from bad reduction, $m=p^h$, $c_n=[x^n]\,(1+x^3)^{-1/2}$. In (4) take $X=a,Y=q,b=2,c=1$. The coefficient on order $j$ in $u$ is
$$
                    2\binom{m-1+j}j c_{m-1+j}c_{m-1}.
$$
For $j=0$ it is a unit. Indeed with $d=(m-1)/3$ one has $c_{m-1}=(-4)^{-d}\binom{2d}d$, and the base-$p$ digits of $d$ are $(p-1)/3$ with no carries on doubling. For $j>0$ its valuation is at least $h-v_p(j)$ by multiplying the binomial coefficient by $j$. This proves (5) at **all** positive orders. The separation has a geometric explanation. The chosen parity sees the part invariant under $a\mapsto-a$. Its trace gives the constant product of the two differentials in $s,q$, although in the coordinates $a,q$ the branch point moves.

## The protected experiment

For $h=b=c=1$ in (4) take the following central values. Use $X=z-z_0,Y=a-a_0$. Use lexicographic label order, and normalize every column by the **same** unit $3Z_0 m_{00}\theta_0$, where the subscript indicates values at the chosen point, with $m_{00}^3=1+s_0^6$.

| Prime | $(z_0,a_0)$ | $(x_1,t_1),(x_2,t_2)$ | Orders in $u$ | Leading square minor |
|---:|---|---|---|---|
| 13 | $(1,9)$ | $(5,6),(6,9)$ | $0,3,\ldots,90$ | size 26, determinant 3 |
| 19 | $(1,15)$ | $(7,10),(9,8)$ | $0,3,\ldots,24$ | size 9, determinant 14 |

Thus the matrix with 26 rows and columns $j=3k$ uses
$$
 [X^{p-1}Y^{p-1}\epsilon^{3k}]
     \frac{\theta_0}{\theta}\frac{Z_0}{Z}
              \dot s_N\,\frac{m_{00}}m\left(\frac{z}{1+s^6}\right)^k .
$$
All radicals appear as ratios normalized to 1 at the sample, so no choice of extension field is required. At 13 the unique weights normalizing the initial term to 1 and killing the following 25 columns are
~~~
4 5 3 7 1 3 8 10 6 9 8 6 1 0 9 1 8 9 7 12 5 4 2 11 1 3
~~~
They kill order 78 too. The next four values are $12,2,2,2$, and the positive columns have rank 26.

The [C++ calculation](cyclic_prym_wave_periods.cpp) uses $A=\mathbb F_p[X,Y]/(X^p,Y^p)$ with ordinary convolution. It first solves the two cusp equations over $A$ by Newton lifting, then lifts the secant one order at a time in $\epsilon$. At each order it checks both residual polynomials. A single transposed solve handles all 26 labels. If $J$ is the Jacobian in the twelve variables, solve $J^{\mathsf t}\lambda=-e_s$ in series by reverse differentiation of the arithmetic operations. Contract $\lambda$ with the direct coefficient changes of the two equations. In the notation of the secants those changes are
$$
       -\dot I=(\dot n+2g\dot m_q)/z,\qquad
       -\dot J_{\rm cubic}
          =\big(\dot o+g\dot n+(n/(3z)+2g^2)\dot m_q\big)/z ,
$$
with $m_q$ denoting the coefficient of $R^2$ in $q$ and $g=m_q/(3z)$. The radical powers use exponents modulo a $p$-power greater than the truncation order, since that power sends every unit of constant term 1 to 1.

The checks include the central cusp velocities, direct series substitution through order nine in the whole ring $A$, and the independently differentiated nine-term combination through both displayed orders. The latter agrees both with the sum over labels and with (3) after multiplication by $j$. At multiples of $p$ this last comparison only tests the multiplied identity. Ordinary differentiation in $X,Y$ preserves the truncation ideal, so no omitted terms can affect these derivatives.

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_wave_secants.py"
python3 -B "$d/cyclic_prym_wave_periods.py"
~~~

Use Python 3.10 or later with python-flint 0.9, SymPy, NumPy, PyYAML and a C++17 compiler. The double cover checks sample $h=1,2,3$ at both primes, independently of its all-order proof. The calculations on the protected input are only finite tests, and do not give a lower bound for the rank in characteristic-zero de Rham cohomology.

A possible construction is to find several charts and a symmetry of the coefficient extraction, as in the double cover, so that the positive columns reduce to derivatives with bounded denominators in (4). The orders and weights in (5) may change with $h$. A witness to (2) would suffice without a bound on the degree of the sought primitive in the [full wave equation](cyclic-prym-wave.md#the-moving-term).
