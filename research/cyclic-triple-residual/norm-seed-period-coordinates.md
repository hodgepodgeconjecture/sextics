# Elliptic coordinates at the independent mod-11 seed

For the norm-line seed with chart coordinates $(1,2,0,6,3,9;3,8,7)$ at 11, the elliptic modulus and twist parameter are independent functions on the local norm surface. The deformation of the protected sextic by $F-sA$ lifts locally while keeping both fixed. This gives a concrete limit on what this seed alone can detect and a function-field test for the global component.

On the chart in the [replay](norm_seed_period_coordinates.py), let $U$ be the norm quadratic and write the exchange cubic as $G=z^3-3Uz+\beta$. Use the ternary-cubic invariants $c_4,c_6$ with the Hessian normalized as $H=-\det(\operatorname{Hess}G)/2$. The replay polarizes the Hessian at $(S,T,z)=(0,0,1)$, where $G=1$, and checks the final coefficient identity symbolically. See [Fisher, §1.2](https://www.dpmms.cam.ac.uk/~taf1000/papers/minbqtc.pdf).

Write $R=c_6^2/c_4^3$ and $d=c_6/c_4$ in the chart's fixed trivialization. At the seed $(c_4,c_6,R,d)=(8,8,7,1)$ modulo 11. The fiber is smooth. The minor of the seven norm equations in the six line coefficients and the leading coefficient of $U$ is 9. Thus the other two coefficients $u_1,u_2$ are local parameters on the fixed norm surface. The differential of $(R,d)$ on the full source-deformed family, in coordinates $(u_1,u_2,s)$, is
$$
\begin{pmatrix}0&4&5\\10&0&10\end{pmatrix}\pmod {11}.
$$
The first two columns have determinant 4. The tangent with $(du_1,du_2,ds)=(10,7,1)$ fixes both invariants. The two unit minors together make $(R,d,s)$ étale coordinates at the seed. Hensel lifting, after choosing lifts of the two unit invariants, gives a characteristic-zero formal source motion with both fixed. Indeed $c_4=d^2/R$ and $c_6=d^3/R$. Thus this local test sees no forced elliptic period motion in the source direction.

## A test on the generic moduli fiber

Let $K$ be the complex function field of a lifted component on this chart. The modulus $R$ is nonconstant. The Jacobian of the exchange genus-one curve has Weierstrass coefficients $a=-c_4/48$ and $b=-c_6/864$. Put $s_0=b/a$ and $v=a^3/b^2$. Then $s_0$ is a constant multiple of $d$ and $v\in\mathbb C(R)$. Over $K(\sqrt{s_0})$ the substitutions $x=s_0 x'$ and $y=s_0^{3/2}y'$ give
$$
 y'^2=x'^3+v x'+v.
$$
In particular the periods of the original invariant differential on a simply connected smooth open set are those of this one-parameter family divided by $\sqrt{s_0}$. The Jacobian and the genus-one torsor have the same fiber differentials and periods there.

Suppose a global holomorphic two-form has nonzero mixed fiber component. Its two local period one-forms are closed on the base, by the [closed-period argument](norm-boundary-period-test.md). At a general point their common covector direction is $dR$. With the Weierstrass differential as rational generator the mixed component therefore has coefficient $g\,dR$ for some nonzero $g\in K$. The first period of the one-parameter family is locally a nonzero function of $R$. Closedness implies $d(g/\sqrt{s_0})\wedge dR=0$. Hence $g^2/s_0$ is algebraic over $\mathbb C(R)$ inside $K$, by the characteristic-zero differential criterion for algebraic dependence.

Consequently $s_0$ must become a square after extending the constants of the generic $R$-fiber to an algebraic closure of $\mathbb C(R)$. An odd valuation of $s_0$ on its geometric generic fiber would exclude mixed forms on that component. A square would leave regularity and the protected pairing to be checked. Local étaleness of $(R,d)$ does not determine this global square class. Identification with any of the previously treated boundary components also remains open.

Run `python research/cyclic-triple-residual/norm_seed_period_coordinates.py`. Prepared with OpenAI Codex assistance for the research branch.
