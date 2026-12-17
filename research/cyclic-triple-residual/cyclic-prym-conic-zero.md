# The conic on which the quartic vanishes

**Result for review.** At $k=5/7$ the exceptional conic $U/y^2=0$ in the [Prym plane](cyclic-prym-plane-covers.md#the-plane-and-the-relevant-character) gives no holomorphic two-form transforming as $1/Y$ on the full threefold after any finite extension of the parameter field. Here $R=W^2/U^3$ is undefined, so the [critical value argument](cyclic-prym-conic-critical.md) does not apply. We can use the motion of the twelve zeros of $W$ directly. Prepared with OpenAI Codex assistance.

Set
$$
                A_0=(kt+b)/Z^2,\qquad B_0=3(k+2ct)/Z .
$$
The conic is parametrized by $(x,v,y)=(tB_0,-A_0^2,B_0)$, with the coordinates homogenized to binary quadratics. They are independent since the linear polynomials $A_0,B_0$ have different zeros. The cover is
$$
 Y^6=-P(t)^2,\qquad P=27\big((tB_0)^6+A_0^{12}+B_0^6+
                       d t^2 A_0^4 B_0^4\big)-(A_0B_0^2)^3.
$$
The polynomial $P$ has degree twelve and simple roots, as checked by specialization. The two components are exchanged by the generator of the sixth-root action.

By the [order calculation on rational curves](cyclic-prym-plane-lines.md#a-test-for-rational-curves-of-any-degree) a holomorphic two-form in the indicated character has the form
$$
             (A_1\,dt\wedge dZ+B_1\,dt\wedge da+C_1\,dZ\wedge da)/Y,
       \qquad \deg A_1,\deg B_1\le 2,\quad \deg C_1\le4 .
$$
The coefficients descend to the parametrizing line over the extended base by invariance after multiplication by $Y$. At a root $t_i$ of $P$, the local parameter upstairs has $t-t_i$ of order three and $Y$ of order one. A pole of a mixed coefficient would give a pole even allowing for the order two of the differential of $t-t_i$. The remaining coefficient in the coordinates $t-t_i,Z,a$ must vanish at the root. Thus
$$
                C_1 P_t-B_1 P_Z+A_1 P_a=0\pmod P .
$$
The eleven rows consisting of $t^jP_t$ for $0\le j\le4$ and $t^jP_Z,t^jP_a$ for $0\le j\le2$, reduced modulo $P$, are independent. The [replay](cyclic_prym_conic_zero.py) verifies the parametrization symbolically and checks degree, squarefreeness and rank at $(Z,a)=(2,1)$ both over the rationals and modulo 1009. All derivatives are taken before specialization. The same rank holds generically by a nonzero minor. The three coefficients must vanish.

The [primitive-pair projection argument](cyclic-prym-plane-covers.md#the-plane-and-the-relevant-character) gives zero protected image for this pair. Conics with $U$ nonzero and repeated or common roots outside the [six-zero theorem](cyclic-prym-conic-quotients.md) are left open.

~~~sh
d=research/cyclic-triple-residual
python3 -B "$d/cyclic_prym_conic_zero.py"
~~~

Use Python 3.10 or later with SymPy and python-flint.
