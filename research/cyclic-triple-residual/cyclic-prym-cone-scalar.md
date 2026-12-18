# Using one scalar function for the cone equations

**Local reduction for review.** The [fourth-order construction](cyclic-prym-cone-four.md) was found by replacing the cubic coefficients by a single scalar function of a plane. Its first and second derivatives give the two transverse tests before ordinary displacement. In particular they explain why so many motion equations can be handled with relatively few free variables. There is also an exact version with ten scalar coordinates after displacement.

This is a local analytic reduction. The [replay of the resulting solution](cyclic_prym_cone_four.py) uses the original polynomial equations with complex ball bounds. Its correctness does not require any precision assumption about the scalar search. Prepared with OpenAI Codex assistance.

## Independence of the auxiliary cubics

Let $h_1,\ldots,h_n$ be a regular sequence of cubics in $n$ variables, $n=3$ or $4$. Let $A$ be a sextic close to $A_0=\sum h_i^2$ and $P$ a monomial of degree $2n-6$. Use the residue, placeholder derivatives $\Delta$ and fraction $\delta$ of the [closed form calculation](cyclic-prym-cone-form.md#a-residue-series), in $n$ variables. Define
$$
 \Phi_P(A)=
  \sum_{m\ge1} c_m\,\operatorname{res}
            \big((A-A_0)^m P\,\Delta^{m-1}\delta(h)\big),
 \qquad c_m=\frac{(-1)^{m-1}}{4^{m-1}m!(m-1)!}.                       \tag{1}
$$
The same normal convergence estimate applies, replacing $\eta^{-4}$ by $\eta^{-n}$. For **fixed $A$**, vary the $h_i$ slightly, including in $A_0$. All derivatives in these variations vanish by the same cancellation, now with $d(A-A_0)=-2\sum h_i\,dh_i$ exactly. Thus (1) is independent of the auxiliary cubics on this local branch. This need not identify different branches.

The simultaneous zero scheme of the $\Phi_P$ is exactly the local image of sums of $n$ cubic squares. Indeed on that image choose the moving factors in (1), giving zero. At the reference point the differentials pair the sextic variation with $P$ in the complete intersection quotient, up to a common nonzero normalization. They are independent by the socle pairing in degree $2n$. The kernel is the space of sextics in the cubic ideal, precisely the differential image of the squares. The only kernel in the cubic parameters is given by constant skew changes by regularity. Take a slice to these changes and apply the inverse function theorem in the smooth zero scheme. This proves the local assertion also for finite jets. There is one coordinate for $n=3$ and ten for $n=4$.

For instance the [full two-form](cyclic-prym-cone-form.md) on the space of two varying linear forms descends locally to those forms alone. If $h$ varies while they are fixed, contraction gives zero and the coefficients in (1) are constant. On a graph chart with forms $V=\sum V_i z_i,\ B=\sum B_i z_i$ it has expression
$$
                  \sum_{i,j}\Phi_{z_i z_j}(A)\,dV_i\wedge dB_j,
$$
where $A$ is the actual restricted polynomial. The full ten coefficients give the local presentation test before solving any of the plane equations.

## A three-plane of tangent directions

For $n=3$ write $\Phi=\Phi_1$ in $v,x,y$. At a central identity $C(V,B)=D^2+f^2+g^2$ introduce a third linear form $l$ in these three variables. Consider the scalar function
$$
                   \Psi(V,B,l)=\Phi\big(C(V,B)+l H(V,B)+l^2G(V,B)\big).
$$
Fix $V,B$ near the reference pair and allow constants $b_1,b_2$. The three blocks of the divided equations at zero ambient displacement are equivalent locally, after eliminating the cubic coefficients, to
$$
           \boxed{\quad \Psi(V+b_1 l,B+b_2 l,l)=O(l^3) .\quad}          \tag{2}
$$
Here the order is in all three coefficients of $l$. In particular the three-plane
$$
                      (b_1 l,b_2 l,l)
$$
must be tangent to $\Psi=0$ at $(V,B,0)$ and the second fundamental form must vanish on this entire three-plane, wherever the hypersurface is smooth.

Necessity follows by substituting $l$ for $t$ in [the divided identity](cyclic-prym-cone-four.md#the-finite-system). Conversely first lift the constant condition to three cubics by (1). The first term of the new sextic before correction is $l$ times the quintic $H+(b_1\partial_V+b_2\partial_B)C$. Vanishing of all three first derivatives means this quintic pairs to zero with every linear form in the complete intersection quotient. Hence it is in the ideal, giving the three quadratic corrections to the cubics. Insert these corrections into the $h_i$ of (1), multiplied by $l$. The remaining error starts at order two and its leading term is $l^2 E$ for a quartic $E$. The second condition makes $E$ pair to zero with all quadrics, since the squares span. Hence the linear second corrections exist. Each argument works locally over finite parameter algebras as well, since the required linear splittings and perfect pairings are open conditions.

### Computing on the symmetric section

Use (1) of the [fourth-order note](cyclic-prym-cone-four.md#a-symmetric-starting-section) for the three $h_i$. To work to motion order four and through the quadratic terms in $l$ requires only $m\le6$ in (1), since the initial difference vanishes. Put
$$
             L_m(U)=c_m\operatorname{res}(U\Delta^{m-1}\delta),
                        \qquad \deg U=6m .
$$
Normalize all of these functionals by the same constant giving $L_1(v^6)=1$. In descending lexicographic order on the ten monomials with even powers, $160L_1$ has entries
$$
                    (160,-8,56,6,14,70,-99,21,-35,245).
$$
All other entries vanish. This follows by killing the degree-six cubic ideal. The simultaneous sign changes on variables and factors give the same even-power support at higher orders.

For $m\ge2$ one can compute by the linear recursions
$$
 \begin{aligned}
 L_m\big((\partial_j A_0) U\big)
     &=-\frac1m L_{m-1}(\partial_j U),\\
 L_2(h_i h_j U)&=-\tfrac14\,\mathbf 1_{i=j}\,L_1(U)
 \end{aligned}
$$
with $U$ of the required degree in each row. The first follows from $h_i\Delta^{m-1}\delta=-2(m-1)\partial_{h_i}\Delta^{m-2}\delta$ and integration by parts in a spatial variable on a fixed residue cycle. The second follows by applying the placeholder relation twice. The [replay](cyclic_prym_cone_four.py) checks that the gradient multiples span degree thirteen, hence all higher degrees. In degree twelve their rank is 90 and adding products of the squares with sextics gives rank 91, fixing the remaining normalization. The ranks modulo 1009 suffice by maximality and the gradient complete intersection Hilbert function.

In the search use $V=(1+a)v+s_1x+s_2 y$, $B=nv+(1+r)x+qy$. Solve the constant equation for $a$ and the coefficients of $l_v,l_x$ for $b_1,b_2$, where $l=l_v v+l_x x+l_y y$. These are regular choices on the symmetric section. Indeed $L_1(v C_V)$ and $L_1(x C_B)$ are nonzero, and the off-diagonal entries vanish by parity. The remaining coefficient of $l_y$ is linear in $H$. The six quadratic coefficients are linear in $G$ and the pair products of $H$.

This leaves 54 conditions on 59 inputs through motion order four. The first test gives the two linear and four cubic coefficients in $s$. The quadratic tests give four even components at nine motion monomials each, and two odd components at six each. One can minimize the residual in these variables, then solve for the cubics and check the original polynomial identity. The numerical minimization is only a way of finding candidate inputs. The [independent check](cyclic-prym-cone-four.md#why-the-bounds-certify-a-lift) certifies existence directly.

For a positive construction to all orders, one could look for a surface of pairs $V,B$ on which (2) holds identically for fixed $H,G$, then address continuation to nonzero displacement. Another possibility is to use the ten coordinates directly for the actual sextic. Neither step is established here.
