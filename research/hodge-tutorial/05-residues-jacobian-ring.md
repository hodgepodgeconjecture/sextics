# 5. Residues and the Jacobian ring

This chapter is where IVA-style algebra takes over. The main result, due to Griffiths
(1969), computes the Hodge decomposition of a smooth hypersurface from the finite
dimensional ring $S/J(F)$ of chapter 1.

## 5.1 Rational forms on the complement of $X$

Instead of studying $X$ directly, study forms on $\mathbb P^5\setminus X$ with poles along
$X$. On $\mathbb P^5$ there is a standard "volume form with weight":

$$\Omega=\sum_{i=0}^{5}(-1)^iZ_i\,dZ_0\wedge\cdots\wedge\widehat{dZ_i}\wedge\cdots\wedge dZ_5 .$$

Rescaling $Z\mapsto\lambda Z$ multiplies $\Omega$ by $\lambda^6$. A ratio $A\,\Omega/F^{q+1}$
is therefore a well-defined form on $\mathbb P^5$ exactly when its total weight is zero:

$$\deg A+6=6(q+1)\quad\Longleftrightarrow\quad \deg A=6q .$$

So for each $q\ge0$ and each homogeneous $A$ of degree $6q$ there is a **Griffiths form**

$$\omega_A=\frac{A\,\Omega}{F^{q+1}}\qquad\text{on }\mathbb P^5\setminus X .$$

## 5.2 The residue map

There is a natural linear map, the **residue**, from closed forms on $\mathbb P^5\setminus
X$ to cohomology classes on $X$:
$$\operatorname{Res}:H^5(\mathbb P^5\setminus X,\mathbb C)\xrightarrow{\ \sim\ }H^4(X,\mathbb C)_{\rm prim}.$$

It generalizes the one-variable residue $\operatorname{Res}_{z=0}f\,dz$. Near a point of
$X$, write a form with a simple pole as $\frac{dF}{F}\wedge\eta$; the residue is $\eta$
restricted to $X$. Higher poles are first reduced to simple ones.

For our fourfold this map is an isomorphism onto the primitive part.

**The holomorphic 4-form.** For $q=0$ and $A=1$, the residue of $\Omega/F$ is the
Calabi–Yau form $\omega$ of chapter 1.

**The involution.** τ negates $Y_0,Y_1,Y_2$, so it multiplies
$dZ_0\wedge\dots\wedge dZ_5$, and hence $\Omega$, by $(-1)^3=-1$, while $F\circ\tau=F$.
Therefore
$$\tau^*\omega_A=\frac{(A\circ\tau)\,(-\Omega)}{F^{q+1}}.$$
This gives two facts we use constantly:

- $\tau^*\omega=-\omega$, since $A=1$ is even;
- $\operatorname{Res}(\omega_A)$ is **τ-invariant exactly when $A$ is odd** in the $Y$'s.

## 5.3 Griffiths' theorem: pole order is the Hodge filtration

1. **Spanning.** Residues of $\omega_A$ with $\deg A=6q$ (pole order $q+1$) are exactly the
   classes in $F^{4-q}H^4_{\rm prim}$. So pole order 1 gives $H^{4,0}$; pole order 2 adds
   $H^{3,1}$; and so on.
2. **Pole reduction.** Suppose $A$ lies in the Jacobian ideal, $A=\sum_iG_i\,\partial_iF$.
   Then
   $$\frac{A\,\Omega}{F^{q+1}}\;=\;\frac{\big(\sum_i\partial_iG_i\big)\,\Omega}{q\,F^{q}}+(\text{exact form}),$$
   so its class already lives one step lower in the filtration.
3. **Consequence.** The new information at pole order $q+1$ is measured exactly by the
   Jacobian ring:
   $$H^{4-q,\,q}(X)_{\rm prim}\;\cong\;\big(S/J(F)\big)_{6q},\qquad q=0,1,2,3,4 .$$

Everything here is computable with Gröbner bases:

| Question about cohomology | IVA computation |
| --- | --- |
| Hodge number $h^{4-q,q}_{\rm prim}$ | Hilbert function of $S/J(F)$ in degree $6q$ |
| Is the leading part of $\operatorname{Res}(\omega_A)$ zero? | Is $A\in J(F)$? (normal form modulo a Gröbner basis) |
| A basis of $H^{4-q,q}_{\rm prim}$ | standard monomials of degree $6q$ |

Because $\partial_0F,\dots,\partial_5F$ form a regular sequence of degree-5 forms (that is
smoothness again), the Hilbert series is always
$$\Big(\frac{1-t^5}{1-t}\Big)^6=(1+t+t^2+t^3+t^4)^6 .$$
Its coefficients at $t^0,t^6,t^{12},t^{18},t^{24}$ are $1,426,1751,426,1$, the numbers of
chapter 3. For Fermat, the standard monomials are those with all exponents $\le4$.

## 5.4 Adding the involution

Split the Jacobian ring by $Y$-parity. τ-invariant classes correspond to **odd** $A$, so

$$H^{4-q,q}(X)^{\tau}_{\rm prim}\;\cong\;\big(S/J(F)\big)^{\rm odd}_{6q}.$$

Counting odd standard monomials gives $0,208,866,208,0$
([`scripts/hodge_numbers.py`](scripts/hodge_numbers.py)). These are the "targets" of the
project:

- **$q=1$:** an odd sextic $A$ gives an invariant $(3,1)$-class (208 independent
  directions).
- **$q=2$:** an odd degree-12 $A$ gives an invariant class in $F^2$ (all 1074 directions).
  This includes the $q=1$ targets, since $A\,\Omega/F^2=(AF)\,\Omega/F^3$.

## 5.5 Two Fermat examples

For $F=\sum Z_i^6$, with $J(F)=(Z_i^5)$:

- **$A=X_0^5Y_0$.** It is odd and of degree 6, but it lies in $J(F)$: $A=\tfrac{Y_0}{6}\,
  \partial F/\partial X_0$. Pole reduction kills it, so its class is $0$. It is a
  "trivial" target.
- **$A=X_0^3Y_0^3$.** It is odd, of degree 6, and every exponent is $\le4$. So it is a
  standard monomial, and its residue is a **nonzero** invariant $(3,1)$ class. Showing
  that such a class is supported on a divisor is the real problem. This exact monomial is
  the target of many instances in the project, on various sextics.

## Exercises

1. Plane curves: for $F\in\mathbb C[x,y,z]$ of degree $d$, Griffiths gives
   $h^{1,0}=\dim(S/J(F))_{d-3}$. For Fermat this counts monomials of degree $d-3$ with
   exponents $\le d-2$. Show that this is $(d-1)(d-2)/2$.
2. Quartic surfaces in $\mathbb P^3$: show $h^{2,0}=\dim(S/J)_0=1$ and
   $h^{1,1}_{\rm prim}=\dim(S/J)_4=19$.
3. With a computer algebra system, take a non-Fermat smooth even sextic (for example, the
   one in chapter 1, exercise 1). Compute the normal form of $X_0^3Y_0^3$ modulo a
   Gröbner basis of $J(F)$. Is it zero?
