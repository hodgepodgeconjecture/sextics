# 1. From equations to complex shapes

## 1.1 Projective varieties over the complex numbers

You know $V(f_1,\dots,f_k)\subset\mathbb P^n$ as the common zeros of homogeneous
polynomials. Hodge theory works over $\mathbb C$, and over $\mathbb C$ such a set is also
a *geometric object* you can picture.

- **Complex dimension $m$ means real dimension $2m$.** A complex curve ($m=1$) is a real
  surface. For example, the smooth plane cubic $y^2z=x^3-xz^2$ in $\mathbb P^2(\mathbb C)$
  is topologically a torus (a doughnut surface).
- **A smooth plane curve of degree $d$ is a closed surface with $g$ holes,** where
  $g=(d-1)(d-2)/2$ is its *genus*. A line or conic is a sphere ($g=0$), a cubic is a torus
  ($g=1$), and a quartic has three holes ($g=3$).
- **Projective space is compact,** so projective varieties are compact shapes, with no
  edges and nothing escaping to infinity. Compactness is what makes the theory below
  work.

## 1.2 Smoothness is ideal-theoretic

A point $p$ of a hypersurface $V(F)\subset\mathbb P^n$ is **singular** if every partial
derivative $\partial F/\partial Z_i$ vanishes at $p$; otherwise it is smooth. Near a
smooth point the variety looks like a small piece of $\mathbb C^{n-1}$; near a singular
point it can be pinched.

In characteristic 0, Euler's formula $\sum_i Z_i\,\partial F/\partial Z_i=d\cdot F$ shows
that the partials vanishing at a point forces $F$ to vanish there too. So:

> $V(F)$ is smooth $\iff$ the partial derivatives have no common zero in $\mathbb P^n$
> $\iff$ the **Jacobian ideal** $J(F)=(\partial_0F,\dots,\partial_nF)$ has
> $\sqrt{J(F)}=(Z_0,\dots,Z_n)$, by the projective Nullstellensatz.

This is something you can compute. $V(F)$ is smooth exactly when $S/J(F)$ is a
*finite-dimensional* vector space: by the finiteness theorem of IVA chapter 5, a power of
every variable lies in $J(F)$. That finite-dimensional ring is the **Jacobian ring**, and
it will turn out to encode most of the topology (chapter 5).

*Example.* For the **Fermat sextic** $F=\sum Z_i^6$, we have
$J(F)=(Z_0^5,\dots,Z_5^5)$. The quotient has basis the monomials with every exponent at
most 4, so it is finite-dimensional and $V(F)$ is smooth.

*Why the project cares.* Smoothness is a standing hypothesis. Without it, the bridge from
algebra to cohomology in later chapters fails.

## 1.3 Our object: an even sextic fourfold

Take six variables $Z=(X_0,X_1,X_2,Y_0,Y_1,Y_2)$ and a homogeneous polynomial $F$ of
degree 6 with
$$F(X,-Y)=F(X,Y),$$
meaning every monomial has even total degree in the $Y$'s. Assume $X=V(F)\subset\mathbb
P^5$ is smooth. Then:

- **$X$ is a fourfold.** It has complex dimension 4 and real dimension 8. You cannot
  picture it directly, which is why the project's website shows real slices.
- **$X$ is Calabi–Yau.** For a degree-$d$ hypersurface in $\mathbb P^n$, the "adjunction
  formula" makes the canonical line bundle $\mathcal O(d-n-1)$, which is trivial when
  $d=n+1$. Concretely, $X$ carries a holomorphic 4-form $\omega$ that never vanishes and is
  unique up to a scalar. Chapter 5 writes it down explicitly from $F$.
- **$X$ has a symmetry.** The map
  $$\tau(X_0,X_1,X_2,Y_0,Y_1,Y_2)=(X_0,X_1,X_2,-Y_0,-Y_1,-Y_2)$$
  sends $X$ to itself, because $F$ is even. Since $\tau\circ\tau=\mathrm{id}$, it is an
  *involution*. Its fixed points on $X$ are the two plane sextic curves $X\cap\{Y=0\}$ and
  $X\cap\{X=0\}$.

The crucial fact for everything that follows is that **τ flips the sign of $\omega$**:
$\tau^*\omega=-\omega$. Chapter 5 shows this in one line. Intuitively, τ reverses an odd
number (three) of coordinate directions, and $\omega$ is a "volume form" that notices
orientation.

## 1.4 A dictionary between algebra and geometry

| Algebra (IVA) | Geometry |
| --- | --- |
| homogeneous $F$ of degree 6 in 6 variables | compact complex 4-dimensional shape $X\subset\mathbb P^5$ |
| $S/J(F)$ finite-dimensional | $X$ is smooth (a manifold) |
| $F$ even in $Y$ | $X$ has the involution τ |
| another homogeneous $D$ with $F\nmid D$ | a **divisor** $X\cap V(D)$, a 3-dimensional subvariety of $X$ |

The last row matters. In the project, the "divisor $Y$" predicted by the conjecture will
always be cut out this way. That is no restriction: by the Grothendieck–Lefschetz
theorem, every divisor on a smooth hypersurface of dimension $\ge3$ is cut out by one
extra equation.

## Exercises

1. Check by hand that the Fermat sextic is smooth. Then check that
   $F=\sum Z_i^6+\tfrac12X_0^3X_1Y_0Y_1$ is even in $Y$.
2. With a computer algebra system (Macaulay2, Singular or Sage), compute a Gröbner basis
   of $J(F)$ for the second polynomial in exercise 1. Verify that $S/J(F)$ is
   finite-dimensional; its dimension should be $5^6=15625$, the same as for Fermat.
3. Why does the Hilbert function of $S/J(F)$ not depend on which smooth sextic $F$ you
   take? *Hint:* the six partials form a regular sequence of degree-5 forms, so the
   Hilbert series is $\big((1-t^5)/(1-t)\big)^6$.
