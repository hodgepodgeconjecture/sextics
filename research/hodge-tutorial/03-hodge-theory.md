# 3. Hodge theory in one chapter

## 3.1 Forms of type $(p,q)$

In complex coordinates $z_j=x_j+iy_j$, every differential form can be written using
$dz_j$ and $d\bar z_j=dx_j-i\,dy_j$. A form built from $p$ factors $dz$ and $q$ factors
$d\bar z$ has **type $(p,q)$**. For example, on $\mathbb C^2$:

- $dz_1\wedge dz_2$ has type $(2,0)$;
- $dz_1\wedge d\bar z_2$ has type $(1,1)$.

A **holomorphic** $k$-form is one of type $(k,0)$ whose coefficients are holomorphic,
like the Calabi–Yau form $\omega$ of chapter 1, which has type $(4,0)$.

## 3.2 The Hodge decomposition

For a *smooth projective* variety (more generally, a compact Kähler manifold), Hodge
proved that every cohomology class has a canonical decomposition into types:

$$H^k(X,\mathbb C)=\bigoplus_{p+q=k}H^{p,q}(X),\qquad \overline{H^{p,q}}=H^{q,p}.$$

The dimensions $h^{p,q}$ are the **Hodge numbers**. They refine the Betti numbers:
$b_k=\sum_{p+q=k}h^{p,q}$.

- **Curves.** $H^1=H^{1,0}\oplus H^{0,1}$. Here $H^{1,0}$ is the space of holomorphic
  differentials, of dimension the genus $g$, so $b_1=2g$.
- **K3 surfaces** (for example, smooth quartic surfaces in $\mathbb P^3$). $H^2$ has
  Hodge numbers $(h^{2,0},h^{1,1},h^{0,2})=(1,20,1)$.
- **Our sextic fourfold.** $H^4$ has

  | | $(4,0)$ | $(3,1)$ | $(2,2)$ | $(1,3)$ | $(0,4)$ |
  | --- | ---: | ---: | ---: | ---: | ---: |
  | $h^{p,q}$ | 1 | 426 | 1752 | 426 | 1 |

  The $(2,2)$ count includes the hyperplane class $h^2$; without it, the primitive count
  is 1751. These numbers are computed from the Jacobian ring in chapter 5
  ([`scripts/hodge_numbers.py`](scripts/hodge_numbers.py)).

A word of warning: the decomposition is into *complex* subspaces. A rational class
usually has components of several types. The interplay between the rational structure
$H^k(X,\mathbb Q)$ and the decomposition is what the conjectures are about.

**The Hodge filtration.** It is convenient to group the high-$p$ pieces:
$F^pH^k=\bigoplus_{p'\ge p}H^{p',k-p'}$. For our $H^4$:

- $F^4=H^{4,0}$;
- $F^3=H^{4,0}\oplus H^{3,1}$;
- $F^2=H^{4,0}\oplus H^{3,1}\oplus H^{2,2}$.

Chapter 5 explains why this filtration, rather than the decomposition, is what algebra
computes directly.

## 3.3 Hodge structures and symmetry

The data $\big(H^k(X,\mathbb Q),\ H^k(X,\mathbb C)=\bigoplus H^{p,q}\big)$ form a
**Hodge structure**. A rational subspace $L\subset H^k(X,\mathbb Q)$ is a
**sub-Hodge structure** if $L\otimes\mathbb C$ decomposes compatibly, that is, $L\otimes
\mathbb C=\bigoplus\big(L\otimes\mathbb C\cap H^{p,q}\big)$.

Symmetries produce sub-Hodge structures. An algebraic automorphism like τ acts on
cohomology, preserves both the rational structure and the types, and so its invariant
subspace

$$H:=H^4(X,\mathbb Q)^\tau=\{\alpha:\tau^*\alpha=\alpha\}$$

is a sub-Hodge structure. Since $\tau^*\omega=-\omega$ (chapter 1), the one-dimensional
$H^{4,0}$ is *not* in $H$, and by conjugation neither is $H^{0,4}$. The invariant part
therefore has types $(3,1)$, $(2,2)$ and $(1,3)$ only. Its primitive Hodge numbers are

$$(0,\ 208,\ 866,\ 208,\ 0),$$

plus the invariant class $h^2$ in type $(2,2)$. This $H$, of dimension
$208+866+208+1=1283$, is the protagonist of the project.

## Exercises

1. Run `python3 scripts/hodge_numbers.py` and confirm $h^{1,0}=(d-1)(d-2)/2$ for plane
   curves of degrees 3, 4, 5, and $(1,20,1)$ for quartic K3 surfaces.
2. Why does complex conjugation send $H^{p,q}$ to $H^{q,p}$? Check it on
   $dz\wedge d\bar w$.
3. Explain why $\tau^*$ preserves types. *Hint:* τ is holomorphic, so it pulls back $dz$'s
   to combinations of $dz$'s.
