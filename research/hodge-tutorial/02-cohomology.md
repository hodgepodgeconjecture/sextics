# 2. Holes: cohomology without tears

## 2.1 Counting holes

A torus has two independent loops that cannot be shrunk to a point: around the hole, and
around the tube. A sphere has none. **Cohomology** makes "independent holes of each
dimension" into vector spaces:

$$H^k(X,\mathbb Q),\qquad k=0,1,\dots,2\dim_{\mathbb C}X .$$

Their dimensions $b_k$ are the **Betti numbers**:

- for a torus, $(b_0,b_1,b_2)=(1,2,1)$;
- for a genus-$g$ curve, $(1,2g,1)$;
- for $\mathbb P^n$, $b_k=1$ for even $k\le 2n$ and $0$ otherwise.

There are three coefficient choices, and they matter later:

- $H^k(X,\mathbb Z)$ and $H^k(X,\mathbb Q)$ come from topology. They count holes with
  integer or rational multiplicities.
- $H^k(X,\mathbb C)=H^k(X,\mathbb Q)\otimes\mathbb C$ is the same space with complex
  scalars allowed.

Inside the complex space, the *rational* classes form a special lattice-like subset. The
Hodge conjecture is a statement about which rational classes have a certain geometric
origin.

## 2.2 The analyst's description: closed modulo exact

Over $\mathbb C$ (or $\mathbb R$) you can compute cohomology with differential forms. On a
manifold, a $k$-form is **closed** if $d\phi=0$ and **exact** if $\phi=d\psi$. Since
$d\circ d=0$, exact forms are closed, and

$$H^k_{\mathrm{dR}}(X)=\frac{\{\text{closed }k\text{-forms}\}}{\{\text{exact }k\text{-forms}\}}\;\cong\;H^k(X,\mathbb C)\qquad\text{(de Rham's theorem).}$$

A class is a closed form that "should" have an antiderivative but might not, and
cohomology measures the failure.

**The one-variable example you already know.** On $\mathbb C^*=\mathbb C\setminus\{0\}$:

- $z^{-2}\,dz=d(-z^{-1})$ is exact.
- $z^{-1}\,dz$ is closed but **not** exact. Its integral around the unit circle is
  $2\pi i\ne0$, while exact forms integrate to 0 around loops.

So $H^1(\mathbb C^*)$ is one-dimensional, spanned by $dz/z$. For rational functions this
is partial fractions: $f(z)\,dz$ has a rational antiderivative exactly when the
coefficients of $1/(z-a)$, the **residues**, all vanish.

Keep this picture in mind. The project's certificate equation (chapter 6) is a
higher-dimensional version of "find an antiderivative, allowing poles in a chosen place".

## 2.3 Only the middle matters for our fourfold

For a smooth hypersurface $X\subset\mathbb P^5$ of dimension 4, the **Lefschetz
hyperplane theorem** says $H^k(X)\cong H^k(\mathbb P^5)$ for $k<4$, and Poincaré duality
handles $k>4$. So all the interesting topology sits in $H^4(X,\mathbb Q)$, which for a
sextic has dimension

$$b_4=2606 .$$

(This is computed in chapter 5; it is the same for every smooth sextic.) One of these
classes is boring: $h^2$, the square of the hyperplane class, which comes from
$\mathbb P^5$. The other 2605 span the **primitive** part $H^4_{\rm prim}$.

## 2.4 Deleting a subvariety kills classes

This is the key geometric idea behind the project.

If $Y\subset X$ is a closed subvariety, cohomology classes on $X$ can be restricted to the
open set $X\setminus Y$:
$$H^k(X,\mathbb Q)\longrightarrow H^k(X\setminus Y,\mathbb Q).$$

Some classes die under this restriction. Which ones? The classes that "live on $Y$".

- **On a surface $S$, delete a curve $C$.** The kernel of $H^2(S)\to H^2(S\setminus C)$ is
  spanned by the classes of the irreducible components of $C$. Deleting a curve kills
  exactly that curve's own class. Intuitively, the 2-dimensional "hole" that the curve
  represents is no longer there to be measured.
- **On our fourfold $X$, delete a divisor $Y$** (a 3-dimensional subvariety). The kernel
  of $H^4(X)\to H^4(X\setminus Y)$ consists of classes pushed forward from $H^2$ of a
  resolution $\widetilde Y$ of $Y$, by the "Gysin map". These are classes that "come from
  a divisor".

We say a class is **supported on $Y$** when it dies on $X\setminus Y$. Supported classes
form a subspace, and supports can be combined: if two classes are supported on $Y_1$ and
$Y_2$, both are supported on $Y_1\cup Y_2$.

The question behind everything is this:

> *Which classes of $H^4(X,\mathbb Q)$ are supported on some divisor?*

Topology alone cannot answer it. The Hodge conjecture predicts the answer from extra
structure, the Hodge decomposition, which is the subject of chapter 3.

## Exercises

1. Show that $z^{-3}\,dz$ is exact on $\mathbb C^*$ but $z^{-1}\,dz$ is not. Explain the
   general rule for $f(z)\,dz$ with $f$ rational.
2. On $\mathbb P^1\times\mathbb P^1$ (with $b_2=2$), deleting the curve
   $\{pt\}\times\mathbb P^1$ kills a one-dimensional subspace of $H^2$. Which one, in terms
   of the two "ruling" classes?
3. Why does a class supported on $Y_1$ remain supported on any larger $Y_2\supseteq Y_1$?
