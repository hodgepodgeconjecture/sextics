# 4. The Hodge conjecture and its generalization

## 4.1 Algebraic cycles leave fingerprints of type $(p,p)$

A subvariety $Z\subset X$ of codimension $p$ defines a cohomology class
$[Z]\in H^{2p}(X,\mathbb Q)$. Integrating a form over $Z$ is a linear functional on
$2(n-p)$-forms, and Poincaré duality turns that functional into a class. Because $Z$ is
cut out by holomorphic equations, its class is **rational and of type $(p,p)$**.

Classes that are rational and of type $(p,p)$ are called **Hodge classes**.

**The Hodge conjecture.** On a smooth projective variety, every Hodge class is a
$\mathbb Q$-linear combination of classes of subvarieties.

- It is known for $p=1$, the *Lefschetz (1,1) theorem*: every rational $(1,1)$ class is a
  combination of divisor classes. It also holds for the dual degree.
- It is open in general, and is one of the Clay Millennium Problems.

## 4.2 Coniveau: from "is algebraic" to "lives on a subvariety"

The project needs a *generalization*, which concerns classes that are not themselves of
type $(p,p)$. Recall from chapter 2 that a class is **supported on** a subvariety $Z$ if
it dies on $X\setminus Z$. There are two ways to measure how far a sub-Hodge structure
$L\subset H^k(X,\mathbb Q)$ is from the "top" of the Hodge decomposition.

- **Hodge coniveau** $\ge c$: $L\otimes\mathbb C$ only has types $(p,q)$ with $p\ge c$ and
  $q\ge c$. For $k=4$ and $c=1$, this means no $(4,0)$ or $(0,4)$ part.
- **Geometric coniveau** $\ge c$: $L$ is supported on a closed subset of codimension
  $\ge c$.

One direction is easy: **geometric $\ge c$ implies Hodge $\ge c$.** A class supported on
$Z$ comes, via the Gysin map, from the cohomology of a resolution of $Z$, and Gysin maps
raise both $p$ and $q$ by the codimension. So a class from a divisor has no $(4,0)$ part.
Hodge theory cannot tell you anything about the other direction.

**The generalized Hodge conjecture** (Grothendieck, 1969, correcting a version proposed by
Hodge) is the converse: if $L$ is a sub-Hodge structure of Hodge coniveau $\ge c$, then it
has geometric coniveau $\ge c$.

Taking $L$ to be a space of Hodge classes in $H^{2p}$ (Hodge coniveau $p$) recovers the
ordinary Hodge conjecture, so the generalized version is at least as hard. In the
coniveau-1 case it says: classes with no "purely holomorphic" part should come from
divisors.

## 4.3 Our case

From chapter 3, the τ-invariant part $H=H^4(X,\mathbb Q)^\tau$ has no $(4,0)$ or $(0,4)$
part, so it has Hodge coniveau 1, as Claire Voisin noted (2015). The generalized Hodge
conjecture therefore predicts:

> **There is a divisor $Y\subset X$ such that every τ-invariant class in $H^4(X,\mathbb
> Q)$ dies on $X\setminus Y$.**

- **It is open** for a general even sextic.
- **It has been proved for special families.** Diamond (2026) handles the Fermat sextic
  and certain Shioda-type sextics; the project's book covers several further families.
- **The difficulty is the $(3,1)$ part.** The $(2,2)$ Hodge classes would be algebraic if
  the Hodge conjecture holds. But the 208-dimensional $(3,1)$ part, and its conjugate,
  consist of classes that are not Hodge classes, and nothing in classical theory forces
  them onto a divisor.

## 4.4 Why anyone cares: zero-cycles on K3 surfaces

Voisin's motivation concerns **zero-cycles**: formal sums of points, up to rational
equivalence. These are notoriously hard to control. Bloch's conjecture and its
generalizations predict that zero-cycles are governed by the holomorphic forms.

At the end of her 2015 paper (J. Math. Sci. Univ. Tokyo 22, §3), Voisin shows the
following:

- if the generalized Hodge conjecture holds for $H$ on the **very general** even sextic,
  then her methods give vanishing results for τ-invariant zero-cycles on these fourfolds;
- through a construction of Shioda, this would answer a question she raised (Question
  3.4) about zero-cycles on the self-product $S\times S$ of every K3 surface $S$ that is
  a double cover of $\mathbb P^2$ branched along a sextic curve.

So this concrete question about one family of fourfolds would settle a special case of
the generalized Bloch conjecture for K3 surfaces.

## 4.5 Where computation enters

As stated, "a divisor $Y$ exists such that classes die off $Y$" sounds hopelessly
abstract. Chapters 5 and 6 show that, for these fourfolds, it is *equivalent* to a
polynomial identity of a specific shape. The identity involves $F$, a target polynomial
$A$, and an unknown vector field with a polynomial denominator $D$. Once found, it can be
checked by exact algebra and formally verified in Lean. That reformulation is due to
Diamond (2026), and it is the premise of this repository.

## Exercises

1. Explain in one paragraph why a class of Hodge coniveau $\ge1$ in $H^4$ of our fourfold
   can still have a nonzero $(2,2)$ component that is *not* a rational Hodge class.
2. The ordinary Hodge conjecture concerns rational $(2,2)$ classes in $H^4$. Show that it
   would imply that the rational Hodge classes inside $H$ are supported on surfaces
   (codimension 2), which is stronger than being supported on a divisor.
