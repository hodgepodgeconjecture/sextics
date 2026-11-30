# A first tutorial: the Hodge conjecture and the sextic-fourfold project

This tutorial is for readers who know the algebraic geometry of *Ideals, Varieties, and
Algorithms* (Cox, Little and O'Shea). That means affine and projective varieties, ideals,
the Nullstellensatz, Gröbner bases, and Hilbert functions. It assumes **no** differential
geometry, topology, or Hodge theory. The aim is to explain, honestly but without heavy
machinery, what the Hodge conjecture says, which special case this repository attacks,
and why that case turns into polynomial algebra a computer can check.

Each chapter starts with intuition and ends with the precise statement we use. Where a
proof needs tools beyond the prerequisites, we say what the tool does and where to read
about it, instead of pretending it is elementary.

| Chapter | Topic |
| --- | --- |
| [1. From equations to complex shapes](01-equations-to-shapes.md) | Complex projective varieties; smoothness via the Jacobian ideal; our sextic fourfold and its involution |
| [2. Holes: cohomology without tears](02-cohomology.md) | Closed and exact forms; residues in one variable; what "deleting a subvariety kills a class" means |
| [3. Hodge theory in one chapter](03-hodge-theory.md) | Forms of type $(p,q)$; the Hodge decomposition and Hodge numbers; our fourfold's numbers |
| [4. The Hodge conjecture and its generalization](04-hodge-conjectures.md) | Hodge classes; coniveau; Grothendieck's generalized conjecture; our case and why Voisin cares |
| [5. Residues and the Jacobian ring](05-residues-jacobian-ring.md) | Griffiths' theory: cohomology of a hypersurface from the ring $S/J(F)$, computed with Gröbner-basis tools |
| [6. The certificate equation](06-certificates.md) | Diamond's reformulation; why it means "the class vanishes off $D=0$"; three examples you can check |
| [7. The project](07-the-project.md) | Instances, what counts as a solution, methods in plain terms, what is open; glossary and reading list |

## Scripts

The scripts need Python 3 with `sympy` (`pip install sympy`).

- [`scripts/hodge_numbers.py`](scripts/hodge_numbers.py) computes Hodge numbers of smooth
  hypersurfaces from Griffiths' theorem, including curves, K3 surfaces and our fourfold.
- [`scripts/check_certificates.py`](scripts/check_certificates.py) verifies three explicit
  examples of the project's certificate equation.

## Conventions

- Coordinates on $\mathbb P^5$ are $Z=(X_0,X_1,X_2,Y_0,Y_1,Y_2)$.
- $S=\mathbb C[Z]$ is the polynomial ring.
- A polynomial is **even** or **odd** according to the parity of its total degree in the
  three $Y$ variables.
- "Smooth projective variety" means one with no singular points, as in chapter 1.

A companion note, [`../premise-check.md`](../premise-check.md), checks the claims the
project rests on against the original papers.
