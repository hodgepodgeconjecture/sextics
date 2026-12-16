# Upstream rebase and relevance of the new four-plus-two solution

The research branch was rebased on upstream main
`6cb048d7fb11b51fb3a32588b6467991a1bc84b2`. Its previous head was
`710d7a4c26180c21f4ceeabb743b2ffa71a34458`; the saved pre-rebase branch
is `codex/backup-cyclic-before-upstream-6cb048d` on the contributor's
fork. The rebased head before this new checkpoint was
`2d329fa40a9390296294532110fa8755c69fd01c`.

All 62 non-merge checkpoint messages and their research trees were
compared and preserved. All 401 existing research files are byte
identical. Everything outside research matched the new upstream tree.
The branch update used an expected-old-head lease. The original
merge topology and original commit metadata remain on the backup.
The GitHub commit interface assigns the authenticated contributor as
author: four older Claude-authored checkpoints consequently have
different author metadata in the replay, without any change to their
messages or file contents. Their original authorship remains recorded
in the backup history.

The protected cyclic target retains SHA256
`79ca990e5f76fc799a64081cc8b610e51b4a7b1b27843e33f1456ac01c85d41d`.
It has no proof.json or acceptance.json on this upstream head. The
newly accepted target is four-plus-two-residual; the accompanying
documentation adds comparisons between geometric arguments and their
algebraic Lean implementations. There are 68 acceptance records in
this snapshot. No PR, discussion message or reply was posted.

## What the new solution proves

Read the new [solution](../../data/four-plus-two-residual/solution.md),
[entry point](../../data/four-plus-two-residual/Solution.lean),
[shared library description](../../formal/lean/HodgeComputer/Constructions/CechDeRham/README.md),
and the actual hypotheses in
[KunnethPushforward.lean](../../formal/lean/HodgeComputer/Constructions/CechDeRham/KunnethPushforward.lean).

The accepted proof combines two separate inputs:

1. A two-prime p-curvature simplicity argument for the 48-dimensional
   anti-invariant frame of a universal four-variable even sextic,
   followed by pole-removing specialization and a suspension to a
   four-plus-two split six-variable sextic.
2. A nonzero supported cohomology class obtained from norm-contact
   curves on the associated cyclic Calabi--Yau threefold. The proof
   constructs a global class, proves a nonzero cup trace, uses
   Kunneth decomposition to extract a nonzero kernel vector, and
   translates this into rational differential exactness.

The arithmetic strategy is credited there to `fqlx`; the solution and
new shared library were contributed by `benediamond`. Its reported
full protected verification was performed upstream. We have inspected
the sources, not independently rerun that multi-hour Lean verification.

## What transfers, and what does not

The shared finite-cover Cech--de Rham complexes, support/excision,
purity, cup products and scheme-level Kunneth machinery are genuinely
target independent. In particular,
`exists_ker_ne_zero_of_tensor_vanish` takes a nonzero tensor
t in V tensor W with (id tensor r)t=0 and returns a nonzero vector in
ker(r). It does not manufacture the tensor or prove its nonvanishing.
`kunneth_bi_eigenspace_collapse` similarly requires the vanishing of
the unwanted eigenspaces as a hypothesis.

For a surface-parameterized curve correspondence on our fourfold, the
analogous supported cycle class would be in degree six on S times X,
with a relevant (2,4) Kunneth component. These new APIs provide a
possible formalization route **once a nonzero supported component and
the required comparison to the certificate equation are proved**.
They do not remove the current geometric nonvanishing problem.

The four-plus-two endpoint theorem is not a direct adapter for our
fixed F. Its suspension uses F=H(z0,z1,z2,z3)+B(z4,z5) with disjoint
variable sets. In the exact cyclic sextic, the graph connecting two
variables whenever they occur together in a monomial is complete on
all six vertices. Thus no coordinate partition gives a nontrivial
additive splitting. This elementary support check alone says nothing
about arbitrary linear coordinate changes; the existing target
curation separately reports that its linear direct-sum screen fails.

Nor can we reuse the specific 48-dimensional, two-level strict-growth
argument verbatim. Our protected G18 eigenspace has Hodge numbers
(0,41,119,26,0), so it has three nonzero levels and dimension 186 over
the complex character field. Establishing a suitable simplicity
theorem in a chosen deformation family would be new work, and would
still require a nonzero supported class in that same family.

The immediate decision is to retain the new shared library as the
eventual algebraic formalization route, finish the concrete local
attachment audit already in progress, and avoid translating a
conditional or zero correspondence into a claimed certificate.
The accompanying K3 attachment checkpoint carries out that local work.
