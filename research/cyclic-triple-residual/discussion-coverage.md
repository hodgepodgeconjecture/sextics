# What Discussion 155 and its replay ZIP cover

The [December 3 comment](https://github.com/hodge-computer/sextics/discussions/155#discussioncomment-20114287) presents a finite elimination problem for the protected source. It accurately reports the status at research checkpoint `d440e613`. Its [41-file ZIP](https://github.com/user-attachments/files/35824733/cyclic-triple-residual-replay-reviewed.zip) contains the equations, proof notes, selected replays and a short history. The SHA-256 of the reviewed archive is `feb16e80fb2dafe28e3aa8da8e7e2129342dfec24b881b181e4a89f426dc32ac`.

## Branch history through the audit

Eight branch heads were visible on the fork. The active `codex/cyclic-residual-currents` history through `82f4ea48` contains 81 commits touching `research/cyclic-triple-residual`. Of these, 80 predate the post and one follows it. On `codex/backup-cyclic-before-upstream-6cb048d`, all 58 commits touching that path have matching checkpoint subjects in the active history. All 374 top-level file or subtree entries in the backup target directory match the active tree by Git object ID, including subdirectory contents. The six other visible branches have no commit touching this research path. They include tutorial work, cycle-three, a different holdout, and the fork's main branch. The original rebase review also records preservation of 401 research files across the broader rebase. [Backup tree](https://github.com/hodgepodgeconjecture/sextics/tree/710d7a4c26180c21f4ceeabb743b2ffa71a34458/research/cyclic-triple-residual) · [Audited active tree](https://github.com/hodgepodgeconjecture/sextics/tree/82f4ea48fd4eefea56daa199407730473de34972/research/cyclic-triple-residual) · [Rebase review](upstream-four-plus-two-review.md)

This inventory covers the fork's visible branch history and the reviewed archive. Ideas confined to the earlier conversation or never committed are outside that inventory. The roadmap in the repository preserves the larger goal of finding a supported class and checking exact membership of the protected target before formalization. [Roadmap](ROADMAP_2026-12-02.md)

## Coverage by line of work

| Line of work | What readers received | Where the rest of the analysis lives |
| --- | --- | --- |
| Denominator equations | The comment gives the 62 quadrics, dimension bound, low-degree field exclusions and finite section. The ZIP includes the integer equations, generator, dyadic arguments, first octic lift, and replay of the earlier degree bound. | The branch also records the numerical search, fixed-denominator linear check, sparse supports, and first-order obstructions at the Fermat fiber. [Octic notes](first-octic-direction.md) |
| Conics, cubics and secants | The comment gives the census of 28,782 plane conics over the prime field at 13 and the second-order obstruction. The ZIP explains the census by type, the selected cubic, and the monomial and diagonal twisted-cubic results. | Paired-plane germs, exceptional secants and higher-contact branches, the full enumeration programs, and weighted elimination through weight six at the selected cubic have separate records. [Paired planes](paired-plane-conics.md) · [Exceptional secants](exceptional-secants.md) · [Weighted cubic](selected-cubic-weighted.md) |
| Norm-line incidence, boundaries and periods | The comment reports the restriction obstruction on the components meeting the genus-25 germs. The ZIP summarizes the genus-10/25 families, the six-point junction, K3 attachments, and an independent seed. | The full norm-conic/exchange construction, cylinder test, genus-34 and genus-82 normalizations, poles, rational tails, and earlier period witnesses require the branch notes. Global boundary coverage remains open. [Exchange](norm-exchange-current.md) · [Genus 34](norm-boundary-normalization.md) · [Genus 82](norm-remaining-cancellations.md) · [Additional period tests](norm-period-witnesses.md) |
| Integration curve and scalar repair | The ZIP records scalar nonexactness, the deep local coefficient at 13, and the residual problem with three current components. | The degree-720 integration curve, discriminant algebra, Kummer character separation, finite and infinite ends, primitive denominator bound and exceptional repair branches have individual proofs. [Curve](algebraic-curve-model.md) · [Finite algebra](finite-curve-algebra.md) · [Scalar obstruction](scalar-repair-nonexactness.md) |
| Partial current, global trace and framed currents | The ZIP mentions the covariant Hessian projection and the conditional critical trace. | The explicit partial primitive, its ten Lean-checked identities, the connected cubic frame cover, the degree-nine exclusion for a specified polynomial current, and the unsuccessful global critical elimination are independently reusable. [Partial primitive](discriminant-free-current.md) · [Lean replay](formal-partial-current.md) · [Frame cover](frame-cover-connectivity.md) · [Degree-nine test](frame-degree7-obstruction.md) · [Critical computation](critical-elimination.md) |
| Other geometric supports | The post concentrates on the conic and norm-line constructions. | Ten polar divisors exclude the entire 41-dimensional target sector. Separate arguments exclude specified unions of pole divisors and the ruled cusp divisor. At 108 special lines a nonzero infinitesimal normal pairing fails to give a surface component. [Ten polars](polar-sector-obstruction.md) · [Pole unions](branch-support-obstruction.md) · [Ruled cusp](cuspidal-divisor-character.md) · [108 lines](special-line-obstruction.md) |
| Exact target membership | The ZIP explains why a nonzero vector in the 41-dimensional character sector is insufficient and states the common-numerator test. | The roadmap requires a supported class, an exact image-membership computation for the specific source, and the protected Lean statement. [Roadmap](ROADMAP_2026-12-02.md) |

## Results that came after the comment

Checkpoint `82f4ea48` closed mixed-character degree seven, raising the unrestricted lower bound to eight. It also reduced the finite invariant octic section to two possible dyadic residue lines and found 65 necessary quadrics after specializing to the indicated Jacobian slice. These discoveries supersede the comment's sentence that a mixed-character septic remains possible. [Proof and replay](unrestricted-septic-and-octic-section.md)

The subsequent calculation reduces the two residue lines to two projective center residues. [Two-residue calculation](octic-two-residue-points.md)

## Target-directory checkpoints

One entry per commit through `82f4ea48`, in chronological order. The final entry postdates the discussion comment.

- [def4c2a0](https://github.com/hodgepodgeconjecture/sextics/commit/def4c2a08e98815c4b306dda108fffc4cc32f6ec) Record cyclic residual source obstruction and cubic connection
- [32019d87](https://github.com/hodgepodgeconjecture/sextics/commit/32019d872e9d6397f7fc36964579ad5770554c8a) Simplify the cyclic source and audit the source-zero infinity chart
- [3e4c4e78](https://github.com/hodgepodgeconjecture/sextics/commit/3e4c4e7892fb2db039d7cb0db350f4a934faf39b) Remove the cyclic residue component by exact source transport
- [0a0a351c](https://github.com/hodgepodgeconjecture/sextics/commit/0a0a351c01c47e93ebe6b31d0b45c2c460993f4f) Certify the cubic reduction and screen combined scalar currents
- [5aed8e73](https://github.com/hodgepodgeconjecture/sextics/commit/5aed8e7339b734a5ad922c4a17a5dc6fd8e730f1) Reassess the cyclic residual strategy with exact geometric audits
- [b78d001f](https://github.com/hodgepodgeconjecture/sextics/commit/b78d001f51d681a24003b3735b777d3ed1378f9e) Audit paired cubics against the residual character
- [0911a94a](https://github.com/hodgepodgeconjecture/sextics/commit/0911a94aeeb41fcd1aaa9f402c486f0fb267e134) Construct a local scalar current and exact discriminant-pole subtraction
- [53352019](https://github.com/hodgepodgeconjecture/sextics/commit/53352019c001669aedf6c45a71246c0be0faaeed) Test pole-informed rational lifts of the formal parameter current
- [071e2869](https://github.com/hodgepodgeconjecture/sextics/commit/071e286961f511533d6ed429daa4cf6568df934e) Identify the discriminant-coordinate Jacobian for rational currents
- [321ddb6b](https://github.com/hodgepodgeconjecture/sextics/commit/321ddb6bcdd22a2e6c11ea234c2f03c4f624d9d4) Present the integration curve and transport the exact source
- [a1227847](https://github.com/hodgepodgeconjecture/sextics/commit/a122784770ad721793d4339d1ad62cce179c4dd1) Build the discriminant algebra, source connection and local residue criteria
- [2d85e5a9](https://github.com/hodgepodgeconjecture/sextics/commit/2d85e5a9e433a4dfa02353a4f7b2bfe56600e337) Establish the degree-720 integration curve and audit its boundary
- [632fe57a](https://github.com/hodgepodgeconjecture/sextics/commit/632fe57a20ee5d2bfc13ad8ddddea2530e23f1d6) Reduce the principal-parts pairing to a critical-locus cofactor trace
- [9f991ace](https://github.com/hodgepodgeconjecture/sextics/commit/9f991acea5e49a07d7735171cc7ae2fcac121512) Formulate the ordinary critical trace using low-degree Lagrange equations
- [6d8933fe](https://github.com/hodgepodgeconjecture/sextics/commit/6d8933fed90b25d0405fd4dccc6fe97c7d9f9b9a) Certify and lift an ordinary discriminant critical point
- [74ae59f1](https://github.com/hodgepodgeconjecture/sextics/commit/74ae59f197522f0917cb81cd15649e4bdb474fc3) Record bounded critical-elimination attempts and reproducible solver runner
- [4f95a26f](https://github.com/hodgepodgeconjecture/sextics/commit/4f95a26f5e9c4b67d8ece85e4f2097a72f604a2f) Build reduced critical equations and benchmark sparse F4 elimination
- [7ad55a05](https://github.com/hodgepodgeconjecture/sextics/commit/7ad55a050a8ef7126ad687180c5ed912f0b6de85) Reduce the double-root trace and certify an endpoint boundary exclusion
- [84852585](https://github.com/hodgepodgeconjecture/sextics/commit/84852585cf2486b3f4d1ac296332b534a9efb73e) Check Taylor elimination to five root variables and audit excluded charts
- [aa50377d](https://github.com/hodgepodgeconjecture/sextics/commit/aa50377d7a6d57715c051ccdb9655d475f3d640a) Audit character-preserving descent for the full three-component current
- [f440729a](https://github.com/hodgepodgeconjecture/sextics/commit/f440729a7e8f522e5f4b6c1c864c43f55ee67f56) Test source-matching endpoint motions and derive the tangent repair equation
- [3d9da7e5](https://github.com/hodgepodgeconjecture/sextics/commit/3d9da7e5baa5681f0ca7fa5720659ae84d0c2694) Separate incidence-sheet Kummer characters with a verified simple-zero fiber
- [cc4ab66a](https://github.com/hodgepodgeconjecture/sextics/commit/cc4ab66a049d5b1f3329fb3b05b1be08fd17a311) Resolve 288 constant-cubic boundary branches of the source-motion repair curve
- [a6481e75](https://github.com/hodgepodgeconjecture/sextics/commit/a6481e75fc11b66460801b57bcc319fe1dda5eee) Resolve exceptional constant-cubic repair branches at K=0 and w=0
- [09f0faca](https://github.com/hodgepodgeconjecture/sextics/commit/09f0facaba6dbc5d3e534bc110208101926081e5) Specify a complete global repair test with a proved Riemann-Roch bound
- [303aec60](https://github.com/hodgepodgeconjecture/sextics/commit/303aec60b2abdb8544827230c0457ad8d065aaf9) Record endpoint projection and independently checked modular exactness obstruction
- [f710e259](https://github.com/hodgepodgeconjecture/sextics/commit/f710e259c4b2741e81751a4ede4e16660df3458a) Bound primitive degree and implement a finite local denominator test
- [5bd9a853](https://github.com/hodgepodgeconjecture/sextics/commit/5bd9a853c326ad4927a3fc18ed6c317e6e73cc92) Independently audit the pole bound and restore transverse current freedom
- [f5fa9307](https://github.com/hodgepodgeconjecture/sextics/commit/f5fa930751239740772cf0815c846c5bef630e1c) Complete the deep local test excluding the source-matching scalar repair
- [d1090df6](https://github.com/hodgepodgeconjecture/sextics/commit/d1090df6f9e9d085601cc81bfc72f5f3cf53b7e5) Record cyclic residual roadmap and fixed-cubic full-source model
- [38f6cf29](https://github.com/hodgepodgeconjecture/sextics/commit/38f6cf290393ae34faf99adf645ea28d4ff43018) Construct framed polynomial source reduction and audit projected currents
- [13144619](https://github.com/hodgepodgeconjecture/sextics/commit/13144619a61e8279b9450a83aa7914e8e97844fa) Audit symmetry-filtered nonlinear and rational framed currents
- [0eb2d7ed](https://github.com/hodgepodgeconjecture/sextics/commit/0eb2d7ed6c5c3af18632b8dc0ab636ea32e19155) Construct covering norm conics and audit residual exchange transport
- [2dca4790](https://github.com/hodgepodgeconjecture/sextics/commit/2dca4790f616dab36eeb0ad6e800d048d33283b3) Derive exact exchange source and full two-component current equation
- [32334cda](https://github.com/hodgepodgeconjecture/sextics/commit/32334cdac5b0dc9bf28f458bfcb406e454a6cfc0) Construct exact partial current with discriminant-free remainder
- [7592b4be](https://github.com/hodgepodgeconjecture/sextics/commit/7592b4bee2502839b1d674e4a5c8d5760421bfdb) Certify two support exclusions and audit norm-line cylinders
- [a42602cf](https://github.com/hodgepodgeconjecture/sextics/commit/a42602cfd42cdf9a5d86897884fb0a403c478a7a) Resolve higher-order obstructions at 108 target-sensitive lines
- [7b7dbfc0](https://github.com/hodgepodgeconjecture/sextics/commit/7b7dbfc05d670c4668d691da94801aebe4f6875a) Prove a global pole-support obstruction and kernel-check the partial current
- [64cdda35](https://github.com/hodgepodgeconjecture/sextics/commit/64cdda355c00a713f3106f7966f8aaa86f409018) Exclude the full 41-dimensional sector on ten polar divisors
- [9b03be5f](https://github.com/hodgepodgeconjecture/sextics/commit/9b03be5ff1ce40ee8e5ab79d2e0c91a5a7cf34b3) Construct covariant current operators and exclude the ruled cusp divisor
- [94d7af79](https://github.com/hodgepodgeconjecture/sextics/commit/94d7af79be8f20ec8b55cc9c49bef563b8ff88d3) Prove frame-cover connectivity and certify the degree-nine current obstruction
- [fe4d1aad](https://github.com/hodgepodgeconjecture/sextics/commit/fe4d1aad7a5484e8b4b9a4504ea86499a08b528a) Audit norm-line compactification and resolve generic Fermat boundary models
- [94b7f56c](https://github.com/hodgepodgeconjecture/sextics/commit/94b7f56c43af9cafaa73a34b30c6832938def6c0) Normalize the genus-34 norm-line boundary and audit its generic exchange singularities
- [57687ff0](https://github.com/hodgepodgeconjecture/sextics/commit/57687ff0e4adbbb7ca11f1f18a05f729781b1f1d) Resolve norm-boundary endpoints and compute a nonzero exceptional Hodge residue block
- [ed615668](https://github.com/hodgepodgeconjecture/sextics/commit/ed615668445d7b46a8f32f11771cfd997cf9591d) Repair the rank-36 residue block across all branches of another norm boundary
- [3868e6ea](https://github.com/hodgepodgeconjecture/sextics/commit/3868e6eaf5c01d3996f9108c08525ac5b69ece74) Complete generic cancellation pole audit and normalize the genus-82 boundary
- [5a5d8ea0](https://github.com/hodgepodgeconjecture/sextics/commit/5a5d8ea0add943d41c130400f90219aaaa7d905e) Normalize the genus-four exceptional curve and close its affine pole audit
- [d92c560d](https://github.com/hodgepodgeconjecture/sextics/commit/d92c560d3b620bfba41b605db8e692870fb19ddb) Resolve the finite exceptional pole through a crepant toric bridge
- [8d70cda6](https://github.com/hodgepodgeconjecture/sextics/commit/8d70cda6b08307bafa4fcef981cf075da645c6bd) Close three genus-four endpoints through exact rational tail charts
- [fff90266](https://github.com/hodgepodgeconjecture/sextics/commit/fff90266fb8b0ab53e8606c222f78582d4988686) Close rational-chain ends and construct an exact K3 residue block
- [0c939ce8](https://github.com/hodgepodgeconjecture/sextics/commit/0c939ce861b422913bc3d39d3a4ab1820bf1aef8) Complete K3 parameter ends and audit all new residue forms
- [1d1285ac](https://github.com/hodgepodgeconjecture/sextics/commit/1d1285ac4545b36471dfc3cfd0f13f525c2f88e2) Complete the genus-four parameter curve and audit its new tails
- [f66418a7](https://github.com/hodgepodgeconjecture/sextics/commit/f66418a7116a7601b3f51df0a8fbcbc703c59a6a) Close the genus-four rational tail with exact exchange and pole checks
- [179c3772](https://github.com/hodgepodgeconjecture/sextics/commit/179c3772464250f59fb668ddd8046f866ac52e93) Compute coordinate-line Jacobian and full 23-dimensional target residue test
- [ddad9272](https://github.com/hodgepodgeconjecture/sextics/commit/ddad9272a53c94fcc5a481edc190b9b00eab2871) Complete finite coordinate-line nodes and resolve the good V-zero crossing
- [bd4424aa](https://github.com/hodgepodgeconjecture/sextics/commit/bd4424aa148a3b5def309212d3ec6ee08f84f1aa) research: close good coordinate endpoint and sharpen residue criterion
- [1eb42d8f](https://github.com/hodgepodgeconjecture/sextics/commit/1eb42d8f61e12246a87edda00b701377f70eb7b8) research: resolve the bad coordinate endpoint and its rational A2 family
- [2d329fa4](https://github.com/hodgepodgeconjecture/sextics/commit/2d329fa40a9390296294532110fa8755c69fd01c) research: identify infinity K3 surfaces and exclude their target character
- [140e4515](https://github.com/hodgepodgeconjecture/sextics/commit/140e45153c9ae04d79e8069bfd44f7a86a19ec1d) Complete coordinate-infinity K3 attachments and review upstream cohomology tools
- [d62f9d18](https://github.com/hodgepodgeconjecture/sextics/commit/d62f9d188dc7c6004b12e86c6a7574577193ad86) Record a target-specific roadmap with decisive geometry and formalization gates
- [e4dfaa61](https://github.com/hodgepodgeconjecture/sextics/commit/e4dfaa61bc09fbac5a83ad035ef1930300a15994) Audit global norm families and the obstructed selected-cubic target pairing
- [22d50bfd](https://github.com/hodgepodgeconjecture/sextics/commit/22d50bfd789f5f5fcef926a998131c2c0cce6b6f) Normalize new norm families and identify the five-dimensional boundary character block
- [f3bd1975](https://github.com/hodgepodgeconjecture/sextics/commit/f3bd1975b61da6a07a8f1679a26c4433968d6853) research: audit shared junction charts and elliptic boundary
- [f548e3a8](https://github.com/hodgepodgeconjecture/sextics/commit/f548e3a888666a4e98d5eee4620fff40cd3402b3) research: match four genus-ten sheets and the rational bridges at the junction origin
- [b12da233](https://github.com/hodgepodgeconjecture/sextics/commit/b12da2330ba5537ffbef9cc7bb2f5b09416f5333) Eliminate weighted mixed-cubic deformations through weight six
- [790bf233](https://github.com/hodgepodgeconjecture/sextics/commit/790bf233980710d4835920855fab8b203ce19988) Screen selected orbit conics and test a target-sensitive nodal pair
- [ac2d368c](https://github.com/hodgepodgeconjecture/sextics/commit/ac2d368ccf69ba6e4651415d6b20c972b5123333) Compute full conic germs at 72 off-axis paired-plane seeds
- [47f71828](https://github.com/hodgepodgeconjecture/sextics/commit/47f71828d12ea67d30ac22855c008d59340da003) Complete the F13 smooth-conic source census and geometric monomial rank test
- [a5943481](https://github.com/hodgepodgeconjecture/sextics/commit/a594348122d070cf42b8fe3c761cf2e953e189aa) Complete split and conjugate conic pairing tests and lift the rank-four obstruction
- [2d7b587b](https://github.com/hodgepodgeconjecture/sextics/commit/2d7b587becbb8976c4c160e2067c669aa2acc9e8) Complete the plane-conic census at 13 and obstruct generic moving secants
- [a9843041](https://github.com/hodgepodgeconjecture/sextics/commit/a9843041dd695d7e77371dee681737aaf53db9c8) Lift exceptional secants and classify smooth coordinate-monomial curves of degree at least three
- [44f524a0](https://github.com/hodgepodgeconjecture/sextics/commit/44f524a00b76ef5e4de674b7963af2e6ae95e60e) Classify moving diagonal twisted cubics at 13 and cut all exceptional tangent cones
- [660cca18](https://github.com/hodgepodgeconjecture/sextics/commit/660cca18280c82b3368866bd8a5c7b5d9d7790a7) Determine the restriction of global two-forms on the genus-25 norm components
- [f861bc27](https://github.com/hodgepodgeconjecture/sextics/commit/f861bc27968b015bb65f4d7f445178ef7b0b3b29) Extend the period test to earlier Fermat-line, tail and K3 charts
- [e52a6ab4](https://github.com/hodgepodgeconjecture/sextics/commit/e52a6ab4553aba2fdedbbf6f952f5fc7abff6e99) Prove an unrestricted degree-seven lower bound on support for the protected source
- [06054111](https://github.com/hodgepodgeconjecture/sextics/commit/060541119fba96680b4864d390653569c5df0179) Isolate the first octic denominator class and exclude all degree-seven characters
- [b63a998d](https://github.com/hodgepodgeconjecture/sextics/commit/b63a998d404772c860742e696d8e5139fd315964) Export exact invariant octic equations and test the full numerator space
- [47e65ea5](https://github.com/hodgepodgeconjecture/sextics/commit/47e65ea51936d9b0c4db3f36354d150dd663bad7) Bound the complex octic locus and exclude all fields of degree at most three
- [d10f6eac](https://github.com/hodgepodgeconjecture/sextics/commit/d10f6eac7da1c33acfdfd41150d1459419b69384) Exclude geometric fibers over 56 dyadic center classes and a rational pencil
- [d440e613](https://github.com/hodgepodgeconjecture/sextics/commit/d440e61384fbf7eac05810b1c9e00dee8ba2199f) Exclude a full geometric projection line in the invariant octic locus
- [82f4ea48](https://github.com/hodgepodgeconjecture/sextics/commit/82f4ea48fd4eefea56daa199407730473de34972) Exclude all degree-seven denominators and constrain the invariant octic section

