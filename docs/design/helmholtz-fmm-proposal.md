# Helmholtz-family FMM in 3D: design proposal

Draft 0.8, 2026-10-26: the plan of record since its sign-off that day (D0), amended by
sign-off since (Appendix A). It was written as a proposal for review, and no convention
changes. It turns the design discussion of 2026-10-20 (the wideband literature,
the fit with this repository, the expected values of p, the practical record of the
Gumerov–Duraiswami scheme) into an architecture, a list of risks, a validation plan and a
phased plan with gates. Section 12 lists the decisions the proposal needs from the user.
Appendix A keeps the revision history; Appendix B describes the numerical check behind
Section 3.6 and contains the seed script for spike S6.

What draft 0.8 changes, after a review of draft 0.7 against RLST 0.12 (released 2026-10-26;
the FFTW rework shipped in 0.11.0 on 2026-10-25):

- **Phase HR's RLST part is done (Sections 6.7 and 10).** RLST 0.11.0 implements every task
  tetraleaf needed: CHR.1 is complete, D14 closed, R19 retired. What remains is tetraleaf's own
  adoption: the pin move (CHR.2), the wrapper (CHR.3) and the machines' FFTW (CHR.4).
- **CHR.2 rewritten and moved to the front.** RLST 0.12 removes `rlst::simd`, which
  green-kernels uses, so the `[patch]` for green-kernels stays on 0.10.2; octree's own pin
  moves with the workspace's; the lock-file condition becomes a `cargo tree -e normal` check.
  CHR.2 is the first implementation task, before CH2.0, so that D9's Laplace baseline is
  measured once. New risks R21 (the pin move) and R22 (system FFTW).
- **New early task CHR.4**: the FFTW builds of the machines of record (both precisions,
  version, SIMD) and RLST's own FFTW tests on them, before S9.
- **One FFTW back end (Section 6.7).** RLST has only `fftw_system`; tetraleaf's `fftw` feature
  forwards to it. D13 is withdrawn: RLST ≥ 0.11 has no `fftw_mkl`.
- **Interleaved scratch, not split plans, for the φ step (Sections 3.3 and 6.7).** RLST's
  measurements put split plans at 1.5–2.8× the interleaved time on a SIMD build of FFTW; the
  zero-padding scatter of the φ step writes interleaved scratch at no extra cost.
- **Rank invariance with FFTW (Sections 6.6 and 6.7, R15).** Its preconditions are stated
  (the same FFTW build, SIMD support and wisdom on every rank); plan fingerprints are
  compared across ranks at build, and tetraleaf uses no wisdom.
- **S9 on RLST 0.12 (CH0.9)**, outside the workspace, at the real batch of 2P − 1 rings and
  padded to 2P, on all three machines; Homebrew's FFTW on the M3 Max has no SIMD (D7).
- Smaller corrections are listed in Appendix A.

The review of draft 0.7 read the repositories only (RLST at `v0.12.0`, tetraleaf's `main`,
green-kernels' pinned rev) and compiled nothing. Every compilation and test it could not
run is scheduled in CHR.2, CHR.4, CH0.9 and CHR.3, the first two as the first
implementation tasks (Section 10).

> `docs/CONVENTIONS.md` takes precedence over this document. The Helmholtz quantities need
> a new CONVENTIONS section (proposed in Section 4 as §3.15); §3.1–§3.14 are not touched.

Recommendation in one paragraph: treat Yukawa, real-k Helmholtz and complex-k Helmholtz as
one kernel family, e^{ik|x−y|}/(4π|x−y|) with Im k ≥ 0, and build it as a separate
`HelmholtzOperator` behind the existing level-batched `FmmOperator` interface. Use the
skeleton of Gumerov and Duraiswami (2009): expansions in spherical Bessel and Hankel
functions times real **orthonormal** spherical harmonics on every level, and M2M and L2L by
rotation, coaxial translation and rotation back (RCR) on every level, real operators for
real k. On levels whose boxes span several wavelengths, the M2L converts each box once to
far-field signatures, translates diagonally and converts back, for the offset classes where
a rounding bound shows the diagonal form stable and faster; the nearest classes stay on
RCR. On the low-frequency levels the host tuner picks the M2L among Rotation, the
table-based strategies (small p only) and an exponential (plane-wave) M2L that generalises
Phase 6 T13. Yukawa runs on a real path with pruning of the coarse levels. Leaves stay a
fraction of a wavelength wide. Share the octree, `tetraleaf-plan`, the evaluator, the
distribution and the build and benchmark infrastructure; share the host drivers with Laplace
through monomorphised generics where the rule of Section 2 holds, first for Yukawa. Build
RCR on every level first, since it is correct at any kD; then the exponential M2L, which
carries most of the far-field work below kD ≈ 10³; then the high-frequency levels. FFTW
stays an optional back end that no phase depends on.

## 1. Purpose, scope and non-goals

### 1.1 The kernel family

All three cases are G_k(x, y) = e^{ik|x−y|}/(4π|x−y|) with Im k ≥ 0 and k ≠ 0 (k = 0 is
the Laplace FMM):

| Case | k | Kernel behaviour | Arithmetic |
| --- | --- | --- | --- |
| Modified Helmholtz (Yukawa) | k = iκ, κ > 0 | e^{−κr}/(4πr), decaying, no oscillation | real (real charges) |
| Helmholtz, real wavenumber | k > 0 | oscillatory, no decay | complex locals; real M2M and L2L |
| Helmholtz, complex wavenumber | Re k > 0, Im k > 0 | oscillatory and decaying | complex |

What decides the algorithm on a level l is not k but two dimensionless numbers, with a_l
the radius of the circumsphere of a box (a_l = (√3/2) w_l for box width w_l):

- **κ_r(l) = Re k · a_l**, the oscillation across a box. It sets p_l (Section 3.5) and,
  through the rounding bound of Section 3.6, which offset classes may use the diagonal form.
- **κ_i(l) = Im k · a_l**, the decay across a box. Where the decay over the shortest
  V-list distance makes the far field of a level negligible, that level is pruned
  (Section 5.5).

### 1.2 In scope

- Charges, potentials and gradients first, with **complex charges first-class** on every
  path (Section 3.3): a boundary-element iterate is complex for real and complex k alike.
  Dipoles (for Burton–Miller and double-layer operators) through the source-type interface
  of C6.4 once it exists for Laplace.
- Several charge vectors (CONVENTIONS §3.13, C6.3).
- f64 first; f32 only where Section 6.5 and spike S6 show it holds.
- The host path, then the device path, then the distributed path, in that order
  (Section 10), as for Laplace.

### 1.3 Non-goals

- Directional methods (Engquist–Ying, Messner–Schanz–Darve, Börm–Melenk), DMK and
  kernel-independent schemes. These were considered and excluded in the discussion;
  Section 11 records why.
- Maxwell, layered media, periodic boundary conditions.
- Any change to a Laplace kernel, table, layout or default. The one additive change that
  Section 3.7 may need, a maximum leaf width in `tetraleaf-octree` that defaults to none, leaves
  Laplace's trees as they are.
- High-frequency levels in f32, unless spike S6 shows offset classes stable in f32. Since
  Metal and WGSL have no f64 (constraint 8), this means no high-frequency Helmholtz on
  Metal: the M3 Max runs the Helmholtz host path and low-frequency device configurations
  only (decision D3). Amended at CH0.6: S6 found every class stable in f32 for real k at
  ε ≥ 10⁻⁴ from k a ≈ 45 (10⁻³ from k a ≈ 8); D3 (signed off 2026-11-06) allows them per
  class by the bound of Section 3.6. Amended at CH7.7: the Helmholtz device path runs in f32 on
  CUDA and Metal at ε ≥ 10⁻⁴, high-frequency levels included, so Metal runs the Helmholtz FMM at
  those tolerances.
- A dependency on FFTW in any default build, or on the critical path of any phase.

### 1.4 Guiding principle

Performance wins over a unified code base. That does not exclude shared generic code:
Rust monomorphises generics, so a generic parameter costs nothing at run time by itself, and
`LaplaceOperator` already dispatches its strategy at run time, per translation (the
`Families` enum inside `Tables`, matched in `m2l_at`) and per level call (the optional
plane-wave kernels), at measured cost. What can cost performance is how shared
code is written: strides that become runtime values in inner loops, kernel arithmetic that
no longer inlines into a `#[target_feature]` function, a changed order of operations, or
dispatch per coefficient or per sample. So code is shared when it passes the rule of
Section 2 (constraint 1), checked by measurement, and Helmholtz gets its own code where it
does not.

## 2. Constraints from the existing code

These follow from `docs/design/laplace-fmm-plan.md`, CONVENTIONS and `CLAUDE.md`, and the
proposal keeps every one of them.

1. **Laplace protected by a measurable rule.** Code shared with Laplace, including Laplace
   code made generic for Helmholtz, is allowed when all four conditions hold:
   1. **No new runtime dispatch below the level call.** Kernel choices are type parameters,
      associated constants or const generics, resolved at compile time; strides and plane
      counts in inner loops stay compile-time constants for Laplace.
   2. **Laplace's layouts and table formats unchanged**: CONVENTIONS §3.6, §3.7 and
      §3.12–§3.14 and the on-disk table cache.
   3. **Laplace's outputs bit for bit unchanged**, checked by the existing fixtures and the
      bit-identity tests across threads, overlap and ranks.
   4. **Laplace's benchmarks within noise** on the machines of record (the M6, locust and
      Kathleen; the M6 replaced the M3 Max on 2026-10-31, D9): the Phase 3S throughput
      gate of C3S.4 (at least 90 % of the spike), the device gates, and the cost constants
      of the tuner and of node-m2l.md. "Within noise" is defined by repeating the baseline
      on each machine (decision D9).

   The pull request that introduces shared code shows all four. If one fails, the Helmholtz
   side gets its own copy instead, and the Laplace code is left as it was.
2. **Determinism and rank invariance.** The output on P ranks is bit for bit the one-rank
   output over the union of the points, at every thread count and overlap setting, as for
   Laplace (laplace-fmm-plan §5.4).
3. **The level-batched interface.** Helmholtz implements
   `tetraleaf_plan::operator::FmmOperator`. `Value` stays a real scalar; complex quantities
   are stored as real planes. `multipole_size(level)` and `local_size(level)` already may
   vary by level, which a level-dependent p_l needs, and may differ from each other, which
   real multipoles with complex locals need (Section 3.3).
4. **No complex type on the device** (laplace-fmm-plan §6.3). Every device kernel works on
   real scalars.
5. **Tables in f64 on the host**, rounded when stored (§6.2), in the versioned cache of
   `tetraleaf-tables`.
6. **Every fast path is tested against a slower trusted path**: direct sums, addition
   theorems, reference operators in `tetraleaf-ref`.
7. **Table memory is a node budget** ([node-m2l.md](node-m2l.md)): the strategy rule sees
   the tables of a rank and of all the ranks of a node. With level-dependent tables and
   signature scratch this budget becomes the binding constraint (Section 7).
8. **Precision is a capability** (§6.2): no f64 on Metal or WGSL; f64 on CUDA and the CPU
   runtime.
9. **Decisions from data-independent inputs.** Every per-level and per-class decision (p_l,
   the regime, the M2L of an offset class, pruning, the FFT grid) is a function of k, the
   global tree geometry, the tolerance and the calibration tables only, never of the charges
   or of a rank's share of the boxes. Every rank then makes the same decisions, and
   constraint 2 can hold. The execution split of a level call (how its boxes are cut into
   tasks) may read the thread count and the boxes a rank computes, provided no bit of the
   output depends on it (amended at H6.G; CH6.2f's question 1, signed off 2026-11-08).

## 3. Mathematical framework

### 3.1 Expansions

With real orthonormal spherical harmonics Y_n^m (m = −n..n), spherical Bessel functions
j_n and spherical Hankel functions of the first kind h_n = h_n^{(1)}:

```math
\frac{e^{ik|\mathbf{x}-\mathbf{y}|}}{4\pi|\mathbf{x}-\mathbf{y}|}
= ik \sum_{n=0}^{\infty} j_n(k r_<)\, h_n(k r_>) \sum_{m=-n}^{n} Y_n^m(\hat{\mathbf{y}})\, Y_n^m(\hat{\mathbf{x}})
```

for |y| = r_< < r_> = |x| about a common centre. A multipole expansion of box b is
4π ik Σ M_nm h_n(kρ) Y_n^m(ρ̂) about its centre, a local expansion Σ L_nm j_n(kρ) Y_n^m(ρ̂),
both of φ̃ = 4πφ. The factor 1/(4π) is applied once, by `tetraleaf-exec`, at the output; the
factor 4π ik by the three operators where a far-field contribution crosses from a singular
to a regular representation, M2L, M2P and P2L, so the locals carry it
(L_nm = 4π ik Σ q h_n Y_n^m) and the multipoles do not (CONVENTIONS §3.15, "Where the
factors go"; amended at CH1.3d2).

**Which quantities are real.** For real k, j_n is real and h_n is not:

- P2M (j_n) and L2P (j_n) are real operators; P2L and M2P (h_n) are complex.
- The coaxial (R|R) coefficients re-expand j_n(k|r − t|) Y_n^m(r − t) about the origin. For
  real k this is a real function, expanded in the real basis j_{n′}(kr) Y_{n′}^{m′}(r̂), so
  the coefficients are real. For |r| > |t|, (S|S) = (R|R) (Gumerov and Duraiswami 2003). So
  M2M and L2L are real operators for real k, as the rotations are (Section 3.2). Only the
  (S|R) coefficients of the M2L, which carry h_l(kt), are complex.
- With real charges and real k the multipoles therefore stay real through the whole upward
  pass; the locals are complex. With complex charges, M2M and L2L act on the two planes of
  an expansion as a real operator on two columns.
- For complex k every operator is complex.

For Yukawa, k = iκ: j_n(iz) and h_n(iz) are i^n and i^{−n} times real multiples of the
modified spherical Bessel functions i_n(z) and k_n(z), so in the product of the series the
powers of i cancel per degree. Absorbing them into the scaling makes every coefficient and
every table real. The constants are part of §3.15 (Section 4).

### 3.2 Why an orthonormal basis, not the Laplace basis

The Laplace basis of CONVENTIONS §3.3 is Racah-normalised: Rₙᵐ = rⁿ Pₙᵐ e^{imφ}/(n + m)!
and Iₙᵐ = (n − m)! Pₙᵐ e^{imφ}/r^{n+1}. Against orthonormal harmonics, its scale factors
within one degree span √((n!)²/(2n)!) ≈ 2^{−n}, so the entries of a rotation block in the
Racah basis span (2n)!/(n!)² ≈ 4ⁿ: about 10⁵⁹ at n = 100, 10¹⁷⁹ at n = 300 and beyond the
f64 range near n ≈ 515. Its regular harmonics of order m = n at unit scaled radius fall
like 1/(2ⁿ n!), below 10^{−307} near n = 150. The high-frequency levels need degrees of 100
to 700 (Section 3.5). An orthonormal basis keeps every coefficient and every rotation block
of order one: N Dⁿ N⁻¹ is orthogonal (CONVENTIONS §3.8).

What carries over: at low degree the orthonormal blocks are the existing blocks conjugated
by N, so `tetraleaf_math::rotation::blocks` serves as the reference and as the generator up
to the degree where the conjugation stays accurate (spike S1, Section 10). Above it, the
blocks come from a recursion that is stable at large degree (Section 8, R1).

### 3.3 Storage

- **Complex expansions**: the locals whenever Re k ≠ 0, the multipoles for complex k, and
  every expansion of complex charges. Two real planes per box, real part then imaginary
  part, each in the index layout idx(n, m) = n² + n + m of CONVENTIONS §3.6, so
  2(p_l + 1)² reals per charge vector. Split planes, not interleaved pairs: a real operator
  (a rotation block, and for real k the M2M and L2L coaxial steps) then acts on both planes
  as two columns of one product, and the device GEMM sees real matrices (Section 6.5).
- **Real expansions**: Yukawa with real charges, multipoles and locals; real k with real
  charges, multipoles only. (p_l + 1)² reals. For real k with real charges,
  `multipole_size` is (p_l + 1)² m and `local_size` is 2(p_l + 1)² m.
- **Complex charges.** One complex charge vector arrives as two real input planes
  (q_r, q_i) and forms **one** complex expansion at P2M, never two, so it costs the storage
  of one complex expansion. Outputs are split planes as well: two reals of potential and six
  of gradient per target and vector. On the Yukawa path a complex charge vector is two real
  vectors, which is the same storage. The layouts are §3.15 item 9 (Section 4).
- **Several charge vectors**: as §3.13, m expansions one after the other.
- **Signatures**, on levels that use the diagonal form: complex samples on a (θ, φ) grid
  (Section 5.4), scratch of one level call, each box in its own aligned buffer
  (Section 6.7). On the host they are interleaved complex values whatever the φ back end,
  the storage FFTW's SIMD codelets need (Section 6.7); expansions stay in split planes, and
  the scatter and gather of the φ step convert between the two. The device keeps split
  planes (Section 6.5). At about 7.8 times the coefficients of a box they are the largest transient
  allocation (Section 7); the level call keeps the source signatures and processes the
  target accumulators in chunks under the node budget (Section 5.4).

### 3.4 Scaling

Each level uses a scale s_l and scaled radial functions so that the scaled coefficients and
the radial functions stay of moderate size at every degree used on that level. The model
is FMM3D's, on the circumradius: s_l = min(|k| a_l, 1) with a_l = √3 r_l the circumradius
(r_l the half-width), multipoles divided and locals multiplied by s_lⁿ, and for Im k > 0 a
per-box damping factor e^{∓β_l}, β_l = Im(k) a_l, on the stored multipoles and locals, so
that every leaf operator applies only non-positive exponents (CONVENTIONS §3.15, "Radial
functions and scaling"; amended at CH1.3d2). On a tree each level works in the units of its
own boxes, k̂_l = k r_l (CONVENTIONS §3.15, "Level units"). At low frequency the scaled j_n
still carry 1/(2n + 1)!!, about 10^{−101} at n = 60: harmless in f64, not in f32.

For Yukawa above κ r_l ≈ 1 the power scaling does not control i_n and k_n, which grow and
decay like e^{±κρ}. The radial functions are therefore stored with the exponential factor
removed (e^{−κρ} i_n and e^{κρ} k_n, as in FMM-Yukawa), on every level and for every kind
of k (the factor is 1 for real k), and the translation tables carry it in their stored
normalisation. No double factorial is absorbed into the basis (spike S3; CONVENTIONS §3.15;
amended at CH1.3d2).

Test consequence: as k → 0 on a fixed tree, the scaled Helmholtz coefficients converge to
the scaled Laplace coefficients of §3.7 under a fixed diagonal map (the orthonormal–Racah
factors and the double factorials). The limit is asymptotic, not exact: the real parts
converge with corrections of order (k a)², and the imaginary part of the degree-0 term is
of order k a (it comes from j_0 in h_0 = j_0 + i y_0; for degree n it is of order
(k a)^{2n+1}). With tolerances that scale accordingly it is a cheap oracle for every
operator at low frequency (Section 9).

### 3.5 Truncation

On the high-frequency levels p is set by the box size in wavelengths, not by the accuracy:
an expansion about a box centre has to resolve the field's angular variation over the
circumsphere, and j_n(kρ) is negligible only once n exceeds kρ plus a transition zone of
width about (kρ)^{1/3}. Gumerov and Duraiswami (2009, eq. 18) choose, with δ = 2:

```math
p_{hi} = ka + \left(\tfrac{3}{2}\ln\tfrac{1}{\varepsilon}\right)^{2/3} (ka)^{1/3}, \qquad
p_{lo} = 1 - \frac{\ln\!\left(\varepsilon\,(1-\delta^{-1})^{3/2}\right)}{\ln\delta}, \qquad
P = \left(p_{lo}^4 + p_{hi}^4\right)^{1/4}
```

where P is a truncation number (degrees 0..P − 1); the degree in this repository's
convention is p = ⌈P⌉ − 1. Their 2007 technical report (eq. 25, as its PDF's text layer
gives it) has ½(3 ln 1/ε)^{2/3} in place of (3/2 ln 1/ε)^{2/3}, a transition term 1.26×
smaller; the formula here is kept, since only the uncalibrated rule uses it (amended at
CH0.6, spikes/diagonal/SPIKE_REPORT.md §6). Their bound is conservative (a prescribed 10⁻⁴ gave about 10⁻⁶
in their runs), and its floor p_lo is far above what this library's Phase 3 calibration
needs for Laplace (degree 12 for 10⁻⁶ in φ). The calibrated Helmholtz plateau (below) is 15
at 10⁻⁶ with φ and ∇φ both within ε/2, consistent with Laplace: the gradient sets the
degree.

So p_l is calibrated empirically, as in C3.4, as a function of (k a_l, ε) and the operator,
not per kD band: levels at kD and at 2kD then share one calibration (on Yukawa the term below
also reads κ a₀, which scales with κD, and on complex k the complex-k term reads Im(k) a₀; amended
at CH5.1b). On Yukawa the rule also
reads κ a₀, κ times the domain's circumradius ((√3/2) κD). The default rule takes the
plateau at ε_l = ε min(1, e^{0.10 κ a_l} / max(1, 0.5 κ a₀)), still a function of k, the domain
and ε only (constraint 9), and the FMM's level scans bind over the pair evidence (amended at
CH2.3d1, `tetraleaf-validate/results/helmholtz-ch2-3d1.md`, with e^{0.15 κ a_l}; amended at CH2.3d2,
`tetraleaf-validate/results/helmholtz-ch2-3d2.md`: the default, with the damping's constant lowered
to 0.10 to keep the constant density's worst box within Section 9.1's bound at κD 300–500). The term was
calibrated with RCR's M2L on every level (CH2.3d1, CH2.3d2), before Auto took the exponential M2L on
Yukawa (CH2.1d3b). What it compensates was measured at CH2.3f1 on W1@16's constant density
(`tetraleaf-validate/results/helmholtz-ch2-3f1.md`; amended at CH2.3f1, replacing the field-norm
explanation stated at CH2.3d1 and qualified at H2.G):
- mostly the error of the truncated (S|R) M2L under damping (RCR's, and Batched's and Dense's, which apply
  the same translation). Relative to the part of the field a level translates it grows with κ a_l: at
  κD = 1000 RCR on the plateau errs by 2–14× that whole part, while the exponential M2L at the same degree
  meets ε and Section 9.1's bound at every ε (also `helmholtz-ch2-1d2.md` §2, `helmholtz-ch2-5.md` §4);
- at κD 100–300, a residual the waves share (396 ε at κD = 300 and 10⁻⁶; three degrees more on the binding
  level mend it), which these runs do not assign between the degree-p expansions' truncation under damping
  and the field norm, which damping shrinks by about κ a₀. At κD ≥ 500 the field norm is not the binding
  cause.

The term stays the default under the M2L Auto runs: with it every worst tree of CH2.3d2 is within ε and the
bound on AVX-512, AVX2 and NEON (at most 37.5 ε), where Auto on the plateau misses by up to 2,648 ε (amended
at CH2.3f1). It is needed for ∇φ; φ alone meets ε and the bound on the plateau there, so a build without gradients
takes the plateau (amended at CH2.3h: group D's D-1, `tetraleaf-validate/results/helmholtz-group-d.md` §3). a₀ is
the circumradius of the FMM's domain, not of the points, so a larger named domain tightens the degrees
(CH2.3d2 §7). On a tree sparser than the term's calibration (mean source points per occupied leaf n̄ below n_c = 3.3, the
least of the calibration trees') the term's scale is multiplied by (n_c / n̄)^{2.5}, n̄ all-reduced as the spacing clause of
Section 5.5 reads it (constraint 9): at 2 points per leaf W1's deepest M2L level lies at κ a 2–7, where the constant density's
∇φ missed the bound by up to 6× at κD = 1000; trees at n̄ ≥ 3.3, the defaults' leaves among them, keep every bit (amended at
CH2.3i, `tetraleaf-validate/results/helmholtz-ch2-3i.md`; there W1@2 at κD = 1000 and 10⁻⁸ stays at 1.26 ε, the exponential
M2L's range at 10⁻⁸, a limit of the defaults). The factor applies only to a tree read as a surface: one whose occupied boxes,
counted exactly over the ranks, grow by less than 6 per level at its deepest level from 3 down that holds at least 4 points per
box (a surface grows by about 4, a volume by 8); W3's sparse trees met ε and the bound without it (amended at CH2.3k,
`tetraleaf-validate/results/helmholtz-ch2-3k.md`; there complex k on W1 at 2 points per leaf, kD = 30 + 1000i and 10⁻⁸, misses at
3.14 ε by the same floor of the exponential M2L). Yukawa's floor is mended by Auto's choice of M2L (Section 6, amended at CH2.3j):
W1@2 at κD = 1000 and 10⁻⁸ reads 0.31 ε; complex k's stays a limit (CH6.1j). Spike S7 produces the
first tables under realistic geometry; CH2.3, CH3.3 and CH4.3 confirm them in the full FMM.
Calibration matters twice: it lowers the cost of the low-frequency levels, and on
high-frequency levels a smaller P shortens the transfer functions and widens the range in
which the diagonal form is stable (Section 3.6).

Example, kD = 500 (D the side of the root cube, about 80 wavelengths), ε = 10⁻⁶, by the
formula above (before calibration):

| Level | Box width | k a_l | p_l | coefficients (complex) |
| --- | --- | --- | --- | --- |
| 2 | 19.9 λ | 108 | 144 | 21,025 |
| 3 | 9.9 λ | 54 | 82 | 6,889 |
| 4 | 5.0 λ | 27 | 50 | 2,601 |
| 5 | 2.5 λ | 13.5 | 33 | 1,156 |
| 6 | 1.2 λ | 6.8 | 25 | 676 |
| 7 | 0.6 λ | 3.4 | 23 | 576 |
| 8 | 0.3 λ | 1.7 | 22 | 529 (formula floor) |

The tree as built stops a level earlier: with c_leaf = 1 (D11) W1 at kD = 500 has every leaf
on level 7, as Section 7 assumes (H3 gate §3.1); the row of level 8 is the formula's value
only.

Top level (level 2) against kD, at ε = 10⁻⁴ / 10⁻⁶ / 10⁻⁸:

| kD | D in λ | p_2 |
| --- | --- | --- |
| 50 | 8 | 24 / 30 / 35 |
| 100 | 16 | 37 / 43 / 48 |
| 200 | 32 | 63 / 69 / 75 |
| 500 | 80 | 135 / 144 / 151 |
| 1000 | 159 | 251 / 261 / 271 |
| 3000 | 477 | 699 / 714 / 728 |

Doubling kD moves the whole table up one level.

**Calibrated (H3, CH3.3; amended at H3.G; the high-frequency branch amended at CH4.3c2,
CH4.3c3 and CH4.8b).** The
full FMM's rule, `DegreeRule::CALIBRATED` of `tetraleaf_exec::helmholtz`, with L = log₁₀(1/ε)
and x = Re(k) a:

```math
p(x, \varepsilon) = \max\!\left(\lceil 0.30 L^2 + 0.25 L + 2.60 \rceil,\;
\left\lceil \min\!\left(x + \max(0, e(\varepsilon))\, x^{1/3} + 2,\;
x + 0.82 (\ln\tfrac{1}{\varepsilon})^{2/3} x^{1/3}\right) \right\rceil + 1\right),
\quad e(\varepsilon) = 2.00 (\ln\tfrac{1}{\varepsilon})^{2/3} - 0.55 L - 4.66
```

(amended at CH5.1b, CH5.4b2 and CH5.5; rewritten to the default as it stands at the H5 gate's second run, the
history in Appendix A) On complex k every level takes the rule at x = Re(k) a and at a tolerance of its own
(`DegreeRule::CALIBRATED`'s complex term `CH5_4B_COMPLEX`, `ComplexDegrees::Scaled`, the default since CH5.4b2):

ε_l = ε min(1, e^{0.10 Im(k) a_l} / S),  S = max(min(100, max(1, 12 Im(k) a₀)), min(e^{Im kD}, |k|D/2)),

with D the side of the domain's cube and a₀ = D√3/2 its circumradius. The first part of S is CH5.1b's ramp
(10.4 Im kD, capped at 100), the second the field's norm: S is the ramp up to Im kD ≈ 3.65 and the larger of the
two beyond it (the ramp's cap stays the larger wherever |k|D < 200), up to |k|D/2 = 250 at kD = 500. Since
Helmholtz CH2.3h (group D; amended at CH2.3h) the ramp is dropped: S = max(1, min(e^{Im kD}, |k|D/2)), the field-norm
part alone (`CH2_3H_COMPLEX`), within target on CH5.4b2's ends and CH5.1b's grid on AVX-512, AVX2 and NEON (∇φ at most
0.751 ε, worst box 62 ε; `tetraleaf-validate/results/helmholtz-group-d.md` §4). The terms serve ∇φ: a build without
gradients takes no term (Yukawa on the plateau at ε, complex k at Re(k) a and ε; amended at CH2.3h), φ then within
0.19 ε and its worst box within 16.4 ε on CH2.3d2's worst trees, CH2.1b's cases, the ends and the grid on every class
(§3 there). The
exponential M2L's quadrature reads the same ε_l, clamped at min(ε, 10⁻⁸) as on Yukawa since CH2.1d2b; that floor,
up to 250× above ε_l at ε = 10⁻⁸, does not bind: the degree, not the quadrature, sets the 10⁻⁸ box
(`tetraleaf-validate/results/helmholtz-ch5-4a.md` §4: 113 → 2.09 ε with the degree raised and the waves at their
floor; review 2026-12-08, M32). The diagonal form's classes are tested at the same ε_l
(`DiagonalTolerance::Level`, Section 3.6). The cause is the field's norm (review 2026-12-06, M28): the constant
density's ∇φ on the sphere is the mean of its interior and exterior normal derivatives, e^{2ix}/2 − sin x e^{ix}/x
at x = kD/2, about 1/2 for real k and e^{−Im kD}/2 plus a floor 1/(|k|D) under damping, so the norm ε is relative to
shrinks by about min(e^{Im kD}, |k|D/2) and an unchanged absolute truncation error needs that factor in ε; |φ| does
not shrink. At Re(k) a and ε alone (`DegreeRule::CH2_3D2`, kept) the constant density's ∇φ missed ε under damping
on every tree and machine class (CH5.1a's W1 grid up to 49.8 ε and a 3,310 ε box), from the truncation on the fine,
low-frequency levels; CH5.1b's ramp alone (`DegreeRule::CH5_1B`, kept) left a window of misses at Im kD ≈ 6–7 (Re kD
= 500, ∇φ at 10⁻⁵: 1.10 ε on AVX-512, 1.29 ε on NEON; the H5 gate's first run), about half of it the form's,
tested at ε rather than ε_l (CH5.4b1). Under the default the FMM is within target (ℓ2 within ε at the samples, the
worst box within Section 9.1's 100 ε) on AVX-512, AVX2 and NEON: on the window Re kD 100–500 × Im kD 3–10 (W1 at
Section 9.1's N and W1@16, the constant density; CH5.4a, CH5.4b1, CH5.4b2); at Im kD 1, 2.5, 500 and 1,000 for Re kD
30–500 (W1 and W1@16, the constant density, and random charges on W1; W1 at 30 + 1000i since CH5.5); on CH5.1b's
grid and CH5.1a's W1 grid (Re kD 10–500 × Im kD 1–300); on CH5.2's weak cases (Re kD 30–500 × Im kD 0.1–50, W2 at
Section 9.1's N and W3 at 10⁶; AVX-512 and NEON); on W3 and W4 at 10⁵ points (Re kD 10–500 × Im kD 1–300 and Re kD
3–100 × Im kD 1–100; NEON); and against FMM3D at 10⁻¹² over every point, at 4 × 10 ranks on AVX-512 (the H5 gate's
second run, `docs/helmholtz/gates/H5.md` §0.3). AVX2 ran on AVX-512's trees with the ISA named, so its agreement
checks the dispatch, not a third tree. The term costs 1.00–1.10× CH5.1b's in build and one evaluation (geometric
mean per ε and class, at most 1.21× on one case; `tetraleaf-validate/results/helmholtz-ch5-4b2.md` §8). On
densities whose field does not cancel (random charges) it over-solves by 10²–10³× in ε (review 2026-12-06, A18);
`DegreeRule::CH2_3D2` is the opt-out.

(amended at CH4.8b) The high-frequency branch carries one degree of margin after its cap and
ceiling (`DegreeRule::margin`), the plateau unchanged; without it the rule is CH4.3c3's
(`DegreeRule::CH4_3C3`, kept). W2 with the constant density, whose dense polar cap lies against
a face of the root cube so that its boxes' truncation errors add coherently over many levels,
missed ε in ℓ2 under CH4.3c3's rule (∇φ 1.28 ε at kD = 500 and 10⁻³, 1.03 ε at 10⁻⁴) and the box
bound of Section 9.1 (101–166 ε at 10⁻⁶ to 10⁻⁸; and at kD = 175 and 375, 1.21 ε, 1.16 ε and up to
150.4 ε, CH4.8b §1): the degree rule's truncation on W2's deep tree,
the M2L adding nothing (CH4.8a, `tetraleaf-validate/results/helmholtz-ch4-8a.md`). One degree on
every level of the branch (CH4.8a's `h1`, signed off on #260) is a hand-chosen margin, as CH4.3c2's
+2 was: CH4.3c3's refit scanned one level at a time on W1's sphere, where the levels' errors do not
stack as on W2. CH4.8b verified it over W1–W3 with the constant density at kD = 10–500 and over
CH4.4a's random charges, at all six ε of D1 (`tetraleaf-validate/results/helmholtz-ch4-8b.md`), and
the H4 gate on NEON's trees and on W4 (`docs/helmholtz/gates/H4.md` §0.3). (amended at H4.G) The
rule has no term for the number of levels: each calibration held one level to ε/2 with the others
below, so it is verified for D1's tree depths, not beyond; W2's worst box under it grows with kD
(29–76 ε from kD = 175 to 500). CH4.8a's `h2` (one degree more again, its errors halved, 0.99–1.10×
the time in single launches) is the recorded fallback if kD > 500 enters the scope (H8, H9).

(amended at CH4.3c3) The high-frequency branch is refitted on the worst density: CH4.3c2's level
scans with the random charges and level scans of W1's constant density at x = 6.8–216 (kD = 250,
500, 1000), 234 measured degrees in all, under which CH4.3c2's +2 proved one degree short at
x = 216 (10⁻³, 10⁻⁷) and at x = 13.5 (10⁻⁸) and up to 2 too many at x ≤ 54. The refit has no
hand-chosen offset: it is the least total excess over every measured degree. No rule under
CH3.3's branch covers x = 13.5 at 10⁻⁸ (the constant density needs 28, CH3.3's rule gives 27), so
the cap's coefficient is raised from 0.80 to 0.82, the least that covers the data. The rule is
then one degree above CH3.3's at x = 8–21 for ε ≤ 2 · 10⁻⁷ and at or below it elsewhere; against
CH4.3c2's rule (`DegreeRule::CH4_3C2`, kept) it is 0–2 degrees lower at x ≤ 150, one higher at
x = 8–21 for ε ≤ 2 · 10⁻⁷, and −1 to +2 beyond x = 150. Every case of CH3.1c's matrix and CH3.3's
held-out cases is within ε under it (at most 0.44 ε), and so is W1 at kD = 250–1000 with the
random charges, the plane wave's trace and the constant density at 10⁻⁸ … 10⁻³ (at most 0.65 ε;
`tetraleaf-validate/results/helmholtz-ch4-3c3.md`). The constant density on the low-frequency
trees (x < 6.8) is CH4.4's to check.

(CH4.3c2's construction, superseded at CH4.3c3: an offset of 5 and the excess
2.30 (ln 1/ε)^{2/3} − 0.75 L − 5.73, capped at 0.80.)

(amended at CH4.3c2) The plateau is CH3.3's. The high-frequency branch is refitted to level
scans from ⌊x⌋ − 2 at x = 27–216 (random charges), its excess linear in L beside CH3.3's term,
raised by 2 degrees because W1's constant density, whose boxes' errors add coherently, missed ε
by up to 2.6× under the fit alone, and capped by CH3.3's branch (`DegreeRule::cap`), so that no
degree exceeded CH3.3's rule (`DegreeRule::CH3_3`, the rule below as CH3.3 fitted it; the cap
raised to 0.82 at CH4.3c3, above). CH4.3c2's rule was
CH3.3's rule at x ≤ 7 and 4–10 degrees below it at x ≥ 43 at 10⁻³, 0–3 at 10⁻⁸; every case of
CH3.1c's matrix, CH3.3's held-out cases and W1 at kD = 250–1000 with the three densities is
within ε under it (`tetraleaf-validate/results/helmholtz-ch4-3c2.md`). CH3.3's rule:

```math
p(x, \varepsilon) = \max\!\left(\lceil 0.30 L^2 + 0.25 L + 2.60 \rceil,\;
\lceil x + 0.80 (\ln\tfrac{1}{\varepsilon})^{2/3} x^{1/3} \rceil\right)
```

Every degree is the smallest that keeps the relative ℓ2 errors of φ and ∇φ over 1,000
sampled targets within ε/2 on W1, W3 and W4, measured over 0.14 ≤ x ≤ 65 and
10⁻⁸ ≤ ε ≤ 10⁻³ and checked in the full FMM at x = 108 (W1 at kD = 500) and at x = 216 and
108 (W1 at kD = 1000, within ε at 10⁻⁸ to 10⁻³, at most 0.83 ε; raising either level moves the
error by under 1 %; amended at CH4.0c). Beyond that it is
an extrapolation, below S7's per-pair p* as x grows and ε falls; CH4.3c2, CH4.3c3 and CH4.8b
recalibrated the high-frequency levels (above). The low-frequency plateau is 7, 9, 12, 15, 20 and 24 at
10⁻³ … 10⁻⁸, about half of S7's 16 … 46. On the example above (CH3.6's W1 tree at kD = 500,
10⁻⁶, leaves on level 7; the calibrated column the rule with CH4.8b's margin, CH4.3c3's one degree
lower on levels 2–6, CH4.3c2's 71 and 41 on levels 3 and 4, CH3.3's 131 and 72 on levels 2 and 3;
amended at CH4.8b):

| Level | Box width | p_l, formula | p_l, calibrated |
| --- | --- | ---: | ---: |
| 2 | 19.9 λ | 144 | 129 |
| 3 | 9.9 λ | 82 | 71 |
| 4 | 5.0 λ | 50 | 41 |
| 5 | 2.5 λ | 33 | 26 |
| 6 | 1.2 λ | 25 | 17 |
| 7 | 0.6 λ | 23 | 15 |

The top level, formula and calibrated rule, at 10⁻⁶ and 10⁻⁸: 43 and 48 against 35 and
39 at kD = 100 (CH4.3c3's rule 34 and 38, CH4.3c2's 35 and 38); 144 and 151 against 129 and 135
at kD = 500 (CH4.3c3's rule 128 and 134, CH3.3's 131 and 135). The
formula stays above as the uncalibrated reference. The excess p − x on the high-frequency levels
grows about linearly in L, faster than the formula's (ln 1/ε)^{2/3}, which CH4.3c2 refitted.

**The M2L's degree on levels with waves (amended at H6.G).** Below ε = 10⁻⁶ a level that runs
the exponential M2L (Section 5.3) has two degrees: the calibrated p_l above, and the
resolving degree p_w at which its M2L runs, since FMM3D's quadratures at iprec 3 err on the
truncated tail of a degree-p_l multipole on the plateau (CH6.1c, CH6.1f). The rule
(`PlaneWaveRaise::Rule`; CH6.1g, CH6.1h):

| ε | p_l (plateau) | p_w | at p_w | at p_l |
| --- | ---: | ---: | --- | --- |
| 10⁻⁷ ≤ ε < 10⁻⁶ | 20 | max(p_l, 28) | the M2L, the level's stores, the M2M from and L2L to its children | the M2M to the parent, the L2L from it, and the leaves' P2M, L2P, P2L and M2P |
| 10⁻⁸ ≤ ε < 10⁻⁷ | 24 | max(p_l, 32) | all but the translations to and from the parent | the M2M to the parent and the L2L from it |

The FMM's errors then fall to 0.003–1.00× Rotation's at p_l (CH6.1g, CH6.1h), and the stores
of a raised level grow about 1.7–1.9×. At ε ≥ 10⁻⁶ and on levels without waves p_l is every
operator's degree, as above.

### 3.6 The diagonal form, its rounding, and the regimes

**What limits the diagonal form.** The high-frequency M2L of Section 5.4 multiplies a box's
signature (bandwidth P − 1) by the transfer function of its offset t,

```math
T(\hat{\mathbf{s}}) = \sum_{l=0}^{2P-2} (2l+1)\, i^l\, h_l(k|\mathbf{t}|)\, P_l(\hat{\mathbf{s}}\cdot\hat{\mathbf{t}}),
```

and projects the product back onto degrees below P with a quadrature that is exact for it.
In exact arithmetic this reproduces the truncated M2L that RCR applies, since the (S|R)
coefficients of degrees n, n′ < P involve h_l only for l ≤ n + n′ ≤ 2P − 2. The diagonal
form therefore adds no truncation error of its own. What limits it is rounding. h_l(x)
grows exponentially once l passes x, and here l reaches 2P − 2 ≈ 2ka +
2(3/2 ln 1/ε)^{2/3}(ka)^{1/3}, while x = k|t| is only 2.31 ka for the nearest offsets
(|t| = 2w, a = (√3/2) w). T then takes values up to about max_l (2l + 1)|h_l(k|t|)|, and
their rounding, of relative size u, lands in the projected result.

At kD = 500 and ε = 10⁻⁶ (the formula P of Section 3.5) the largest term at the nearest
offset is about 4·10⁶ on level 2, 3·10⁹ on level 3, 2·10¹² on level 4 and 10¹⁵ on level 5.
An axisymmetric f64 test of the scheme as specified (Appendix B) gives relative errors of
1·10⁻⁷, 8·10⁻⁵, 1.5·10⁻² and about 10 at |t| = 2w on levels 2 to 5, and below 10⁻⁸ on the
same levels at |t| = 3w. Spike S6's full 3D chain (amended at CH0.6) gives 0.2–0.5× those
errors with T built in f64 as the seed does (2.9·10⁻⁸, 1.7·10⁻⁵, 7.4·10⁻³, 4.2), and with T
computed in extended precision and rounded once 4.0·10⁻¹⁰, 2.6·10⁻⁷, 1.6·10⁻⁴ and 0.13: T
must come from extended precision (below).

**The bound.** Amended at CH0.6 (spike S6, spikes/diagonal/SPIKE_REPORT.md §3; signed off
2026-11-06). For an offset class c at distance |t_c| on level l, with a_l the circumradius
and u the unit roundoff (1.1·10⁻¹⁶ in f64, 6.0·10⁻⁸ in f32):

```math
E(l, c) = C_T \cdot |k||\mathbf{t}_c| \cdot u \cdot \max_{j \le 2P_l - 2} (2j+1)\,|h_j(k|\mathbf{t}_c|)|
\cdot e^{\operatorname{Im}(k)(|\mathbf{t}_c| + 2a_l)} + C_0\, u
```

with C_T = 0.15 and C₀ = 200 in f64 (C_T = 0.18 and C₀ = 50 in f32), for T computed in
extended precision and rounded once to the working precision; C_T = 0.23 for T interpolated
in ŝ · t̂ from an extended-precision table (Section 5.4). Over S6's 23,188 (unit, class) runs
(real k, η = 0.1 and η = 1, k a 2.8 to 400, ε 10⁻³ to 10⁻¹⁰, three placements) the measured
rounding stays within 2E at C_T = 0.153 (here rounded to 0.15) and below 176 u where E is
below 10⁻¹³, so θ = 1/2 keeps the measured rounding within about ε wherever E ≤ θ ε; for
real k the bound over-predicts by 14× in the median. These hold on S6's placements: with the
sources and the targets in clusters at their boxes' farthest corners the direct build measures up
to 2.3 E per pair near real k (η = 0.01) and 605 u at the floor, within the FMM's margin
(`tetraleaf-validate/results/helmholtz-ch5-1c1.md` §3; amended at the H5 gate). The damping factor is the pair's
largest source–target distance: with e^{Im(k)|t_c|} alone the bound under-predicts by up to
1.6·10⁵ (W1 patches); with it the damped bound is 10⁴–10⁷× conservative at η = 1, which
CH4.3 measures with the FMM-weighted norm. T summed in the working precision exceeds the
bound by up to 47× (C_T 3.6), so it is never built that way. The constant C_T ≈ 2 of draft
0.8 was the 1-D seed's, which builds T in f64.

The table below is draft 0.8's, from the 1-D seed with C_T = 2 and θ = 1, kept because S6
did not redo it (it concerns Gumerov and Duraiswami's switch per level, which the per-class
rule replaces); with S6's constants the distances shrink. With the formula P of Section 3.5:

| ε | level switch of draft 0.6 (P − p_hi ≤ 2) | E there, nearest class | nearest class has E ≤ ε from |
| --- | --- | --- | --- |
| 10⁻⁴ | 1.4 λ boxes | ≈ 3·10⁻⁴ | 1.8 λ |
| 10⁻⁶ | 2.4 λ | O(1) | 17 λ |
| 10⁻⁸ | 3.5 λ | ≈ 10⁵ | 42 λ |

At 10⁻⁴, where Gumerov and Duraiswami worked, their switch and the bound roughly agree. At
tighter tolerances a switch per level would use the diagonal form where it is unstable.
Calibrated P helps: if the 10⁻⁴ formula reaches 10⁻⁶, as in their runs, the nearest class is
stable from about 3.7 λ at 10⁻⁶; the 10⁻⁶ formula used for 10⁻⁸ still needs about 26 λ.

These numbers come from a one-dimensional model of the proposal's reading of the paper (a
the circumsphere radius, bandwidth 2P − 2, one-box separation). Spike S6 confirmed the
reading in full 3D (their 2007 report's text gives the same a, bandwidth, grid
(2P − 1)(4P − 3) and separation): Sections 3.5 and 5.4 need no correction of the scheme.
A bandwidth P − 1 truncates T to an error of order 1; ⌈3(P − 1)/2⌉ is no longer the
truncated M2L, though at k a 5.7–45 and ε ≤ 10⁻⁶ its rounding is far smaller. (Amended at
CH4.3d1.) CH4.3d1 analysed shorter lengths at the FMM's degrees, per pair against RCR's error:
⌈3(P − 1)/2⌉ is within it on no class from k a 11.3; the shortest lengths within it save 0–16 %
of a level's samples and take two classes from RCR on one level of W1 at 10⁻⁸; no rule computable
before the run reaches them safely (the excess-bandwidth length 2ka + 1.8 (log₁₀ 1/ε)^{2/3}
(2ka)^{1/3} fails at k a 11–32, a Gegenbauer-tail model keeps 2P − 2 almost everywhere). The
bandwidth stays 2P − 2.

**The rule.** The M2L is chosen per offset class on a level, not per level:

- class c on level l uses the diagonal form if E(l, c) ≤ θ ε and the diagonal form is
  faster than RCR for that class on that level (CH4.3). θ = 1/2 and C_T, C₀ as above
  (S6; CH4.3 confirms them in the full FMM). On complex k the class is tested at θ ε_l, the
  level's tolerance of the degrees' complex-k term (Section 3.5; `DiagonalTolerance::Level`, the
  default since CH5.4b2, `Fmm` the test at θ ε): tested at ε, the form added up to 0.216 ε on
  AVX-512 and 0.542 ε on NEON in the window CH5.4 mended (`helmholtz-ch5-4b1.md` §3), at ε_l at
  most 0.006 ε on every machine class (`tetraleaf-validate/results/helmholtz-ch5-4b2.md` §6;
  amended at CH5.4b2).
- every other class uses RCR, which is correct on every level;
- a level converts to signatures only if some class passes and the level is faster that way,
  conversions included, with its signature scratch within the node budget (Section 7);
  otherwise the whole level runs RCR or a low-frequency strategy.

The bound costs a few hundred Hankel evaluations per (level, class) at build time and
depends only on k, w_l, P_l and the class (constraint 9). The classes that fail are the
nearest ones, so the hybrid keeps most of the diagonal gain. At kD = 500 and 10⁻⁶ (S6,
report §4; share of an interior box's V pairs; the sphere-surface shares of W1 are
CH0.8b's to recount):

| Level | Box | k a_l | p_l, formula | classes on RCR (\|t\|²/w²): by the bound / measured | p_l, calibrated | classes on RCR |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 19.9 λ | 108 | 144 | none / none (0 %) | 129 (amended at CHA.9) | none |
| 3 | 9.9 λ | 54 | 82 | 4 / none (3 %) | 71 (amended at CHA.9) | none |
| 4 | 5.0 λ | 27 | 50 | 4 / 4 (3 %) | 41 (amended at CHA.9) | none |
| 5 | 2.5 λ | 13.5 | 33 | 4, 5, 6 / 4, 5 (29 %) | 26 (amended at CHA.9) | none |

At 10⁻⁸ with the formula's p level 2 puts class 4 on RCR, level 3 classes 4 and 5, level 4
classes 4 to 6, and level 5 18 classes (62 %); with the calibrated p levels 2 and 3 none,
levels 4 and 5 class 4 (3 %). Draft 0.8's estimate of the M2L work (for W1 at kD = 500 the
hybrid takes levels 2–5 from 28 to 38 billion complex multiply-adds, against 62 with RCR on
those levels; the low-frequency levels 6 and 7 take 126 billion with Rotation, Section 7)
used its larger RCR shares and the formula's p, so it is an upper bound.

**f32** (amended at CH0.6; D3 signed off 2026-11-06). For real k the diagonal form in f32
(T rounded from extended precision) meets 10⁻³ on all 34 classes at the calibrated p from
k a = 8, and 10⁻⁴ from k a = 45 (33 or 34 of 34 from 16); with η = 0.1 most classes, with
η = 1 none below the pruning cut. So high-frequency levels may run the diagonal form in f32
at ε ≥ 10⁻⁴ for real k and weak damping, each class by the bound in u = 2⁻²⁴ (C_T = 0.18,
θ = 1/2), the failing classes on RCR; f64 below 10⁻⁴ and for η ≈ 1. The f32 RCR fallback
and the low-frequency levels are CH7.1's. (Amended at CH7.7.) The f32 FMM, host and device, takes
ε ≥ 10⁻⁴ (refused below): measured within ε at 10⁻³ and 10⁻⁴ on real k (kD 10–500), complex k and
Yukawa, both densities of record (f32's own floor about 6·10⁻⁷ in φ, 1.5·10⁻⁵ in ∇φ under complex k); RCR's f32 range refused before the build
(q ≤ 17 at s < 1); the form's classes by this bound at ε_l ≥ 10⁻⁴, so complex k's levels, whose ε_l lies
below, stay on RCR (`tetraleaf-validate/results/helmholtz-ch7-7.md`).

**Complex k.** For Im k > 0 the plane waves and the transfer function grow with Im k times
the box size (Section 5.6). S6 (amended at CH0.6): the per-pair relative error grows like
e^{Im(k) d} over the pair's source–target distances d, which the bound's factor
e^{Im(k)(|t| + 2a)} covers at S6's placements (uniform, corners, W1 patches); at η = 1 the bound
sends every class to RCR from k a = 8 at the calibrated p while the measurement fails few, and
such levels are pruned at 10⁻³ and 10⁻⁴ (Section 5.5). (Amended at CH5.1c1.) With the sources
and the targets in clusters at their boxes' farthest corners the signature and the target's
waves grow by e^{Im(k) a} each in the same direction, so the per-pair rounding grows like
e^{Im(k)(|t| + 4a)} and S6's factor falls short of its own per-pair norm by up to 2.5·10⁵
(`tetraleaf-validate/results/helmholtz-ch5-1c1.md` §2). The rule is judged instead by the
input-relative measure per pair (the difference over the charges' undamped field, CH1.3c's
weighting) and by the FMM's errors: in the first the factor of the radii alone, e^{Im(k) 2a},
covers every damped pair over S6's damped units and the FMM's levels on damped W1 (fitted
exponent 0.90 × Im(k) 2a) and takes about 40 % more classes than S6's factor, none above ε.
The FMM refuted it as a default (amended at CH5.1c2): on damped W1 at 10⁻⁵ (the constant density, ∇φ) the radii's factor takes two more
classes on a level at k a = 13.5 and gives 1.58–1.60 ε on every machine class, and a worst box of 317 ε on W1@16
at 10⁻⁸ on x86, where S6's factor is within ε and the box everywhere
(`tetraleaf-validate/results/helmholtz-ch5-1c2.md` §3). S6's factor stays the default; the radii's is an f64
option for studies (`DampingFactor`). The farthest corners also ask
C_T about 1.17× and C₀ about 1.5× S6's without damping, within the FMM's margin of 16 (CH4.3a);
the constants stay. (Amended at CH5.5.) Where Im(k)|t| ≥ 600 the bound's Hankel term keeps e^{−Im(k)|t|} in
log space and the transfer function's coefficients e^{Im z}(2l + 1) iˡ hₗ(z) are formed without it (from e^{i Re z});
below 600 both are formed as before, bit for bit. Before CH5.5 e^{ik|t|} underflowed from Im(k)|t| ≈ 745: E read its
floor C₀ u, the rule took such classes and their samples were 0 · ∞, NaN in every output (the H5 gate's G1). S6's
factor now sends every such class to RCR (true E ≈ e^{Im(k) 2a}, far above any tolerance); a factor that lets one
pass gets finite tables. No class is refused before the build. Verified on W1@16 at 30 + 700i to 1000i with pruning
off and on W1 at 30 + 1000i under the defaults (`tetraleaf-validate/results/helmholtz-ch5-5.md`).

**Regimes.** Per level the classifier assigns one regime from (κ_r(l), κ_i(l)), the
tolerance and the calibration:

| Regime | Condition | M2L |
| --- | --- | --- |
| **D**, decaying | the pruning test of Section 5.5 | none (V, W and X lists dropped) |
| **L**, low frequency | no class passes the rule above, or signatures do not pay on the level | Rotation, Dense, Classes, Batched (small p) or exponential |
| **H**, high frequency | some class passes and signatures pay on the level | diagonal for the passing classes, RCR for the rest |

M2M, L2L and the leaf operators do not depend on the regime. Even the low-frequency levels
reach p of 20 to 60 near the regime boundary, beyond the p ≤ 20 to which the Laplace M2L
is tested (CONVENTIONS §3.9).

### 3.7 Leaves and tree depth

The leaf operators, the phase range of P2P and the cost model assume leaves a fraction of a
wavelength wide. A tree refined only by points per leaf does not guarantee that: 10⁶
uniform points at kD = 500 give about 16,000 leaves of about 2.5 λ, with P2P across several
wavelengths and P2M and L2P at p ≈ 33.

The builder therefore refines every box that contains points and is wider than c_leaf λ, in
addition to the points-per-leaf rule, with c_leaf from spike S8 (initially between 0.5 and
1, decision D11; the builder's default 2 since CH4.0d3, amended at CH4.0d3; 4 since CH4.3e,
amended at CH4.3e). Consequences (amended at CH4.3e):

- a leaf has k a ≤ 5.4 c_leaf, so at every c_leaf ≥ 1 leaves lie on levels of k a ≥ 2.8, the
  diagonal form's range (Section 3.6), whatever M2L the level runs (the form, RCR, the plane
  waves, or none where every V pair is near), and with them W and X lists (M2P reads boxes
  smaller than its target leaf, P2L writes boxes smaller than its source leaf). The leaf
  operators do not depend on the M2L's regime: they run at the level's degree, which the degree
  rule covers (Section 3.5; x ≤ 5.4 c_leaf, 21.8 at c_leaf 4). CH4.3e measured such trees within
  ε on W1–W3 at c_leaf 1–8 (tetraleaf-validate/results/helmholtz-ch4-3e.md), where the first
  pass of the census had assumed every leaf low frequency;
- every P2P pair lies within about 2√3 c_leaf λ, so the phase k r stays below about
  22 c_leaf radians (Section 5.7), and below 44 c_leaf with V pairs made near pairs (4√3
  c_leaf λ; the default since CH4.0d3, amended at CH4.0d3), 176 radians at c_leaf 4;
- under-resolved inputs get leaves up to c_leaf λ wide (4 λ by default), not more and sparser
  ones: on W3 at N = 10⁶ and kD = 500, c_leaf 4 took build plus one evaluation to 0.26–0.36× c_leaf
  2's (amended at CH4.3e).

If `tetraleaf-octree` already takes a maximum depth or width, the builder passes it. Otherwise a
maximum leaf width is added to `tetraleaf-octree` as an optional parameter that defaults to none,
so that Laplace's trees and outputs are unchanged (constraint 1, checked in CH3.0). For
Yukawa there is no wavelength and the rule does not apply.

## 4. Proposed CONVENTIONS additions (§3.15, for separate review)

The Helmholtz quantities get one new section, CONVENTIONS §3.15, and a bump of
`CONVENTION_VERSION`. It would fix, at least:

1. **Kernel and factors.** G_k as in Section 1.1, the branch Im k ≥ 0, Hankel functions of
   the first kind (outgoing for the time factor e^{−iωt}), and where 1/(4π) and the factor
   ik of Section 3.1 are applied (CONVENTIONS §3.15: 4π ik on the crossing operators M2L, M2P
   and P2L, CH1.1; amended at H1.G).
2. **Angular basis.** Real orthonormal spherical harmonics: their definition from the
   associated Legendre functions of §3.3, the phase (with or without Condon–Shortley), the
   order of the cos and sin parts in the slots ±m, and the evaluation by recursion without
   trigonometric calls (§3.2).
3. **Radial functions and scaling.** j_n, h_n, and for Yukawa i_n, k_n with their
   normalisation; the scale s_l; the exponential scaling for Yukawa above κ r ≈ 1, as S3
   adopted it (amended at H1.G); the scaled coefficients of P2M, P2L, M2P, L2P; the powers of i absorbed for
   Yukawa (Section 3.1).
4. **Storage.** Split real and imaginary planes in the layout of §3.6 (Section 3.3); the
   real layouts and when they apply (Yukawa with real charges; real-k multipoles with real
   charges); one complex expansion per complex charge vector; several charge vectors as
   §3.13.
5. **Rotations.** Orthogonal blocks in the orthonormal basis, their relation to the blocks
   of §3.8 (conjugation by N), the z-y-z factorisation used by the tables, and the relation
   between the blocks of β and π − β used by M2M (S1).
6. **Coaxial translations.** The (S|R), (S|S) and (R|R) coaxial coefficients per order |m|
   with rectangular truncation p_l → p_{l±1}, and their recursions. (S|S) = (R|R), real
   for real k; for Yukawa i^{n−n′} (E|F) is real (amended at CH1.3d2); (S|R) complex for
   real and complex k; the index symmetry that halves the tables, as confirmed by S2.
7. **Signatures.** The (θ, φ) grid of a high-frequency level (Gauss–Legendre in cos θ,
   uniform in φ with the count padded to a multiple of 4 for the reflection classes of
   Section 5.4), the index permutations of the 34 classes on that grid, the transforms
   S → F and F → R, the diagonal translation function and its bandwidth 2P − 2. Their
   storage in memory (interleaved complex on the host, split planes on the device,
   Section 3.3) is CH4.1's, not a convention (amended at CH1.3d2).
8. **Precision and range.** The degrees and arguments at which each family is tested, in
   the spirit of §3.9.
9. **Inputs and outputs.** k as (Re k, Im k) in f64; charges as split planes per vector,
   with a flag for real charges; potentials and gradients as split planes, and the order of
   the gradient components; the multipole and local sizes of each path (Section 3.3).

## 5. Operators

### 5.1 Leaf operators (P2M, L2P, P2L, M2P)

Per particle: the real orthonormal harmonics by recursion, and the radial functions by
recursion in the stable direction (j_n downward, Miller's method; h_n upward), for real and
complex arguments. As for Laplace, one thread per particle or per target, and the points
in leaf-scaled coordinates (CONVENTIONS §3.13), so the radial argument is (k r_leaf) times
a scaled distance of order one. Leaves may lie on levels whose M2L is high frequency (Section
3.7, amended at CH4.3e); the leaf operators do not depend on that regime: P2M and L2P arguments
stay below k a_leaf ≤ 5.4 c_leaf (21.8 at the default c_leaf 4), and the M2P and P2L arguments
below k times a few leaf widths, at the level's degree from the degree rule.

### 5.2 M2M and L2L: rotation, coaxial translation, rotation back

On every level, as in Gumerov–Duraiswami. A translation from level l to l ± 1 rotates the
p_l coefficients so that the shift lies on +z, applies the coaxial (S|S) or (R|R)
translation, rectangular from p_l to p_{l±1} (which needs no separate interpolation or
filtering), and rotates back.

- **Rotations** are real and orthogonal (Section 3.2), applied to both planes of a complex
  expansion as two columns. The eight child shifts share the polar angles β and π − β,
  whose blocks are related by a signed permutation, and orthogonality gives the back
  rotation as the transpose, so a level needs one block set of
  B = (p + 1)(2p + 1)(2p + 3)/3 reals (`tetraleaf_tables::rotation` stores 2 B per polar
  angle): 31 MiB in f64 at p = 144, 183 MiB at p = 261. Above a degree measured in S1 the
  blocks are generated per level call from the recursion of Section 8 (R1) instead of
  stored.
- **Coaxial coefficients** depend on k times the shift and on |m|. (S|S) = (R|R) are real
  for real k and for Yukawa, complex for complex k (Section 3.1); tabulated per level,
  O(p³) reals per table. For real k the coaxial step of M2M and L2L is a real operator on
  both planes, like the rotations.
- Cost O(p³) per translation; at the top levels this is the term that makes the method
  formally O(p³) (Gumerov–Duraiswami 2009, §IV.B.1), acceptable up to kD of the order
  of 10³ (Section 7).

### 5.3 M2L on low-frequency levels

Strategies behind a `HelmholtzM2l` choice per level, resolved by a tuner as `M2lStrategy`
is for Laplace:

- **Rotation** (default, exact up to truncation): RCR with the M2L family's 47 polar
  angles and 32 azimuths (as `tetraleaf_tables::rotation`) and the complex coaxial (S|R)
  coefficients per level and distance (15 distances). O(p³) per V pair. It is correct on
  every level, so it also serves the offset classes of high-frequency levels that fail the
  rule of Section 3.6.
- **Dense**: one (p + 1)² × (p + 1)² table per (level, offset), complex for Re k ≠ 0 and
  real for Yukawa. It is only viable at small p: at p = 20 the 316 offsets take about 1 GB
  per level in complex f64, and every low-frequency level has its own tables.
- **Classes**: Dense over the 16 symmetry classes of CONVENTIONS §3.12, which cut the
  tables about 20-fold. On real orthonormal coefficients the cube-group elements that fix
  the z-axis (the reflections and the rotations by multiples of 90° about z) act by signed
  permutations; the elements that move the z-axis act by dense per-degree rotation blocks,
  O(p³) per application. Laplace's Classes already pays the latter; at the Helmholtz p
  its cost is measured (CH3.2), not assumed. (Amended at H3.G: the low-frequency levels run
  at p of 7 to 24 in D1's range, up to about 38 on intermediate levels at kD = 100, not the
  20 to 60 first expected; CH3.2b measured the transforms at about half a pair's time at
  p = 3 and 6–11 % from p = 12, Classes faster than Rotation per pair only to p = 4.)
- **Batched**: Laplace's Batched strategy, with per-level tables; like Dense, it never
  resolves where its tables exceed the node budget. As built (CH3.2c, the user's decision):
  its own level call, not the shared drivers' batched block, in split planes, with an
  opt-in fused mode; fused, it beats Rotation per pair at p = 7 by 1.8× on the M6 and
  locust and 4.5× on Kathleen.
- **Auto** (CH3.2d, the builder's default): Batched on the levels whose degree is at most a
  crossover by machine class (the column kernel's ISA and the multipole planes) and whose
  tables fit the dense budget, Rotation on the others. It is the first form of Section
  6.4's selection on low-frequency levels; CH4.0 adds a per-level term for sparse levels.
- **Exponential (plane-wave) M2L**, `Auto`'s default on the levels of its rule since D8
  (amended at H6.G; opt-in until CH6.2): the Helmholtz generalisation of CONVENTIONS §3.14
  (Greengard, Huang, Rokhlin and Wandzura 1998; Cheng et al. 2006), in CONVENTIONS §3.15
  "Exponential M2L": the same six directions, rotations and merge and shift, with quadratures
  in which the integral splits into a propagating and an evanescent part. FMM3D uses this M2L
  for Helmholtz up to boxes of 8 wavelengths, Re(k w) ≤ 16π (amended at CH0.4: its code, not
  the 32 of its documentation; spikes/pw-quadrature §2.4).
  - *As expected before H6.* Three reasons to expect it to matter: Phase 6 T10 measured the
    Laplace plane-wave M2L at 2.2–9.8× the faster of Batched and Rotation at f64 p ≥ 8 on
    the M3 Max and locust, and 3.6–12.5× at p ≥ 12 on Kathleen (docs/phase6/README.md,
    decision 6); the Helmholtz low-frequency levels run at p of 7 to 24 in D1's range (CH3.3;
    20 to 60 before calibration), up to about 38 on intermediate levels, where an O(p²)
    per-pair M2L still gains; and the low-frequency levels carry most of the far-field work
    below kD ≈ 10³ (Section 7), which is why H6 comes before H4 by default. Gumerov and
    Duraiswami found RCR about as efficient as exponential forms at moderate p in their 2009
    code; the repository's own Laplace measurement pointed the other way, so the decision was
    a measurement (CH6.2). The cost of entry: the quadratures depend on k w_l, so a level
    needs its own quadrature, unlike the single Laplace table of §3.14.
  - *As built (CH6.1, CH6.2).* The quadratures are FMM3D's tables for iprec 1 to 3 (437
    domains of complex κ = k w each, kept with NIST's notice), with α counts of this
    library's own by a Bessel bound that resolves the region's corner (CH0.4, CH6.1a; fewer
    held in the FMM but not per pair, CH6.2e, CH6.2g). The precision and degree are chosen
    per level by the FMM's errors against Rotation's (within about 1.1×): iprec 2 at
    ε ≥ 10⁻⁶ at the level's degree p_l; iprec 3 below, at a raised degree p_w = max(p_l, 28)
    for 10⁻⁷ ≤ ε < 10⁻⁶ and max(p_l, 32) for 10⁻⁸ ≤ ε < 10⁻⁷ (Section 3.5; CH6.1e, CH6.1g,
    CH6.1h); Rotation below 10⁻⁸. A level whose κ_l lies outside the tables keeps Rotation.
    On Yukawa at ε < 2·10⁻⁸ `Auto` takes no waves on a level whose term's ε_l lies below ε / 1500:
    the waves deliver their 10⁻⁸ floor whatever the degree, and on the one such level measured
    (W1 at 10⁵ with 2 points per leaf, κD = 1000, level 7) the floor reached the output (amended at
    CH2.3j, `tetraleaf-validate/results/helmholtz-ch2-3j.md`; complex k keeps its waves, RCR being
    worse over every point there).
  - *D8* (signed off 2026-11-08 at CH6.2h, amended 2026-11-11 at CH6.1g and CH6.1h): `Auto`
    takes it on each level of degree p_l ≥ d_pw (Batched's crossover + 1; 12 on AVX-512
    with two planes) where the rule gives a quadrature (ε ≥ 10⁻⁸) and Im k w_l < 5π, in f64;
    Batched to its crossover on the rest, Rotation else; no term for the level's boxes, once
    merge and shift splits the coarse levels by child (CH6.2f). Since the diagonal form's time
    rule is the builder's default (amended at CH4.3b2c), a level of this rule in the time rule's
    range (k a ≥ 2.8) keeps the waves unless the form, at the level's resolving degree, beats
    them by the model of Section 6.4; it then runs the cheaper of the form and RCR, at that
    degree.
  - *As measured.* Both readings hold, in different ranges. At 10⁻³ (p ≈ 7) RCR and the waves
    are at par, as Gumerov and Duraiswami found, and Batched is often faster; the rule rarely
    takes the waves there. At 10⁻⁶ the exponential M2L takes 0.19–0.61× Rotation's M2L on
    the M6, locust and Kathleen (CH6.2b, CH6.2c), and the evaluation 0.05–0.91× the previous
    `Auto`'s (CH6.2h); at 10⁻⁷ and 10⁻⁸ the evaluation takes 0.43–0.83× and 0.31–0.71×
    Rotation's on every case above 0.1 s (CH6.1h, Kathleen), and 0.27–0.65× on W1 at
    kD = 500 and W3 at kD = 100 (H6 gate §8, Kathleen job 633000). The gain is below Laplace's T10:
    below 10⁻⁶ the waves need a degree above the level's, and above it they run at p ≈ 15,
    where Rotation is still cheap. Merge and shift is 64–95 % of the time per level (CH6.2d).
    Reports: tetraleaf-validate/results/helmholtz-ch6-{1e,1g,1h,2b,2d,2f,2h}.md; the H6 gate,
    docs/helmholtz/gates/H6.md §3.1.

### 5.4 M2L on high-frequency levels: signatures

Gumerov–Duraiswami 2009, §IV.B.5, restricted to the offset classes that pass the rule of
Section 3.6:

1. **S → F once per box**, for every box that is the source of at least one diagonal pair.
   The spherical transform of the box's multipole to Nₗ = (2P − 1)(4P − 3) signature
   samples (Gauss–Legendre in cos θ times uniform in φ; P = p_l + 1): for each order m, a
   Legendre matrix in θ applied to all boxes of the level, then a discrete Fourier
   transform in φ along every θ ring of every box. The Legendre step is a product over all
   boxes of a level, the shape the level-batched interface and the device GEMM handle well;
   the parity of the Gauss–Legendre nodes halves it, and real multipoles halve it again.
   The φ step is the transform written as a product by default and a per-box FFT where a
   back end is available (Section 6.7).
2. **Diagonal translation** for the pairs whose offset class passes. For each target and
   each such offset, a pointwise complex multiply-add of the source's samples with the
   transfer function of (level, offset), accumulated in signature form. O(p²) per pair;
   bandwidth-bound.
3. **F → R once per box**, for every box that is the target of at least one diagonal pair,
   by the inverse transform. The RCR pairs of the same target are then added to its local
   in row order, after the F → R result, so the order of additions is fixed (constraint 2).

There is no interpolation or anterpolation between levels, because M2M and L2L stay in
spherical harmonics (Section 5.2). The transfer functions are the diagonal forms of the
translation operator, with bandwidth 2P − 2, computed in extended precision and rounded
once, never summed in the working precision (Section 3.6): per sample in O(p³) per class at
build time, or interpolated in ŝ · t̂ from an extended-precision table in O(p²) per class
with C_T = 0.23 (S6: 11× faster to build at p = 256; amended at CH0.6). The interpolated build
is the default, the per-sample build the trusted path (amended at CH4.2c2: on W1 at kD = 500
and 1000 both gave Rotation's errors and the same classes, the interpolated tables 4.0–6.4×
faster to build). Their memory is the dominant table cost (Section 7).

**Reflection classes.** The reflection symmetries of the grid reduce the 316 offsets per
level to 34 classes, as Cecka and Darve (2013) show for their uniform grid. On this grid the
reflection z → −z maps the Gauss–Legendre nodes to themselves, and x → −x, y → −y and x ↔ y
map the φ grid to itself when its count is a multiple of 4, so the count 4P − 3 is padded
(Section 6.7). A transfer function is stored once per class; an offset in the class reads
it through the index permutation of the symmetry that maps the offset to the class
representative. The permutation acts on T, which all pairs of that offset share, not on
the signatures; on the device the permuted T of one offset is materialised once per offset
group (Section 6.5). Classes that run RCR on a level store no transfer function.

**Scratch and chunking.** The source signatures of a level are formed once and kept for
the level call; the target accumulators are formed for a chunk of target boxes at a time,
sized from the node budget, and the chunks are walked in a fixed order, so the chunk size
does not change any bit. A rank also forms the signatures of the ghost sources it needs
(Section 6.6). Section 7 gives the sizes.

**Upgrade paths, only if needed.** If targets well beyond kD ≈ 10³ appear: Cecka and
Darve's Fourier-based representation on these levels, with diagonal M2M and L2L (phase
shifts and FFT resampling), which removes the O(p³) term of Section 5.2 and replaces the
representation of the high-frequency levels only. A two-box separation on the
high-frequency levels would stabilise the diagonal form much further down (at |t| = 3w the
test of Section 3.6 stays below 10⁻⁸ to level 5) but changes the U and V lists, so the plan;
it is not adopted (Section 11).

### 5.5 Yukawa

The Yukawa operator is the real case of the same code: real coefficients, real tables,
(p + 1)² reals per expansion, the Laplace-sized storage. Three properties are specific:

- **Pruning.** Level l is pruned when the largest kernel value its far-field lists can
  carry, relative to the kernel at a leaf width, is below θ_D ε:
  e^{−κ (w_l − w_leaf)} · w_leaf / w_l ≤ θ_D ε, with θ_D = 0.01 (calibrated at CH2.3c on 1,128
  cases, the transition κD 35–80 included, the constant density the binding case: 0.1, the largest
  passing, spent up to 0.083 ε of its 0.1 ε there, and 0.01 keeps a factor 10 to the rule's estimate;
  w_leaf the width of the coarsest occupied leaf level, CH2.3a; pruning the default on Yukawa with a
  tolerance; amended at CH2.3c). The test is
  monotone in w_l, so pruning a level prunes every coarser one. On pruned levels the V, W
  and X lists are all dropped (empty M2L, M2P and P2L calls), the M2M and L2L calls above
  them are skipped, and the multipole and local buffers of those levels are zeroed, never
  read uninitialised. The test uses only κ, the widths and ε (constraint 9), so every rank
  prunes the same levels. A second clause (amended at CH2.3g, group D; review 2026-12-03, A15) prunes any level, the
  leaves' included, where e^{−κ (w_l − s)} · s / w_l ≤ θ_D ε at the points' spacing s = w_leaf / n̄^{1/3} (n̄ the mean
  source points per occupied leaf, all-reduced): a target's field is at least about the kernel at s, so a far field
  below it carries nothing (W3 at 10⁶, κD = 1000: the evaluation 0.34× at 10⁻⁸); a pruned leaf's M2P runs unless its W
  sources' level is pruned too (`tetraleaf-validate/results/helmholtz-group-d.md` §5). For large κ the coarse levels' calls, translations and tables
  disappear; the plan keeps their rows, and the pruned levels are the evaluator's zero levels: no
  exchange (the reduction, the replicated top's all-gather, the multipole exchange, the assigned locals' copies) moves
  their multipoles or locals, which stay zero (amended at H2.G; amended at CH2.3e). CH2.3c counted 8–33 % of the remote
  multipoles on W3 at 10⁶ points and 40 ranks on pruned levels (`tetraleaf-validate/results/helmholtz-ch2-3c.md` §5), but
  as values moved they were 0.3–2.6 % at κD = 100 and 300 (all of them at κD = 1000, every level pruned), and the
  evaluation is 0.97–1.00× at 40 and 160 ranks (`tetraleaf-validate/results/helmholtz-group-e.md`).
- **Real M2L**: every strategy of Section 5.3 applies in real arithmetic; the
  high-frequency regime does not occur.
- **Scaling** above κ r_l ≈ 1 as in Section 3.4.
- **Degrees** by κ a_l and κ a₀ (Section 3.5): the plateau at a tolerance tightened by about
  κ a₀ and relaxed again on strongly damped levels (`DegreeRule::CALIBRATED`, the
  default since CH2.3d2, with c₂ = 0.10; CH2.3d1's c₂ = 0.15 kept as `DegreeRule::CH2_3D1`; amended
  at CH2.3d1 and at CH2.3d2). Calibrated with RCR on every level, it compensates mostly the truncated
  (S|R) M2L's error under damping, and at κD 100–300 a residual the waves share; it is kept as the default
  under the M2L Auto runs, within ε and the bound on every machine class (Section 3.5; amended at CH2.3f1).
  The term covers the defaults and the M2L families named with the defaults' near rules. A caller who
  names Rotation and turns the near rules off is outside it: the deepest level's V pairs then run through
  the truncated M2L, and W1@16's constant density misses by up to 444 ε at κD = 1000 under the term
  (`tetraleaf-validate/results/helmholtz-ch2-3f1.md` §2.1; amended at CH2.3f1).

Whether Yukawa is its own operator type or the wavenumber kind is a type parameter of one
operator is decision D4 (Section 6.3). Signed off at CH2.1b (amended at CH2.1b): one operator, the
kind a field resolved at build. As built there, Yukawa's M2L is Rotation or Dense on one-plane
tables, Auto runs Rotation on every level, and Batched, Classes and the exponential M2L wait for
CH2.1d (`tetraleaf-validate/results/helmholtz-ch2-1b.md`). Since CH2.1d3a (amended at CH2.1d3a) Auto
runs Batched on a Yukawa level where p_l is at most Yukawa's crossover (14 on AVX-512 and AVX2, 12 on
NEON, 10 on the scalar kernel) and the level's mean columns reach Yukawa's m*(p) (CH4.0's fit at a
margin of 1.2 on x86 and 1.45 on NEON), else Rotation; the crossover sits below the pairs' because
levels at full threads lose from p = 15, and the rule reads no thread count (constraint 9). No waves
under Auto on Yukawa until CH2.1d3b (`tetraleaf-validate/results/helmholtz-ch2-1d3a.md`). Since CH2.1d3b
(amended at CH2.1d3b) Auto on Yukawa also takes the exponential M2L by a cost model rather than a degree:
every level PlaneWave's rule gives a quadrature is a candidate (no bound on Im κ_l, unlike D8's 5π for
real and complex k), and after the plan a candidate keeps its waves where the model of the machine class
(thread-ns of a level call, the waves on their count W per direction, which damping cuts, at p_w; Rotation
and Batched on the level's V lists) puts them at most the Batched rule's M2L at p_l; the V rule prices
candidates as that M2L. Their conjugate symmetry is left to a task off the priority list
(`tetraleaf-validate/results/helmholtz-ch2-1d3b.md`).

### 5.6 Complex wavenumber

The low-frequency operators carry over with complex arguments (the radial functions need
robust evaluation for complex k; spike S3). Decay helps the pruning, whose test of Section 5.5
applies with Im k for κ; it does not help the truncation, which needs a tighter tolerance where
damping shrinks the field's norm (the constant density's ∇φ on the sphere by up to
min(e^{Im kD}, |k|D/2), Section 3.5; amended at the H5 gate). The high-frequency diagonal form needs
care: for Im k > 0 the plane waves and the transfer function grow with Im k times the box
size, so p_l, the grid and the bound of Section 3.6 need a damping-dependent rule; Grasso,
Chaillat, Bonnet and Semblat (2012) give one, tuned empirically for visco-elastodynamics,
and S6 measured it here (the bound's factor e^{Im(k)(|t| + 2a)}, Section 3.6; amended at
CH0.6). In practice strongly damped cases are pruned before they reach the
high-frequency levels; only weakly damped ones use them. The degrees read the damping through a
complex-k term of their own (Section 3.5; `DegreeRule::CALIBRATED`): every level at Re(k) a_l and a tolerance
tightened by the larger of CH5.1b's ramp (about 10× at Im kD = 1, up to 100×) and the field's norm
min(e^{Im kD}, |k|D/2) (up to 250 at kD = 500), and loosened by e^{0.10 Im(k) a_l}; the exponential M2L's quadrature
and the diagonal form's classes read the same ε_l (amended at CH5.1b and CH5.4b2). S6's factor stays the bound's
(CH5.1c2); under strong damping the bound and the transfer function stay within f64's range and S6's factor sends
such classes to RCR (Section 3.6, "Complex k"; amended at CH5.5). The FMM is within target over Section 3.5's
verified range, weakly damped cases (η = Im k / Re k ≤ 0.1) included, with no NaN at Im kD up to 1,000 with pruning
on or off. Rewritten to the default as it stands at the H5 gate's second run; the history (the window of misses at
Im kD ≈ 6–7 under CH5.1b's term, mended at CH5.4b2; the NaN at Im kD ≥ 800, mended at CH5.5) is in Appendix A.

### 5.7 P2P

Potential and gradient of e^{ikr}/r: cos(kr)/r and sin(kr)/r (real k), e^{−κr}/r (Yukawa),
e^{−Im k r}(cos + i sin)(Re k r)/r (complex k); the gradient factor is (ik − 1/r). New
kernels in `tetraleaf-simd` for NEON and AVX2 + FMA (AVX-512 with C6.7), with vectorised
sincos and exp, under an accuracy contract like simd-p2p.md's, on a loop skeleton shared
with Laplace where constraint 1 of Section 2 holds (Section 6.2). The phase k r is formed
from k r_leaf (a per-tree constant formed in f64) times the leaf-scaled distance; with the
leaf rule of Section 3.7 it stays below about 22 c_leaf radians (44 c_leaf with V pairs made
near pairs, 176 radians at the default c_leaf 4; amended at CH4.3e), and the accuracy contract
covers that range: the sine and cosine are tested to |k r| ≤ 2¹⁰ (for Yukawa, κ r up to the
pruning cut). The cost per pair is several
times Laplace's; it is measured in CH2.4 and CH3.4, not assumed, with green-kernels'
Helmholtz and modified-Helmholtz kernels (on their own RLST 0.10.2, CHR.2) as an external
baseline after a convention check, as its Laplace kernel was in Phase 3S. The device kernels
are CH7.2.

## 6. Software architecture

### 6.1 Placement

Proposal A (recommended): Helmholtz modules inside the existing layer crates, next to the
Laplace modules, with drivers shared where Section 6.2 allows.

| Crate | New for Helmholtz | Shared with Laplace |
| --- | --- | --- |
| `tetraleaf-math` | orthonormal real harmonics; j_n, h_n, i_n, k_n for real and complex arguments, with the Yukawa scaling; orthogonal rotation blocks at any degree | `RealScalar`, the index layout, the low-degree rotation recursion (reference and generator) |
| `tetraleaf-ref` | direct-sum oracle for G_k; reference P2M … L2P; direct and RCR translations; the diagonal form in extended precision | test infrastructure |
| `tetraleaf-tables` | per-level coaxial, rotation, transfer-function (per class) and quadrature tables; per-level cache keys | the versioned cache, canonical frames, V-list and octant geometry |
| `tetraleaf-simd` | Helmholtz and Yukawa pair arithmetic (sincos, exp) | ISA dispatch, chunk layout, accuracy harness; the P2P loop skeleton (chunking, masking) generic over the pair kernel, if the C3S.4 gate holds |
| `tetraleaf-kernels` | device kernels for complex planes, the complex (S\|R) step, diagonal M2L, transforms, Helmholtz and Yukawa P2P, leaf operators with radial recursions; cubek-fft if S5 adopts it (a new dependency, D10) | GEMM kernels where the stacked form applies (Section 6.5) |
| `tetraleaf-exec` | `HelmholtzOperator<T, K>`, `HelmholtzM2l`, the classifier and the per-class rule, the builder with the leaf rule, the high-frequency levels; the host FFT back ends behind a trait of its own, FFTW only behind the optional `fftw` feature (Section 6.7) | `Fmm` plumbing, leaf-scaled loading, tuner and table-cache machinery, MPI and device hooks; from H2, the host drivers of Dense, Classes, Rotation and Batched, generic over the kernel, if the rule of Section 2 holds |
| `tetraleaf-octree` | only if missing: an optional maximum leaf width, defaulting to none (Section 3.7) | everything else |
| `tetraleaf-validate`, `tetraleaf-bench` | the reference workloads of Section 9.1 and their calibrations; a problem-file version with k and complex charges | harness, distributions, reporting, `--write-problem` and `--check-output` |
| `tools/fmm3d/`, `tools/fixtures/` (not crates) | `hfmm3d` in the driver; a fixture generator that runs it | T9's pinned build, driver, `run.sh` steps (`problems`, `sweep`, `match`, `time`, `crosscheck`) |
| `spikes/` (a workspace of their own, `spikes/Cargo.toml` with `spikes/Cargo.lock`, outside the root's, so never in CI nor in the root `Cargo.lock` (amended at CHA.1); S9 outside both, with a `[workspace]` table of its own, CH0.9) | S1–S9 | — |

Nothing in `tetraleaf-plan` changes. Proposal B (separate crates `fmm-helmholtz-*`) isolates
more but duplicates the build and test plumbing; decision D2.

### 6.2 Sharing code with Laplace

Rule of two: a shared skeleton is extracted from Laplace code only when its second user
is being built, and only if the pull request meets constraint 1 of Section 2. Before
that, nothing in Laplace is generalised in advance.

**Where sharing pays, and where it does not:**

| Part | Shared skeleton | Kernel-specific | Expected gain |
| --- | --- | --- | --- |
| Yukawa host M2L, M2M, L2L (Dense, Classes, Rotation, Batched) | the drivers: batch walking, gathers and scatters, threading, charge vectors, scratch | tables per (level, offset); coaxial coefficients; the cube-group coefficient transforms of Classes in the orthonormal basis; leaf radial functions | large: Yukawa is real with (p + 1)² storage, as Laplace |
| Helmholtz low-frequency levels | the same drivers, with complex expansions as two real columns per vector; for real k, M2M and L2L as real operators on those columns | the epilogue that combines the four real products of a complex M2L; complex (S\|R) coefficients | moderate |
| Helmholtz high-frequency levels | none (RCR classes reuse the low-frequency Rotation driver) | transforms, diagonal M2L, signature scratch, the per-class rule | none |
| P2P (`tetraleaf-simd`) | chunking, masking, ISA dispatch | the pair arithmetic | moderate |
| Leaf operators | per-particle loops, leaf-scaled frames | harmonics and radial recursions | small |
| Device | launch and buffer plumbing (already shared) | kernels; at most a comptime kernel parameter | small |

**The shape of the abstraction** (a sketch, not an API): the shared drivers take a kernel
type that supplies, at compile time, what differs.

```rust
/// What a translation kernel gives the shared host drivers (sketch).
pub(crate) trait TranslationKernel<T: SimdScalar> {
    /// Real columns per expansion and vector: 1 for Laplace and Yukawa, 2 for complex.
    const PLANES: usize;
    /// Whether M2M and L2L coefficients are real: Laplace, Yukawa and real k.
    const REAL_SHIFTS: bool;
    /// Degree on a level. Laplace returns the p its drivers receive today; where a
    /// Laplace inner loop is specialised on p at compile time, the kernel supplies it
    /// as a const generic instead (CH2.0 states which applies).
    fn degree(&self, level: usize) -> usize;
    /// The dense M2L table of an offset on a level; Laplace ignores `level`.
    fn m2l_dense(&self, level: usize, offset: usize) -> &[T];
    // octant tables, rotation and coaxial tables, leaf functions, the complex epilogue …
}
```

For Laplace the level argument is dead code after monomorphisation and `PLANES` is the
constant 1, so the generated loops are the ones the code has today; condition 4 of
constraint 1 checks that rather than assuming it. The complex case reuses the column
structure of several charge vectors (CONVENTIONS §3.13, C6.3): each vector's real and
imaginary planes are two columns. In Dense and Batched the products with [A_r; A_i] give
the four real products, which are accumulated over the offsets of a target and combined by
a kernel-specific epilogue once per target (Section 6.5). In Rotation the real blocks, and
for real k the real coaxial steps of M2M and L2L, act on both columns; only the (S|R) step
of the M2L is complex. The `#[target_feature]` functions of `tetraleaf-simd` keep the loop
skeleton inside them and take the pair arithmetic as `#[inline]` trait methods, so it
inlines into the feature context.

**Pitfalls the pull requests must show they avoid:** strides or plane counts that become
runtime values in inner loops; arithmetic that no longer inlines into a
`#[target_feature]` function; a changed order of operations or a new fusion of a multiply
and an add (which changes Laplace's bits); more CubeCL kernel variants than the autotune
cache and build times can carry.

**The real cost is re-verification, not run time.** Changing Laplace code means re-running
its gates on the M3 Max, locust and Kathleen, and re-measuring the tuner's cost constants and
the node budgets where timings move. CH2.0 carries that cost for the real drivers, CH3.5
for their extension to complex expansions.

**The order:**

1. **H2 (CH2.0):** make Laplace's real host drivers generic over the kernel and build Yukawa
   on them. If the pull request fails constraint 1, Yukawa gets copies and Laplace is left as
   it was.
2. **H3 (CH3.5):** if CH2.0 produced shared drivers, build the complex low-frequency
   operator on them by adding the two-plane case and the epilogue. That is again a change to
   Laplace code and meets constraint 1 again; if it fails, the complex operator gets its own
   drivers.
3. **Never** for the diagonal form of the high-frequency levels.

### 6.3 The operator

`HelmholtzOperator<T: RealScalar>` implements `FmmOperator` with `Value = T` (amended at
CH2.1b; the draft's sketch was `HelmholtzOperator<T, K: Wavenumber>`, K a type parameter). The
kind of k (real, complex, Yukawa) is a field resolved at build, read once per level call or leaf
body and never in an inner loop, so it is resolved above the inner loops; the real shifts of
Section 3.1 are a property of the tables built for the kind. Measured at CH2.1b: the complex
path's evaluation 1.003–1.015× (geometric means; within run-to-run spread) with Yukawa added
(`tetraleaf-validate/results/helmholtz-ch2-1b.md` §5). Decision D4, signed off at CH2.1b. Yukawa's
complex charges are its real path's 2m real vectors, each a one-plane expansion.

- `multipole_size(level)` = (p_l + 1)² m on the real paths with real charges (Yukawa; real
  k), else 2(p_l + 1)² m; `local_size(level)` = (p_l + 1)² m for Yukawa with real charges,
  else 2(p_l + 1)² m; m the number of charge vectors.
- Inputs and outputs in split planes as §3.15 item 9: charges (q_r, q_i) per vector, or q
  alone with the real-charge flag; potentials and gradients as split planes.
- It owns the per-level strategy, the per-(level, class) M2L choice of the high-frequency
  levels, the per-level tables (or references into a shared table object) and the scratch of
  the high-frequency levels (signatures of one level at a time).
- Level calls follow the batches of `tetraleaf-plan` exactly as `LaplaceOperator`'s do: M2L by
  target rows on the host, by offset groupings on the device, each target's contributions
  added in a fixed order (Section 5.4), so determinism and rank invariance follow as for
  Laplace.
- On a pruned level (Section 5.5) the M2L, M2P and P2L calls are empty, the M2M and L2L
  calls above it are skipped and its buffers are zeroed; the plan is unchanged.

The builder takes k, the tolerance and the domain, sets the leaf rule of Section 3.7,
resolves p_l, the regime, the per-class choice and the strategy per level, and builds or
loads the tables.

**Table cache.** Tables are cached per level, keyed by (path K, k w_l as the bits of its
real and imaginary parts, p_l, the per-class choices, the grid N_φ, precision, the
calibration-table version, the convention version). Since doubling kD moves every level
down by one, a frequency sweep in octaves reuses every level's tables except the new top
level's. The on-disk cache is bounded by a byte cap with least-recently-used eviction, set
in the builder, because a sweep would otherwise grow it by the tables of every frequency.
Their build cost is reported per frequency (Section 7).

As built (amended at CH2.2a): the cache is in memory, one store per process (per rank),
`tetraleaf_tables::helmholtz::store::TableStore`, shared by the builds that name it
(`HelmholtzFmmBuilder::table_store`), with the byte cap and least-recently-used eviction above;
no on-disk store. Its keys are those of each part of a level's tables (k̂_l as bits, the degrees,
the shift's integer class; the y-blocks by degree and angle alone), so the calibration and
convention versions, which only an on-disk store needs, are not in them. Measured on W1 at 10⁶
points on Kathleen (`tetraleaf-validate/results/helmholtz-ch2-2a.md`): an octave reuses every RCR
part but the new top level's, yet the top level holds 77–80 % of the RCR tables' cost, so a warm
octave's RCR tables take 0.88–0.94× the cold wall time at kD 500–1000 (the build 0.96–1.00×); the
same k again takes 0.66× the build (kD = 1000). An on-disk store would serve repeated processes
at one k; it is left to a later task if a user needs it. CH2.2a stores the RCR tables; CH2.2b the
M2L families'.

Two `Fmm`s at two tolerances on one tree (an accurate one for the outer solve and a cheap
one inside a preconditioner, which Gumerov and Duraiswami found worth a 3× in time) should
share the plan and the points; the builder allows that.

### 6.4 Strategy selection

Per level, as Laplace's `Auto` on a node: the regime first (Section 3.6). On high-frequency
levels, per offset class, the diagonal form or RCR by the bound of Section 3.6 and by
measured time, and for the level as a whole signatures or not, by time and by the node
budget, in which the signature scratch counts like tables (Section 7). On low-frequency
levels, among Rotation, Dense, Classes, Batched and the exponential M2L, by the node budget
of node-m2l.md (bytes of a rank and of a node) and by measured cost constants. Dense never
resolves on a level whose tables exceed the budget. The exponential M2L was opt-in until
CH6.2 had measured it; since D8's sign-off (2026-11-08, CH6.2h) `Auto` takes it first, on the
levels of Section 5.3's rule, with no term for the level's boxes. On the other levels Batched
runs where its tables are read for enough columns: since CH4.0, where m̂, the level's V pairs
over its blocks' table reads estimated from the global tree, reaches m*(p) of the machine class
(measured per pair and per level, agreed over the ranks), and p_l is at most its crossover;
Rotation else. The choice reads no thread count (constraint 2); instead Batched's level call
narrows its blocks on levels of fewer blocks than threads, with no bit changed (constraint 9 as
amended at H6.G). Since CH4.0m a level of one block (at most 64 boxes; level 2 of a full tree) runs
Rotation whatever m̂ (amended at CH4.0m): narrowed to eight blocks its level call re-reads the tables
per block and lost to Rotation by 2.1–60× at full threads on AVX-512 and NEON; at one thread such a level
can favour Batched (1.30× on W3 kD = 10 at 10⁻³ under the harness's settings), which a choice that reads
no thread count gives up (`tetraleaf-validate/results/helmholtz-ch4-0m.md`). The dense, class and Batched tables of a rank take at most the node budget
over the ranks per node (8 GiB by default, at most 1 GiB a rank), so the levels a rank batches
depend on the ranks per node, as for Laplace's node rule (amended at CH6.2h and CH4.0). Since
CH8.0d the tables (the matrix families', the diagonal form's and RCR's) are by default one copy per
node where a node holds more than one rank (`NodeTables::Auto`), and that copy takes at most the
node budget undivided, so the levels of the tables no longer depend on the ranks per node there (the
waves', RCR's and the signatures' own scratch stay divided); at one rank per
node they stay per rank (amended at CH8.0d: per node 0.35–0.52× the memory of private copies at
40 × 1 on Kathleen, 1–2 % above at one rank per node).
Since CH4.3b2c the diagonal form's time rule (`HelmholtzDiagonal::Auto`) is the builder's
default (amended at CH4.3b2c): on a level in its range (k a ≥ 2.8) the bound's classes take the
form where a cost model of whole level calls per machine class (fitted at one rank per node) puts
it below the level's other M2L on the level's agreed V lists, RCR's or, on a level of D8's rule,
the waves' at the resolving degree (then the cheaper of the form and RCR); the form's scratch at
most the node budget over the ranks per node, else RCR whole on every rank. So the levels it takes
depend on the machine class and, where the budget binds, on the ranks per node; its costs at many
ranks per node are CH4.3f's.

### 6.5 Device path

- **Split planes, real kernels.** A complex product Y = A X with A = A_r + iA_i is one real
  GEMM of the stacked table [A_r; A_i] with the columns [X_r, X_i], followed by an epilogue
  that forms Y_r = A_r X_r − A_i X_i and Y_i = A_i X_r + A_r X_i. That reuses the
  hand-written comptime-p GEMM without duplicating table storage; a dedicated complex
  kernel (3M, or fused complex FMAs) replaces it only if it measures faster.
  The device takes neither the stacked table nor the 2n × 2n real block form (amended at CH7.1c): a level whose
  host M2L is Batched's or Dense's runs Laplace's square grouped GEMM unchanged on the split planes as columns of n
  values, each real product of a pair an entry of its own and the offset's tables its groups (A_i, A_r, −A_i for
  two multipole planes; A_r, A_i for one; Yukawa's A), so each local plane takes the host's products in the host's
  order with no epilogue. The two-plane levels store −A_i beside A_i, 1.5 times Batched's table bytes (about
  0.5 GB a level at p = 15 in f64); the GEMM's largest order, 441, leaves p > 20 on the host, and Classes' levels
  stay there.
- **Rotation and coaxial kernels.** Real orthogonal blocks on both planes; for real k and
  Yukawa the coaxial step of M2M and L2L is real as well. Only the (S|R) step of the M2L,
  and every step for complex k, is a small complex kernel per order.
- **Diagonal M2L** is an elementwise complex multiply-add per (target, offset) over the
  signature samples: a gather kernel, bandwidth-bound. The transfer function of an offset
  is the class's, read through the class permutation and materialised once per offset
  group.
- **Transforms** S ↔ F: per order m, a Legendre matrix times all boxes of the level (GEMM);
  in φ a batched FFT from cubek-fft if spike S5 adopts it, else a DFT written as a GEMM
  (Section 6.7). Under D10's GEMM the device takes the host's φ grid, and its signatures agree
  with the host's to rounding (≤ 6 u, CH7.4a); the locals of a diagonal level do not, since the
  transfer function amplifies two rounding orders: they agree to a fraction of the class bound E
  of Section 3.6 (≤ 0.033 E measured, CH7.4a–b), as the host's own product and rustfft φ steps
  do (amended at the H7 gate).
- **Residency.** At H7's close the multipoles and locals stay in the evaluator's host stores,
  and each device level call uploads the region it reads or adds into and downloads what it
  added (CH7.1a's plan, CH7.3d), so every exchange of several ranks runs on the host stores
  unchanged. CH7.6 measured that as the device's main cost: up to 14.5 GB up and 7.7 GB down
  per evaluation, P2M, P2L, L2L and M2M 4–10× the host's at one rank × 72 threads, the
  evaluation 1.18× the host's. Expansions resident on the device, as Laplace's, are the
  roadmap's CH7.8 (amended at the H7 gate).
- **P2P.** Helmholtz and Yukawa pair kernels in real arithmetic (sincos and exp on split
  planes), under an accuracy contract like the host's, with the phase range of
  Section 3.7 (CH7.2).
- **Leaf operators.** P2M, L2P, M2P and P2L with the harmonic and radial recursions in real
  arithmetic, one thread per particle or target, as Laplace's (CH7.3).
- **Exponential M2L** on the device if D8 adopts it on the host (CH7.5d), on the merge and
  shift kernels that CH7.5a–c build and measure for Laplace's plane-wave M2L first (amended
  at CH7.5a).
- **Precision.** f64 on CUDA and the CPU runtime. f32 (Metal) only for low-frequency
  configurations whose p_l and arguments pass the f32 accuracy contract; high-frequency
  classes in f32 at ε ≥ 10⁻⁴ for real k and weak damping by the bound of Section 3.6 (D3,
  signed off 2026-11-06 from S6), the others on RCR or in f64. At H7's close the Helmholtz
  device path is f64 only, on CUDA and the CPU runtime: f32 and Metal are refused at build, and
  the f32 contracts are the roadmap's CH7.7 (amended at the plan of 2026-12-12). Amended at CH7.7:
  f64 and f32 on CUDA, f32 on Metal, every kernel generic over the precision; f32 at ε ≥ 10⁻⁴ under
  the host's contract (CONVENTIONS §3.15, "Range (f32)"); the device f32 FMM's errors within 1.02× the
  host f32 FMM's on the cases of `helmholtz_device`.

### 6.6 Distributed path

- Variable expansion sizes per level are already supported by the exchanges of
  `tetraleaf-plan`; the locally essential set and the owned top tree carry over.
- **The replicated top needs a byte cap, not a box cap.** Phase 5S replicates at most 4,096
  boxes. With Helmholtz the top levels are the large-p levels. At ε = 10⁻⁶ the complex f64
  multipoles of levels 2 to 4 take, on every rank:

  | Workload | kD = 200 | kD = 500 | kD = 1000 |
  | --- | --- | --- | --- |
  | full cube | 80 MiB | 237 MiB | 662 MiB |
  | W1 sphere surface (Section 9.1) | – | 93 MiB | 268 MiB |

  These are the initial model's (the formula's p); the census gives 67 and 212 MiB on W1 at kD = 500 and 1000, and
  CH8.1a measured 58–65 and 187–208 MiB per rank (amended at the HR, H0 and H8 gate).
  Real multipoles (real k with real charges) halve these. A node with R ranks holds R
  copies: with 40 ranks per node, the full-cube top at kD = 1000 is 26 GiB per node and
  W1's 10 GiB. The node budget of node-m2l.md therefore counts the replicated top with the
  tables, and above the cap the top boxes travel along the forwarding tree instead of being
  replicated (CH8.1). Measured at CH8.1a (amended at CH8.1a; tetraleaf-validate/results/helmholtz-ch8-1a.md):
  with the box cap alone the top's all-gather buffer is 58–208 MiB per rank on W1 and W3 at
  kD = 500 and 1000, not shrinking from one Kathleen node to four, 20–43 % of a node's peak
  resident memory at 40 ranks per node. The cap, signed off: the all-gather buffers of a node
  at most 1 GiB, each rank's at most 1 GiB over the ranks per node, the most-read boxes first (amended at CH8.2: 4 GiB
  per node, tetraleaf-validate/results/helmholtz-ch8-2.md §6, where at kD = 1000 the multipole exchange's buffers under
  1 GiB, 5.7–8.1 GiB per node, outweighed the larger top's; amended at CH8.9: 1 GiB per node again,
  tetraleaf-validate/results/helmholtz-ch8-9.md, where with the exchange holding one level's buffers, below, 1 GiB gave
  the lower node peak in every case, 1.2–2.8 GB lower, and no slower time, −1.1 % within a 2 % margin);
  Laplace keeps the box cap alone (CH8.1b). The multipole exchange's buffers are not under the cap: 5.7–8.1 GiB per node
  at kD = 1000 at 40 ranks per node, 6.7–10.8 GiB at 160 (CH8.2 §4, counted); bounding them is the roadmap's CH8.8,
  off the list (amended at the HR, H0 and H8 gate). Since CH8.8 the Helmholtz FMM's exchange holds one level's buffers
  at a time (`MultipoleBuffers::Shared`, one scratch and one receive buffer each sized to the largest level): a bound by
  the largest level, not a configured cap, 0.33–0.37× the values per node on W1 at kD = 1000 under the 4 GiB cap and
  the node's peak 1.4–2.2 GB lower (tetraleaf-validate/results/helmholtz-ch8-8.md); Laplace keeps every level's (amended
  at CH8.8).
- **Decided at CH8.1a** (amended at CH8.1a): on high-frequency levels ranks exchange
  multipoles and convert to signatures locally, not signatures. Measured, a signature holds
  7.75–7.98× a multipole's values on every level with the diagonal form; since CH8.0c2a the
  signatures of a node's sources are formed once per node, so the conversion is not repeated
  per rank. With the product transform, or with per-box FFT plans under the preconditions of
  Section 6.7 (one FFTW build and SIMD class on every rank, plan fingerprints compared at
  build), a signature recomputed on another rank is bit for bit the same, so the choice keeps
  rank invariance. (Before CH8.1a an open question for CH8.1.)
- **The shared ancestors' locals on one rank each** (amended at CH8.6b;
  tetraleaf-validate/results/helmholtz-ch8-6.md): the `Global` boxes above the coarse blocks of several ranks had their
  L2L, M2L and P2L rows on every sharer, 25–52 % of the ranks' modelled compute and 32–64 % of the busiest rank's on W1 at
  kD = 500 and 1000 from one Kathleen node to four (CH8.2; corrected at the HR, H0 and H8 gate). Each one of level 2 or finer is now formed by one sharer, chosen at build by the cost
  model's weight of its rows and balanced per level, and copied exactly to the sharers that read it (CH8.6a's
  `PlanRules::global_locals`; copies only, so every output bit for bit). The Helmholtz default by the reading signed off
  at CH8.6's plan: the evaluation 9–20 % faster at 4 × 40 on W1 and W3, AVX-512 and AVX2, and 2–13 % at one and two nodes;
  Laplace does not take it.
- Rank invariance is required as for Laplace: every reduction in fixed order, and every
  decision data-independent (constraint 9).

### 6.7 Fourier transforms

**Where an FFT pays.** Only in the φ step of the conversions S → F and F → R on the
high-frequency levels (Section 5.4), and later in the Cecka–Darve upgrade. Laplace, the
low-frequency levels and the exponential M2L do not use one, and nothing in Laplace changes.

Per box, the Legendre step in θ costs about 2P³ complex multiply-adds whichever way φ is
done. The φ step maps 2P − 1 modes on each of the 2P − 1 rings to N_φ ≈ 4P samples: about
16P³ as a product, about 2P · (N_φ/2) log₂ N_φ as an FFT. An FFT therefore cuts a
conversion by 5–8×. The diagonal M2L is unchanged and grows with the grid, so the gain per
box is smaller. Cost per box of a high-frequency level (forward and inverse conversion and
a diagonal M2L with 189 sources), in millions of complex multiply-adds, an FFT butterfly
counted as one, before any measurement of efficiency:

| p | power-of-two padding | DFT as a product | power-of-two FFT (cubek-fft) | FFT on smooth sizes (FFTW) |
| --- | --- | --- | --- | --- |
| 33 | 1.88× | 3 | 4 | 2 |
| 50 | 1.25× | 9 | 6 | 5 |
| 82 | 1.54× | 31 | 19 | 13 |
| 144 | 1.77× | 141 | 71 | 46 |
| 261 | 1.95× | 749 | 286 | 185 |

(Padding relative to the multiple of 4 above 4P − 3.) The column "DFT as a product" counts the
φ step without the grid's symmetries in complex arithmetic. As built at CH4.1a (amended at
CH4.1a; `tetraleaf-validate/results/helmholtz-ch4-1a.md`) the product needs far less: the cos and
sin are real, so the φ step is two real transforms of each ring's sums; the parity of the
Gauss–Legendre nodes halves the Legendre step; and, N_φ being a multiple of 4, every azimuth
is ±φⱼ + qπ/2 of a base azimuth j ≤ N_φ/8, which quarters the φ step. That is about 2P³ + 8P³
real multiply-adds per conversion, against about 68P³ real ones in the count above. Measured on
one core of locust and of Kathleen, a box's S → F and F → R cost 1.5–2.8 RCR pairs at p = 66–135
and about one at p = 245. W1 at kD = 500's high-frequency levels run 5–16× faster than with RCR
(modelled from measured times). An FFT, which replaces the φ step alone, then saves about 1–2 %
of the whole run (kD = 1000: about 2 %), so the product stays the default and the FFT back end
optional (CH4.6a, CH4.6b). One measured point, indicative
(RLST's design, Section 10.2): one forward φ transform of one box at p = 144, 289
transforms of length 588, took about 0.59 ms on one AVX2 core with Ubuntu's FFTW 3.3.10,
and 1.23 ms with FFTW built without SIMD. The effect on a whole run is bounded:
it lowers the cubic term in kD (Section 7), which is negligible below kD ≈ 200 and grows
from several hundred on, and only on levels and classes that use the diagonal form
(Section 3.6).

**Not on the critical path.** No phase depends on an FFT. The transform written as a
product is complete, the default, and the reference against which every other back end is
tested. Spike S5 (cubek-fft) is assessed against the product in f64 and against an
extended-precision DFT, not against FFTW. The RLST rework (Phase HR) is done, in RLST
0.11.0 (2026-10-25) and 0.12.0 (2026-10-26); only CH4.6b, the optional FFTW back end, uses
it, through CHR.2 and CHR.3 (CH4.6 split at CH0.9: CH4.6a rustfft, CH4.6b FFTW).

**Grid sizes.** N_φ ≥ 4P − 3 is a per-level choice, recorded in the table cache key: on
the host a multiple of 4 whose other prime factors are at most 7 (580 → 588, 1048 → 1080;
204 → 216 at p = 50), at most about 10 % above 4P − 3 from p ≈ 33 and 7 % from p ≈ 82; on
a device level that uses cubek-fft, a power of two (1.25–1.95×). The transform written as a
product works with either. The padding enters the memory of signatures and transfer
functions (Section 7). The product as built at CH4.1a does not use the smooth size (amended at
CH0.9; `spikes/fft-plans/SPIKE_REPORT.md` §5–§6): its N_φ is `azimuth_count`, 4P − 3 rounded up
to a multiple of 4 (580 at p = 144, and 580 = 4 · 5 · 29). On that size an FFT took up to 8.7×
(FFTW) and 3.9× (rustfft) its time on the smooth one, and still mostly beat the product's φ step;
the smooth size costs up to 5.9 % more samples at p = 33–261. Which grid a level with an FFT
uses, the product's or the smooth one under its own table cache key, is chosen by the FFT back
end's task (CH4.6a) from a level's measured time. Chosen at CH4.6a2 (amended at CH4.6a2;
`tetraleaf-validate/results/helmholtz-ch4-6a2.md`): rustfft runs on the product's grid at every
level; the smooth grid, priced per level on Kathleen and locust, changed an evaluation by
1.000–1.005× (its pairs' extra samples cost what the faster FFT saves, and on NEON rustfft is often
slower on it), so no level uses it and no second set of tables is built (CH4.6a3 closed unrun).

**Plans per box.** A box's φ step is one plan of 2P − 1 rings of length N_φ (FFTW's
howmany = 2P − 1, or 2P with one zero ring if S9 finds an even batch faster), fixed per
level, made once for alignment class 0 and executed on the box's own aligned buffer by
whichever worker holds the box. FFTW, like any planner, may choose different codelets,
including SIMD across the batch dimension, for a different howmany, stride or alignment
(RLST's design, Section 3 item 7: for length 588, the plan for 288 transforms differs from
the plan for 289). A plan over all boxes of a level, or over chunks of varying size, would
therefore make a box's bits depend on how many boxes its rank owns and on how the batch is
split, which breaks constraint 2. One plan per (level, N_φ), executed box by box, avoids
that by construction. S9 confirmed it (amended at CH0.9; `spikes/fft-plans/SPIKE_REPORT.md`
§3, §4 and §6): 2P − 1 rings, since 2P ran at 0.99–1.01× the time and is not adopted; a box's
bits the same at every batch position, batch size and thread count and in fresh processes, on
the M6, locust and Kathleen, for FFTW and for rustfft. On those FFTW builds no plan over the
batch, other ring stride, alignment class 16 or 2P rings changed a box's bits either (FFTW loops
a one-ring plan over the rings); the rule stands, since another build may differ.

With RLST 0.12 (`rlst::fftw`): a layout from `Layout::along_axis` over the box's
[N_φ, 2P − 1] buffer, a c2c plan from `Planner::<f64>::new()`, whose rigor is
`Rigor::Estimate`, executed with `Plan::execute` on RLST views or slices. Execution takes no
lock and checks each buffer against the plan, at about 0.1–0.15 µs per call since 0.12, well
under 1 % of a box's transform. The scratch is interleaved complex: RLST measured split
plans at 1.5–2.8× the time of interleaved ones on a SIMD build of FFTW, and a copy of split
planes into interleaved scratch at 1.01–1.08× (RLST `docs/fftw/F8b-benchmarks.md`, at
N_φ = 140 to 1080), and the φ step scatters 2P − 1 modes into N_φ slots anyway. Buffers come
from RLST's aligned allocation at `FFTW_ALIGNED` = 64 bytes. An interleaved f64 box buffer
takes 16 N_φ (2P − 1) bytes, a multiple of 64 since N_φ is a multiple of 4, so the boxes of a
level packed back to back in one aligned allocation all stay in class 0. The per-thread scratch
holds two boxes, the synthesis input (zero outside the mode slots, zeroed once) and the analysis
output, or the input is re-zeroed before each synthesis; S9 measured split plans at 0.92–1.43×
(locust) and 0.96–2.30× (Kathleen) the time of interleaved ones (amended at CH0.9).

Plans are made once per operator build, dropped with the operator and never written to the
table cache, since FFTW plans are not portable data. tetraleaf uses no wisdom and never calls
`Planner::threads`; if an embedding application enables RLST's `fftw_threads`, tetraleaf's
plans stay single-threaded (RLST tests that threaded planning leaves single-threaded plans
unchanged).

**Determinism and its preconditions.** RLST's rule: two plans give the same bits when they
have the same layout, alignment classes, options and thread count, were made with the same
FFTW build on a CPU with the same SIMD support, and found the same wisdom in the process.
Wisdom is process-global, so an application that plans size N_φ with `Measure`, or imports
wisdom, on some ranks changes tetraleaf's `Estimate` plans on those ranks only. The builder
therefore all-gathers each level's `Plan::fingerprint` (one u64 per level) and, if the ranks
disagree, every rank runs that level's φ step as the product: a collective decision on
inputs that do not depend on the data (constraint 9). The machines of record run one FFTW
build on nodes of one SIMD class (CHR.4 records both). Spike S9 confirms on the machines of
record that a box's bits do not change with its position in a batch, the batch size, the
thread count or the process, and measures the per-box overhead.

**Host back ends.**

1. **The transform as a product** (default, always built): no dependency, the reference,
   the path of every default build and of CI's default jobs.
2. **FFTW through RLST 0.12**, behind the optional `fftw` feature of `tetraleaf-exec`, defined
   as `fftw = ["rlst/fftw_system"]` (CH4.6). `fftw_system` is RLST's only back end and
   implies its `fftw` feature; `fftw` alone is a compile error. It links the system's FFTW,
   version 3.3.4 or later (3.3.10 recommended), in **both precisions** (`fftw3` and
   `fftw3f`, found by pkg-config, with a Homebrew fallback path on macOS). A machine without
   a system FFTW has no route to the feature, which is acceptable for an optional back end.
3. Possibly a pure-Rust FFT (for example rustfft, MIT or Apache-2.0, any length, with NEON
   and AVX code paths), which would give a fast default without FFTW; S9 measures its time
   and whether its plans are deterministic per box (its planner chooses by length and CPU
   features); decision D7. On the M3 Max it may beat FFTW: Homebrew's FFTW on Apple silicon
   is built without SIMD (RLST `docs/fftw/F8b-benchmarks.md`).

D7, signed off at CH0.9 (amended at CH0.9; `spikes/fft-plans/SPIKE_REPORT.md` §6): the product
stays the default and the reference on every machine, since an FFT saves about 1–2 % of a run.
rustfft is the one optional FFT back end, behind an optional feature of `tetraleaf-exec`
(CH4.6a): deterministic per box on the M6, locust and Kathleen, and 0.14–0.32× (locust) and
0.05–0.11× (Kathleen) the product's φ step on the smooth grid, against FFTW's 0.10–0.25× and
0.04–0.14×, without a system library or the GPL. rustfft has no plan fingerprint, so CH4.6a
all-gathers its version, N_φ and the dispatched CPU features at build and runs the product on
every rank where they differ, and measures the M6, which S9 did not time. FFTW (item 2; CHR.3,
CH4.6b) stays in the plan, off the priority list.

The back ends sit behind a small trait internal to `tetraleaf-exec`; RLST provides none (its
DF4). RLST ≥ 0.11 has no MKL back end (its DF5), so draft 0.7's D13 is withdrawn.

**FFTW stays optional.** Required, and checked in the pull requests of CHR.2, CHR.3 and
CH4.6:

- the `fftw` feature is off by default, in no default feature set, and enabled by no crate
  of the workspace; a default build links no FFTW, as today (tools/kathleen/README.md);
- a `cargo deny` licence check on the default feature set runs in CI (added in CHR.2; CI
  has none today), so that a GPL crate entering the default dependency graph fails the
  build; the `fftw` job runs it with the feature, with a clarification entry for fftw-sys,
  which declares its licence through a `license-file`;
- `cargo tree -e normal` on the default members lists no fftw-sys (the lock file is no
  test: Cargo resolves it over every feature of every workspace member);
- everything works without it: the product path is complete, and the feature only changes
  the back end of the φ step;
- one CI job builds and tests with the feature (CI already installs `libfftw3-dev`; the
  job adds `pkg-config` and reports `pkg-config --modversion fftw3 fftw3f` and
  `rlst::fftw::version()`, as RLST's CI does), the default jobs without it;
- the docs.rs metadata lists the features it builds explicitly, and feature-gated items
  carry `#[cfg_attr(docsrs, doc(cfg(feature = "fftw")))]`;
- benchmarks and results files record which back end ran;
- determinism holds within one build configuration; the FFTW and product back ends differ
  in the last bits, documented as such, and the Laplace outputs do not depend on the
  feature at all.

**GPL warning in the user documentation.** FFTW is licensed under the GNU General Public
License, version 2 or later; MIT's Technology Licensing Office sells non-free licences. The
repository is MIT OR Apache-2.0. A warning goes wherever a user can meet the feature: the
crate-level documentation of `tetraleaf-exec` (its section on features, with the
feature-gated items marked as above so docs.rs shows it), the repository README, the
documentation of the builder option that selects the FFT back end, and the comment on the
feature in `tetraleaf-exec/Cargo.toml`. Proposed wording:

> **Warning: FFTW is licensed under the GNU General Public License (version 2 or later).**
> The optional `fftw` feature links FFTW and the GPL-licensed fftw-sys bindings through
> RLST. tetraleaf itself is licensed MIT OR
> Apache-2.0, but a program built with this feature links a GPL-licensed library, and
> distributing such a program is subject to the terms of the GPL unless you hold a non-free
> FFTW licence from MIT's Technology Licensing Office. Cargo enables a feature for the whole
> build when any crate in the dependency graph requests it, so check your graph (for
> example with `cargo tree -e features`). The feature is off by default; without it the
> library uses its own transforms. This note is not legal advice; check the licences that
> apply to your use.

**RLST's FFTW interface (Phase HR, done).** RLST 0.10.2 planned in-place complex and
real-to-real transforms over a whole contiguous array, serialised planning with a mutex and
tied each plan to its array. Phase HR replaced that interface, as designed in
`rlst-fftw-design.md` (now in RLST's repository under `docs/fftw/`, draft 0.19, marked as
implemented). RLST 0.11.0 (2026-10-25) shipped it: every transform family (c2c, r2c, c2r,
r2r) on interleaved and split storage through guru64, in f32 and f64; plans independent of
arrays and executed on slices, RLST arrays and views from any thread; alignment classes;
fingerprints; wisdom; an optional `fftw_threads` feature; errors instead of `Option`;
determinism tested in fresh processes; and RLST's own GPL warning. RLST 0.12.0 (2026-10-26)
made the execution checks allocation-free and removed the unrelated `rlst::simd` module,
which matters to CHR.2. The repository moved to github.com/tbetcke/rlst in 0.10.3;
Codeberg and github.com/linalg-rs/rlst are archived. tetraleaf's needs, against 0.12:

| tetraleaf need | RLST 0.12 | Used by |
| --- | --- | --- |
| 1-D plans along one axis with a fixed batch (F1, F2) | `Layout::along_axis` on arrays and views; guru64 | CHR.3, CH4.6 |
| execution on new arrays from every rayon worker (F1, F4) | `Plan` is `Send + Sync`; execution takes no lock and checks each buffer | CHR.3, CH4.6 |
| interleaved scratch, or split plans (F3) | c2c on interleaved scratch, the choice above; `Planner::split_c2c` available, slower with SIMD | CHR.3, CH4.6 |
| alignment classes and aligned buffers (F1) | `AlignmentClass`, `PLAN_ALIGNMENT` = `FFTW_ALIGNED` = 64, `rlst_dynamic_array!(…, shape \| rlst::FFTW_ALIGNED)`, `AlignedDynArray` | CHR.3, CH4.6 |
| determinism (F4) | `Plan::fingerprint`; RLST's `fftw_determinism` test in fresh processes, at 9 rings rather than tetraleaf's 2P − 1 | CHR.3, CH4.6, CH8.1, S9 |
| the warning (F7) and a release (F8) | in the README, the guide, the module documentation and `Cargo.toml`; 0.11.0 and 0.12.0 | CH4.6 (tetraleaf's own warning); CHR.2 |
| later, two-dimensional transforms over (θ, φ) (F2) | `Layout::over_axes` | the Cecka–Darve upgrade |

r2c, c2r, r2r, wisdom and `fftw_threads` (F5, F6) are not used by tetraleaf. RLST's decisions
that matter here: DF3 (64-byte classes; tetraleaf allocates through RLST's aligned
containers), DF4 (no back-end-neutral trait in RLST; tetraleaf's is internal), DF5 and DF6
(only `fftw_system`), DF8 (FFTW 3.3.4 or later, 3.3.10 recommended). The open points that
RLST's design lists for tetraleaf (its Section 11) are answered in this draft: items 1 and 2 by
CH0.9 and the scratch choice above, 3 by the fingerprint check, 4 by using no wisdom, 5 and
6 by CHR.2, 7 and 8 by the host back ends above, 9 and 10 by the release, 11 by the
`cargo deny` entry, and 12 by the packed buffers above.

**Device: cubek-fft, after spike S5.** Read from the source of 0.3.0 and of the main branch
on 2026-10-20:

- fits: MIT OR Apache-2.0; 0.3.0 requires cubecl ^0.11.0, matching the workspace's
  `=0.11.0` pin and its cubek-matmul and cubek-std 0.3.0 (0.3.1, released 2026-10-20,
  requires ^0.11.1, so a bump of the pin; cubecl is at 0.11.3 since 2026-10-22); `cfft` takes separate real and imaginary
  tensors, the split planes of Section 3.3, and runs batched one-dimensional transforms
  along any dimension of a contiguous tensor; generic over `Float`, so f64 on CUDA and the
  CPU runtime; no atomics and no autotuning, so deterministic on a given device (whether
  it runs the shared-memory path or the four-step path depends on the device's shared
  memory, so different GPU models may round differently, acceptable since device results
  are checked within error);
- limits: **powers of two only** (asserted), so the grid is padded by 1.25–1.95× and the
  transform loses to the product near the smallest high-frequency p (p ≈ 33); **twiddle
  factors computed by cos and sin in every butterfly of every stage**, cheap in f32 with
  hardware special functions and expensive in f64, where they may cancel most of the gain;
  **f64 complex transforms untested upstream** (the `cfft` tests run f32 at a round-trip
  tolerance of 10⁻²).

S5 decides: f64 accuracy against the product in f64 and an extended-precision DFT, and time
against the transform as a GEMM, for N_φ = 64 to 1024 (amended at CH0.8b) at the batch sizes of S8's census,
on the GH200 and the CPU runtime, with the memory cost of the padding. If the twiddles or
the padding dominate, a twiddle-table variant and radix-3 and radix-5 support would remove
both limits, natural contributions upstream; until then, and on any level where padding
loses, the device uses the transform as a GEMM.

## 7. Cost and memory model

**The census's numbers (amended at CH0.8b).** S8's final pass (`spikes/census/SPIKE_REPORT.md` Part 2, CH0.8b) builds
each workload with the library's builder under its every default and reads its choices:

- the degrees of Section 3.5 (`DegreeRule::CALIBRATED`, raised to p_w below 10⁻⁶ on the levels with waves and on
  those the time rule took from them);
- the classes of Section 3.6 with S6's constants;
- `HelmholtzM2l::Auto`, the near rules, and the leaf rule of D11 (c_leaf = 4).

No FMM is evaluated. The figures are for one rank, AVX-512 (Kathleen), in complex f64; the other classes and every
case are in the report. Work is counted in 10⁹ complex multiply-adds by this section's convention: about 2P³ per RCR
pair; on a level with the diagonal form, (2P − 1) N_φ per diagonal pair and 2P³ + (2P − 1)² N_φ per converted box
each way. These are counts, not times. The initial model's tables (the formula's p, the bound with θ = 1, the
prototype tree), which these replace, are in the census's first pass (Part 1 of the same report).

**Per level, W1 at kD = 500, ε = 10⁻⁶** (N = 2.0 million, leaves on levels 5–6, 1.24–2.5 λ):

| Level | Box | p_l (formula) | Boxes | Mean V list | Multipoles | Regime | V pairs on RCR | Signature scratch (sources + targets) | M2L work (10⁹ complex multiply-adds) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2 | 19.9 λ | 129 (144) | 56 | 44.7 | 16.5 MiB | H | 0 % | 0.22 GiB | 4.74 |
| 3 | 9.9 λ | 71 (82) | 272 | 44.9 | 40.5 MiB | H | 0 % | 0.33 GiB | 4.11 |
| 4 | 5.0 λ | 41 (50) | 1,160 | 46.6 | 103 MiB | H | 0 % | 0.48 GiB | 3.78 |
| 5 | 2.5 λ | 26 (33) | 4,760 | 47.4 | 172 MiB | H | 0 % | 0.81 GiB | 4.55 |
| 6 | 1.2 λ | 17 (25) | 16,333 | 33.5 | 128 MiB | H | 0 % | 1.16 GiB | 4.45 |

The M2L totals 21.6 (the initial model: 164, of which 126 on its low-frequency levels 6–7). The default tree ends
where the diagonal form still pays, and the low-frequency work the initial model counted has become P2P on the
leaves: 4.7·10⁹ point pairs against 0.8 at c_leaf = 1. The P2P triples at 10⁻⁸ (12.9·10⁹), where the near rule moves
the level with waves wholly to P2P.

**W1 at kD = 1000** (N = 8.0 million, leaves on levels 6–7): levels 2–7 all diagonal at 10⁻⁶, M2L 122. Signature
scratch peaks at 4.62 GiB on level 7 (4.89 GiB on level 6 at 10⁻⁸). Multipoles and locals take 4.47 GiB (7.86 at
10⁻⁸, the raised degrees included), the tables 0.80 GiB, and the replicated top 212 MiB per rank (levels 2–4).

**The under-resolved volume** (W3 at 10⁶ points and kD = 500, the full cube's case): leaves on level 5 (2.5 λ).
Levels 2–4 are diagonal, with signature scratch at most 1.70 GiB (level 4). Level 5's V pairs go to P2P (5.8·10⁹
pairs), and the stores take 1.04 GiB. On the census's first-pass tree (c_leaf = 1) the same case needed 42 GiB of
signature scratch on level 6. Under the defaults that level does not exist.

What follows from these numbers:

- **Under the defaults, a surface's far field is high-frequency work.** On W1 at kD ≥ 50 and 10⁻³–10⁻⁶, every level
  with V pairs runs the diagonal form whole, down to 0.99–1.24 λ boxes. The time goes to the high-frequency levels,
  the P2P and the M2M and L2L: by the cost model at 10⁻⁶ (a model, not a measurement), M2L 48 %, P2P 22 %,
  M2M + L2L 21 % and the leaves 9 % on W1 at kD = 500. At kD = 1000, M2M + L2L is 31 %, with RCR's translations at
  p = 241 on level 2. On volumes the low-frequency levels run the exponential M2L and still carry most of the M2L
  (W3 at kD = 100: 49 of 50).
- **Signature scratch fits the node budget at one rank on every workload** (at most 4.9 GiB). It is a lower bound on
  the level call's scratch, by up to 1.6× on the top level (CH4.1b), and a level whose scratch does not fit runs RCR
  (Section 5.4).
- **The waves buffer can be the largest transient.** It reaches the 8 GiB budget on W1 at kD = 1000 at 10⁻⁸
  (12.4 GiB unbounded), sized for a level whose V pairs the near rule moved to P2P (the roadmap's CH8.5).
- **The replicated top** is 55–235 MiB per rank on W1 (levels 2–4 whole), 2.2–9.2 GiB per node at 40 ranks; CH8.1a
  measured it and set its byte cap (Section 6.6).

**H3 measurements (amended at H3.G).** The calibrated degrees of Section 3.5 on W1 at
kD = 500, 10⁻⁶, are 131, 72, 41, 25, 16 and 15 on levels 2–7, against the formula's 144,
82, 50, 33, 25 and 23 (the initial model's, census Part 1). Counted the same way (2P³ complex multiply-adds per RCR pair,
this section's box counts and V lists, every level on RCR as in H3), the low-frequency
levels 6–7 fall from 125.8 to about 36.7 × 10⁹ and levels 2–5 from 61.5 to about
37.0 × 10⁹: the low-frequency share of the far field from 67 % to about 50 %. This is an
estimate from the degrees, not a measured time. The premise of D6 holds in a sharper form:
most of D1's range lies at kD ≤ 100, where the levels are low frequency or intermediate,
and there, at tight ε, the FMM is slowest against FMM3D (H3 gate report,
`docs/helmholtz/gates/H3.md` §3.3). CH0.8b's final census (this section's head) replaced
those numbers, with the calibrated rule (`DegreeRule::CALIBRATED`) and the leaf rule of D11; this paragraph keeps the
initial model's counts (amended at the HR, H0 and H8 gate).

**H6 measurements (amended at H6.G).** The exponential M2L (Section 5.3) adds a transient that
the tables above leave out: the waves of one frame of the largest level with waves, 8.9 GB on
W1 at kD = 500 and 11.7 GB on W3 at kD = 100 at 10⁻⁶ when unbounded, against Rotation's peak
of 5.4 and 5.3 GB (CH6.2a). Like the signature scratch it counts against the node budget: the
level call runs by chunks of whole parents within `DEFAULT_PLANE_WAVE_NODE_BUDGET` (8 GiB per
node, divided over the node's ranks), bit for bit at every bound, at 1.03–1.04× the unbounded
time at one rank and 1.04–1.11× at 40 ranks per node. Below 10⁻⁶ the raised degree p_w of
Section 3.5 enlarges the stores of the levels with waves about 1.7–1.9×. The build at p_w,
FMM3D's tables parsed once and the RCR tables at p_w, takes 2–9× Rotation's and under 1 s on
cases of 10⁵ points (CH6.1h). The time: at 10⁻⁶ the exponential M2L takes 0.50× Rotation's
M2L on W1 at kD = 500 and 0.24× on W3 at kD = 100 (Kathleen, CH6.2c), and one evaluation of
W1 at kD = 500 22.4 s, our build apart, against FMM3D's 61.6 and 43.2 s per whole call, its
4.0 s setup included (CH6.2d); the rest of that
far field is mostly the high-frequency levels' RCR, H4's. At 10⁻⁷ and 10⁻⁸ on the same two
cases the default took 0.27–0.65× Rotation's evaluation, with a launch's peak resident size of
19–22.5 GB at one rank (H6 gate §8). CH6.2a's 8.9 and 11.7 GB were measured with `HelmholtzM2l::PlaneWave` forced on
the trees of that time. Under the defaults at 10⁻⁶, W1 at kD = 500 runs no waves and W3 at kD = 100 needs 1.56 GiB
unbounded; CH0.8b's census counts the waves buffer and the raised stores (above; amended at CH0.8b).

**H4 measurements (amended at H4.G).** The signature scratch held to this section's model: on
W1 at kD = 500 0.38–0.45 GB on levels 2–3 and 0.5–1.3 GB on levels 4–5 if every V pair ran the
diagonal form, against 0.28–1.26 GiB above; at kD = 1000 1.3–1.7 GiB on levels 2–4 and at most
5.0 GiB below, against the 5.0 GiB peak above (CH4.1b). Under the 8 GiB node budget every level
fits at one rank per node; at one rank per core (205 MiB per rank on Kathleen, 114 MiB on locust)
the coarse levels do not, and run RCR whole (§5.4; CH4.3b2c §7–§8). The transfer functions are
built by interpolation (§3.6) and sit inside the measured growth, not reported apart. Under the
defaults the FMM's resident growth on the node is 5.6–7.0 GB on W1 at kD = 500 and 21–29 GB at
kD = 1000 (8·10⁶ points), against FMM3D `fastker`'s peak of 9.7–27 and 45–118 GB; FMM3D's
`default` exceeds a 180 GB node at kD = 1000 (CH4.4a). The build grows with the top level's
degree, not N: 2.6–2.9 s on W1 at kD = 500, 16–19 s at kD = 1000, where the RCR tables of level 2
(p = 226–249 under the default; amended at H4.G) are 9.2–12.9 s and the build 40–67 % of build plus
one evaluation (CH4.4a §7), at 4 ranks × 10 threads; at one rank × 40 threads the build is
12.7–14.3 s, of which the octree, the routes and the plan take about 69 % (CH4.5 §5; CH4.0k). The
diagonal form cut the evaluation to 0.37× the previous defaults' on W1 at kD = 1000 and
0.47–0.74× at kD = 500 (CH4.3b2c), within CH4.0e's bound; at matched accuracy the FMM takes
0.13–0.18× FMM3D's call for N ≥ 10⁶ on one node (CH4.5).

The next three paragraphs (transfer functions, RCR, rotation blocks) keep the initial model's degrees, the formula's
p = 144 at kD = 500 and 261 at kD = 1000; under the defaults the top levels run p = 129 and 241, and the census counts
every table at 0.17 GiB (kD = 500) and 0.80 GiB (kD = 1000) per rank, one copy per node since CH8.0 (amended at the HR, H0 and H8 gate).

**Transfer functions on the high-frequency levels**, only for the classes that use the
diagonal form (counted here for every class; a hybrid level stores fewer):

| kD | Levels | p_l at the top | Nₗ at the top | 316 offsets | 34 classes | 34 classes, power-of-two grid |
| --- | --- | --- | --- | --- | --- | --- |
| 500 | 2 | 144 | 166,753 | 0.79 GiB | 0.08 GiB | 0.15 GiB |
| 500 | 2–5 | 144 | 166,753 | 1.18 GiB | 0.13 GiB | 0.21 GiB |
| 1000 | 2–6 | 261 | 546,535 | 3.75 GiB | 0.40 GiB | 0.76 GiB |

With the reflection classes this fits a node budget up to kD ≈ 10³; without them it does
not, so the classes are part of the first high-frequency implementation, not an
optimisation. Smooth host grids add at most about 10 %.

**RCR on the high-frequency levels.** The (S|R) tables of the classes that run RCR, a few
distances per level, take a few MiB (about 3 MiB per distance at p = 82). Their rotation
blocks are generated per level call above the degree set by S1. Stored, the full set would
be large: 15 distances take about 235 MiB at p = 144 and 1.4 GiB at p = 261, and the 47
polar angles of Rotation take 1.4 GiB at p = 144, so on these levels both are generated per
level call whenever many classes run RCR.

**Rotation blocks** per block set (one polar angle), f64: 0.09 MiB at p = 20, 0.4 MiB at
p = 33, 1.35 MiB at p = 50, 5.8 MiB at p = 82, 31 MiB at p = 144, 183 MiB at p = 261.

**Replicated top**: per rank as in Section 6.6, multiplied by the ranks of a node in the
node budget.

**Where the time goes** (rewritten to the census, amended at the HR, H0 and H8 gate). Gumerov and Duraiswami's fit of the matvec
time to A(kD)³ + B(kD)² gave B/A ≈ 1.4·10³, so in their runs the high-frequency asymptotics appear only near kD ≈ 10³
at 10⁻⁴, and below that the near field and the low-frequency M2L carry up to 90 % of the time. This library's defaults
do not reproduce that split on a surface: the leaf rule of D11 (c_leaf = 4) ends the tree where the diagonal form
still pays, so on W1 at kD ≥ 50 every level with V pairs runs the diagonal form whole, and the low-frequency work the
initial model counted has become P2P on the leaves. By the census's cost model at 10⁻⁶ (a model, not a measurement)
the time on W1 at kD = 500 goes 48 % to the M2L, 22 % to P2P, 21 % to M2M and L2L and 9 % to the leaves; at kD = 1000
M2M and L2L take 31 %. On volumes the low-frequency levels still carry most of the M2L (W3 at kD = 100: 49 of 50),
and there the exponential M2L and P2P set the performance. So for a surface the performance of this design is that of
its diagonal form, its P2P and its O(p³) translations on the coarse levels; for a volume, that of its P2P and its
low-frequency M2L.

**Build cost.** The transfer functions cost O(p³) per class and level (O(p²) with
interpolation in ŝ · t̂, if S6 shows it keeps the bound); the coaxial tables O(p³) per
level and distance; the quadratures of the exponential M2L per level. With per-level cache
keys (Section 6.3) a sweep in octaves rebuilds only the top level per frequency. Measured
and reported per frequency in CH4.4. As measured at CH2.2a (amended at CH2.2a): the top level
is most of the RCR tables' cost (77–80 % of their thread-seconds at kD 500–1000 on W1), so an
octave's warm build saves 6–12 % of their time; the same k again saves them whole.

## 8. Risks

| ID | Risk | Effect | Mitigation |
| --- | --- | --- | --- |
| R1 | Rotation coefficients at large degree | rotation recursions are typically unstable at large n (Gumerov–Duraiswami 2014) | their O(n²)-per-degree recursion, tested to n = 10⁴; their FFT-based variant is usable to n ≈ 10³ in double; spike S1 |
| R2 | Coaxial translation coefficients at large kD | flagged as possibly unstable at higher frequency in Gumerov–Duraiswami 2009; no follow-up found | spike S2 against a high-precision reference to p ≈ 300, including the reality of (S\|S) and (R\|R) for real k; fallback: compute the coaxial step through signatures at the top levels |
| R3 | Racah normalisation at high degree | under- and overflow from n ≈ 150 (Section 3.2) | orthonormal basis (Section 3.2) |
| R4 | Radial functions for complex arguments, and Yukawa at κ r > 1 | loss of accuracy or overflow in recursions | recursion direction by argument, the scaling of Section 3.4 with exponential scaling for Yukawa; spike S3 against arbitrary precision |
| R5 | Rounding in the diagonal form | transfer-function terms up to 10¹⁵ at the nearest classes on levels thought high frequency (Section 3.6); a per-level switch would return wrong results at tight tolerances | the per-(level, class) rule with the rounding bound; RCR for failing classes; S6 in full 3D with realistic placements; joint calibration with p (S7); the T7 test on every class (Section 9) |
| R6 | Conservative error bounds | p too large, time and memory wasted | empirical calibration per (k a_l, ε) and operator: S7, then CH2.3, CH3.3, CH4.3 |
| R7 | Exponential M2L quadratures per level | precomputation complexity, accuracy per k w_l; the waves buffer and the raised stores in memory | spike S4 before CH6.1; opt-in until measured. Amended at H6.G: mitigated by FMM3D's tables with this library's counts (CH6.1a), the precision and the resolving degree by the FMM's errors (CH6.1e–h) and the default by D8 (CH6.2h); the build under 1 s on 10⁵ points; the waves buffer under a node budget (CH6.2a, Section 7). Remaining: f32 measured at CH7.7 (a named `PlaneWave` within 1.06× Rotation's; Auto takes no waves in f32); levels outside the tables or at Im k w_l ≥ 5π on Rotation |
| R8 | Damped high-frequency levels (complex k) | growth of plane waves and transfer functions | as built (amended at the H5 gate): the degree rule's complex-k term (Section 3.5, CH5.1b), S6's damping factor in the bound (Section 3.6, CH5.1c2), pruning by Im k by default (Section 5.5, CH5.1a); Grasso et al.'s (2012) truncation not used |
| R9 | f32 | phases and high degrees out of f32's range; the bound of Section 3.6 5·10⁸ times larger | f64 first; f32 only by measurement (S6, D3). Amended at CH7.7: mitigated by f32's floor ε ≥ 10⁻⁴ and RCR's f32 range check, measured on the host and the device (CUDA, Metal) |
| R10 | Table build time in frequency sweeps | build dominates short solves | build cost reported per k; per-level cache keys so octave sweeps rebuild one level; interpolated transfer functions if S6 allows |
| R11 | Laplace code made generic for sharing | a lost bit or a slower Laplace path; re-verification on three machines | constraint 1 of Section 2, shown in the pull request; extraction only with a second user (Section 6.2); copies as the fallback |
| R12 | FMM3D for purely imaginary zk | an unreliable reference for Yukawa | checked in CH1.4 against our direct sum: reliable for κD ≤ 30 at every eps and for eps ≥ 10⁻⁶ at larger κD (to 1.7×); misses by up to 12,000× at κD 50–300 with eps 10⁻⁹ and 10⁻¹² (N = 10⁶); CH2.5 and CH5.3 compare only where it met its eps (amended at H1.G); measured on random charges: on W1's constant density, whose ∇φ is small at the targets, its ∇φ misses inside that region (up to 33× at κD = 100 and 10⁻⁶, φ within eps), and at κD = 1000 and 10⁻⁸, where CH1.4 found every eps met, it misses by 1.56× (CH2.5; amended at CH2.5); for complex k the region is read by Im k, where FMM3D meets 2× its eps on random charges (130 of 130 on W1's grid, Re kD 10–500, Im kD 1–300) and misses outside it (up to 4.32× at 10⁻⁸), and on W1's constant density its ∇φ misses inside it by up to 62.6×, mostly at Re kD ≥ 100 and at every Im kD, its φ within 2.03× (CH5.3; amended at CH5.3) |
| R13 | FMM3D's Helmholtz normalisation or sign convention differs from §3.15 | false failures, or a wrong convention adopted to match | identified on two points in CH1.4 before §3.15 is signed off; the driver scales by what it finds and stops on anything else, as T9's |
| R14 | cubek-fft's limits: powers of two only, twiddles by cos and sin in every butterfly, f64 complex untested upstream | padding costs memory and M2L time; in f64 the twiddles may cancel the gain; unknown f64 accuracy | spike S5; upstream contributions (twiddle tables, radix 3 and 5); the transform as a GEMM as the fallback |
| R15 | FFT plans and determinism | plans that depend on batch shape, `Measure` or `Patient` plans, alignment-dependent plans, FFTW's threads, wisdom planned or imported by an embedding application on some ranks, or ranks with different FFTW builds or SIMD support change bits between runs, ranks or thread counts | per-box plans (Section 6.7); `Rigor::Estimate` and no wisdom; aligned buffers in class 0; no FFTW threads; plan fingerprints all-gathered at build, with the product on every rank where they differ; one FFTW build per machine (CHR.4); S9; RLST's determinism tests |
| R16 | FFTW's licence | GPL version 2 or later, for FFTW and for the fftw-sys bindings, while the repository is MIT OR Apache-2.0 | the feature optional and off by default; a default build links no FFTW, checked by `cargo deny` and `cargo tree -e normal`; the warning of Section 6.7; a pure-Rust FFT (D7) as the alternative |
| R17 | Signature scratch | several GiB in one level call (Section 7) | source signatures kept, target accumulators chunked under the node budget; a level falls back to RCR when the budget binds; S8 census |
| R18 | Under-resolved or unevenly resolved inputs | high-frequency leaves, P2P over many wavelengths | the maximum leaf width of Section 3.7; S8 measures its cost on W3; validation item 8 |
| R19 | RLST rework and release timing | retired: RLST 0.11.0 and 0.12.0 are released | the move to them is R21 |
| R20 | Gates on unrepresentative workloads | gates pass on easy distributions and fail on real ones | the reference workloads of Section 9.1, fixed before H2 (D12) |
| R21 | The move to RLST 0.12 | 0.12 removes `rlst::simd`, which green-kernels (spikes) uses; moving one pin but not the other leaves two RLST copies in the default build; a Laplace bit or benchmark could move | the `[patch]` for green-kernels stays on 0.10.2; the workspace's and octree's pins move together; the distributed tools and `threading`, the RLST modules the Laplace path calls most, are unchanged in source from 0.10.2, and nothing tetraleaf's crates name was removed; constraint 1 checked in CHR.2, first in the plan; fallback: stay on 0.10.2 without the `fftw` feature |
| R22 | System FFTW on the machines | RLST has no source back end any more: a machine without FFTW in both precisions has no FFTW back end, and one without SIMD (Homebrew on Apple silicon) a slow one | CHR.4 records each machine's FFTW; the product, or rustfft (D7), where FFTW is missing or slow |

## 9. Validation

Every fast path against a slower trusted path, as for Laplace:

1. **Direct-sum oracle** in f64 for potential and gradient, all three cases, on the
   reference workloads of Section 9.1, with the error norms defined there.
2. **Operator identities** per family: addition theorems for every translation; P2M → M2L
   → L2P against the direct sum over the 316 offsets (the Phase 1 T7 test) on regime-L and
   regime-H levels, for both M2L choices of every class, with point placements that include
   the box corners; the diagonal form against RCR on the same class within the bound E of
   Section 3.6, read as measured ≤ 2E (θ = 1/2, CH0.6's acceptance; CH1.3d1, amended at H1.G) on S6's
   placements, at the farthest corners up to about 2.3 E near real k, within the FMM's margin
   (CH5.1c1 §3; amended at the H5 gate),
   since at E's floor f64 RCR rounds more than the diagonal form; the rotation homomorphism and orthogonality; S → F → R round trips; the
   reality of the M2M and L2L coefficients for real k.
3. **The k → 0 limit**: on a fixed tree the scaled Helmholtz coefficients against the
   Laplace operators under the diagonal map of Section 3.4, with tolerances of order
   (k a)² for real parts and k a for the imaginary part of degree 0.
4. **Yukawa two ways**: the real path against the complex operator at k = iκ.
5. **Calibration** of p_l per (k a_l, ε) and operator, and of the constants C_T and θ of
   Section 3.6: S7 and S6, then CH2.3, CH3.3 and CH4.3 in the full FMM.
6. **Determinism**: bit for bit across thread counts, overlap settings and ranks, as for
   Laplace; for every FFT back end also across a box's position in a batch and the batch
   size (S9, CHR.3, CH4.6a), with plan fingerprints compared across ranks (CHR.3), or rustfft's
   version and CPU features (CH4.6a, amended at CH0.9); and across the
   chunk size of the target accumulators (CH4.1).
7. **Pruning**: on pruned levels the V, W and X lists are empty and the buffers zeroed; the
   same levels are pruned on every rank.
8. **Leaves**: no leaf wider than c_leaf λ on any reference workload; the under-resolved
   inputs of W3 within tolerance.
9. **FMM3D as an independent reference** (Section 9.2): conventions in H1, correctness at
   every gate of H2 to H6, performance at matched accuracy after H4 and H7.
10. **FFT back ends** (Section 6.7): FFTW (with the `fftw` feature) and cubek-fft (if
   adopted) against the transform as a product on the same grids, to round-off; the
   default build tested without the feature, and its licence set checked.

### 9.1 Reference workloads and error norms

The kD gates of Section 10 are stated on these workloads. The set is fixed before H2
(decision D12); S8 builds their trees first.

| ID | Workload | Points | kD | Purpose |
| --- | --- | --- | --- | --- |
| W1 | sphere surface of diameter D, quasi-uniform points at ten per wavelength (100 per λ²) | N ≈ 7.96 (kD)²: 80 thousand at kD = 100, 2.0 million at 500, 8.0 million at 1000 | 10 to 1000 | boundary-element-like; the main gate workload |
| W2 | W1 with a polar cap of half-angle 30° at ten times the density | about 1.6 N(W1) | 10 to 500 | adaptivity: mixed leaf levels, W and X lists |
| W3 | uniform points in the cube: at ten per wavelength where feasible (4.0 million at kD = 100), and under-resolved at fixed N (10⁶ at kD = 200 and 500) | as stated | 10 to 500 | volume problems; the leaf rule of Section 3.7 |
| W4 | the four distributions of laplace-fmm-plan §8.2 at fixed N | as for Laplace | 1 to 100 | continuity with the Laplace gates |

Charges are random complex numbers with real and imaginary parts uniform in [−1, 1], eight
vectors as in T9, and real charges for the real paths. Targets are the sources.

Error norms: the relative ℓ2 error over the sampled targets (1,000 as in T9),
‖φ − φ_ref‖₂ / ‖φ_ref‖₂ for the complex potential, and the same norm over the 3-vector
gradient field, reported separately. The full-target crosscheck against FMM3D also reports
the maximum relative error per box, mapped to levels and offset classes. A tolerance ε
refers to the relative ℓ2 norm.

The box measure, as CH3.6 built it (amended at H3.G): per box of the deepest level, the
largest error at one of its targets over the reference's RMS over all targets, reported
beside the all-target ℓ2 error. A gate checks it against a bound: the worst box at most
100 ε (amended at CH4.0b) within D1's range, kD ≤ 500; beyond it (W1 at kD = 1000 in H4's
sweep) the worst box is reported, not gated (amended at CH4.4b: at a tangent point of W1 every
level's truncation peaks at once, and the tree has a level more each time kD doubles; 114.7 ε
with the plane wave's trace at kD = 1000 and 10⁻⁸ under CH4.3c3's rule,
tetraleaf-validate/results/helmholtz-ch4-4b.md §5; amended at H4.G: within D1 under the default at
most 76.3 ε, W2 with the constant density at kD = 500 and 10⁻⁷, on both machine classes' trees,
tetraleaf-validate/results/helmholtz-ch4-8b.md §1 and docs/helmholtz/gates/H4.md §0.3; each the
largest at the reference's targets, a sample maximum; under complex k at most 86.3 ε, W2 500 + 0.1i
with the constant density at 10⁻⁷ on all three machine classes, in the full-target crosscheck: every
point against FMM3D at 10⁻¹², over the RMS of all targets, where `helmholtz_boxes`' measure over the
samples and two targets per box against our direct sum gives 61.6 ε on the same run;
tetraleaf-validate/results/helmholtz-ch5-3.md §4, helmholtz-ch5-2.md §2; amended at CH5.3). The two
measures differ in their targets and their denominator: `helmholtz_boxes`' takes the samples and two targets
per box against our direct sum, the measure as defined here every target against an independent reference
(FMM3D at 10⁻¹²); a gate reads the one it names. In the measure as defined real k's W2 at kD = 500 and 10⁻⁷
reads 86.5 ε on AVX-512 (Kathleen job 688696) and NEON, where H4.G's 76.3 ε is `helmholtz_boxes`'
(`docs/helmholtz/gates/H5.md` §1.8; review 2026-12-06, B24; amended at the H5 gate). A third measure (amended at the H5
gate's second run; review 2026-12-08, B27): `helmholtz_boxes`' "all targets" above its `--full-max` (200,000 points)
is the samples plus two random targets per box of the deepest level, which over-weights sparsely filled boxes and
reads above every point (NEON W1 500 + 7i at 10⁻⁵ under CH5.1b's term: 1.93 ε against 1.21 ε over every point; three
NEON cases of CH5.4b2 §7 at 1.01–1.09 ε there and 0.35–0.37 ε over every point, `docs/helmholtz/gates/H5.md` §0.3);
a gate reads every point. ε is relative to ‖φ_ref‖, so a field that
cancels at the targets (W1's constant density near kD = 2πn, where the single layer vanishes on the
sphere) raises φ's relative error, and ∇φ is the safer measure there; which of φ and ∇φ is the safer
measure depends on the field: under Yukawa, on the same density, φ is the safer measure, since ‖∇φ‖ is
small at the targets (CH2.5: FMM3D's ∇φ misses its eps by up to 33×, its φ within; amended at CH2.5;
reworded at H2.G). Where the error lies in few boxes the sampled norm can sit an order below the
all-target one (W1 at 10⁵ points with 16 per leaf, the constant density at κD = 300 and 10⁻⁶ under
Yukawa: 0.0213 ε at the samples, 0.198 ε over all targets, `helmholtz-ch2-5.md` §4; amended at H2.G). ε stays the relative ℓ2 tolerance, on which
the degree rule is calibrated; pointwise the errors reach 10–60 ε near box corners, where the
truncation is largest (tetraleaf-validate/results/helmholtz-ch4-0b.md), and a worst box above
100 ε within D1 is a finding as an ℓ2 miss is. CH4.4's "no error concentrated at a class
boundary" is read with it: on each level the default's worst box and ℓ2 at most 1.1× those of
the level run by RCR at its degree, the form's classes beside the bound's threshold included
(amended at CH4.4b; one-sided, since the waves may err less than RCR at their degree). The diagonal
form's 1.1× against the form off (`DIAGONAL_RATIO`) is read the same way, against RCR on the levels the
form takes, together with the error it adds, at most 0.1 ε, for real and complex k: the form off runs D8's
waves on levels where Auto with the form on runs RCR, 6× less accurate there on W2 at 10⁻⁸, and the
default's runs above 1.1× add at most 0.088 ε (`tetraleaf-validate/results/helmholtz-ch5-1c2.md` §4, §7;
amended at CH5.1c2).

### 9.2 FMM3D as an independent reference

**Why early.** Every other oracle of this section is this library's own code. A misread
convention (the factor 4π, the sign of k, the branch for complex k, the Yukawa constants,
the sign of the gradient) passes them all: the FMM agrees with the direct sum and both are
wrong. FMM3D's `hfmm3d` is an independent implementation of the same kernel for complex
wavenumbers, so it is the check that our kernel is the intended one, not only that our FMM
matches our direct sum.

**Within the repository's rules.** FMM3D stays outside the workspace and is never linked
(Phase 6 T9; root `CLAUDE.md`). Two routes:

- **Fixtures, for CI.** A generator in `tools/fixtures/` runs the extended
  `tools/fmm3d/driver.f90` on small problems (two points, then N of a few hundred to a few
  thousand, for real, complex and purely imaginary k, real and complex charges, potentials
  and gradients) and commits the values as fixtures of `tetraleaf-ref`, with the FMM3D
  release, the routine and its `eps` recorded beside them. FMM3D's direct evaluation
  routines are used where the pinned release has them for Helmholtz (the names checked
  against the release, as T9 did for Laplace), else `hfmm3d` at its tightest `eps`. CI
  tests then compare against FMM3D without FMM3D being present.
- **Gate runs, on the machines.** `tools/fmm3d/run.sh` on the reference workloads, on
  Kathleen (T9's gate machine) and the M3 Max, extended to Helmholtz: a problem-file
  version with k and complex charges, and `hfmm3d` in the driver.

**Normalisation, never assumed.** FMM3D changed its Laplace normalisation between v2.0.0
(q/r) and v2.1.0 (q/(4π r)); T9's driver therefore checks it on two unit charges before
anything else and stops on an unexpected value. The Helmholtz driver does the same for the
pinned release: on two points it checks the factor, the sign of k (e^{+ikr}), the gradient,
and for complex and purely imaginary k the branch, before any comparison.

**What is compared.**

- Both codes against the same direct sum at the same sampled targets, with the norms of
  Section 9.1: the primary accuracy measure.
- The two outputs against each other at every target (`run.sh crosscheck`), with FMM3D at a
  tight `eps`. Sampled targets can miss errors confined to a few boxes, for example in the
  nearest offset classes of a high-frequency level; the full comparison, mapped to boxes,
  levels and classes, shows where errors sit.
- Time and memory at matched accuracy, as C6.8, with the setup reported apart: only after
  the host high-frequency levels (CH4.5) and the device path (CH7.6).

**Limits.** FMM3D is a reference, not ground truth: agreement is meaningful only to the
looser of the two accuracies, and the sampled direct sum stays the primary measure. Above
boxes of 8 wavelengths (amended at CH0.4; 32 by its documentation) FMM3D uses point and
shoot, slower but still accurate. For purely imaginary zk (the Yukawa case) CH1.4 found it
accurate at κD ≤ 30 for every eps and at eps ≥ 10⁻⁶ beyond (to 1.7×), and not at κD 50–300
with eps 10⁻⁹ and 10⁻¹² (risk R12; amended at H1.G). CH1.4 measured random charges: on W1's
constant density, whose ∇φ is small at the targets, FMM3D's ∇φ misses inside that region (up to
33× at κD = 100 and 10⁻⁶, its φ within eps), and at κD = 1000 and 10⁻⁸ it misses by 1.56×, where
CH1.4 found every eps met (CH2.5, tetraleaf-validate/results/helmholtz-ch2-5.md §2, §4; amended at
CH2.5). For complex k the region is read by Im k (CH1.4's diagnostic: the misses follow Im k): on
random charges FMM3D meets 2× its eps inside it and misses outside it (up to 4.32× at 10⁻⁸), and on W1's
constant density its ∇φ misses inside it by up to 62.6×, mostly at Re kD ≥ 100 and at every Im kD, its φ
within 2.03× (CH5.3, tetraleaf-validate/results/helmholtz-ch5-3.md §2; amended at CH5.3). At eps = 10⁻³
(its iprec 1) FMM3D missed ε on three cases at kD = 100, W1, W3 and the W4 cube
(1.23–2.03·10⁻³; CH6.2d), so comparisons of time are at matched accuracy, FMM3D's eps chosen
by its error, not at the same requested eps (amended at H6.G).

**Per phase:**

| Phase | Check against FMM3D | k |
| --- | --- | --- |
| H1 (CH1.4) | two-point normalisation; fixtures; `tetraleaf-ref`'s direct sum to round-off | real, complex, imaginary |
| H2 (CH2.5) | Yukawa FMM on W1 and W3, sampled and full-target, over κ D | imaginary, where R12 holds (amended at H1.G) |
| H3 (CH3.6) | RCR on every level: W1, W3 and W4 for kD ≤ 100, and W1 at kD = 500 | real |
| H6 (CH6.2) | the exponential M2L against `hfmm3d`'s, which uses the same M2L up to boxes of 8 wavelengths (amended at CH0.4): per-level accuracy and time; met at 10⁻³ and 10⁻⁶ (CH6.2d) (amended at H6.G); at 10⁻⁸ per evaluation at matched accuracy in CH9.1 (W1 and W2 at kD = 500 and W3 at kD = 100: ours 0.10–0.32 of FMM3D's time on Kathleen and locust); per level at 10⁻⁷ and 10⁻⁸ the roadmap's CH9.1d (amended at H9.G) | real |
| H4 (CH4.4, CH4.5) | W1 to kD = 1000, W2 to 500, W3 to 200, with the levels and classes mapped; then matched accuracy | real |
| H5 (CH5.3) | the (Re kD, Im kD) grid on W1, φ and ∇φ both read, since which is the safer measure depends on the field (amended at CH2.5); done at CH5.3: Re kD 10–500 × Im kD 1–300, random charges and the constant density, FMM3D compared on the random charges in R12's region read by Im k, the full-target crosscheck, and CH5.2's worst cases on three machine classes (amended at CH5.3) | complex |
| H7 (CH7.6) | the device path at matched accuracy | real, complex |
| H9 (CH9.1) | the final comparison under every default: W1–W4, complex k, Yukawa and dipoles at matched accuracy, both FMM3D builds, on locust and Kathleen; the device and multi-node runs labelled apart (amended at H9.G) | real, complex, imaginary |

## 10. Phased plan

Each phase ends at a gate, as Phases 0–6 did. Task briefs would follow in
`docs/phaseH<n>/` once the proposal is signed off. Every phase, HR and H0 to H9, closed by
2026-12-17 (`docs/helmholtz/gates/`); the open tasks off the priority list are the roadmap's (amended at H9.G).

The first implementation tasks are CHR.2, the move to RLST 0.12, and CHR.4, the FFTW
builds of the machines of record. Between them they carry every compilation and test that
the review of draft 0.7 could not run. CHR.2 comes before CH2.0, so that D9's Laplace
baseline is measured once, on the pin H2 builds on; CHR.4 comes before S9. The spikes of H0
run beside them, but no phase waits for all of them: §3.15 and H1 need only S1–S3; H3 needs
the truncation tables of S7 and the leaf rule of S8; H4 needs the stability rule of S6; H6
needs S4; the device transforms need S5; the optional FFTW back end needs S9. Phase HR's
RLST part is done (RLST 0.11.0 and 0.12.0); what remains is tetraleaf's adoption, CHR.2 to
CHR.4, and only CH4.6b depends on it (CH4.6 split at CH0.9).

H3 builds RCR on every level, which is correct at any kD and is the first Helmholtz
deliverable. The default order after it is H6 then H4 (decision D6), because below kD of
several hundred the low-frequency levels carry most of the far-field work (Section 7).
Both depend only on H3, so they can also run side by side. H3 needs only CH2.0 and CH2.4
of H2 (the diagram's edge; H3 closed with CH2.1–CH2.3 and CH2.5 open, amended at H3.G).

```mermaid
flowchart LR
  S13["S1–S3 rotations, coaxial, radial"] --> H1["H1 conventions, math, ref"]
  S13 --> S7["S7 truncation"]
  S7 --> S6["S6 diagonal-form stability"]
  H1 --> H2["H2 Yukawa host"]
  H1 --> H3["H3 Helmholtz host, RCR on every level"]
  H2 -->|CH2.0 and CH2.4| H3
  S7 --> H3
  S8["S8 workload census"] --> H3
  H3 --> H6["H6 exponential M2L"]
  S4["S4 plane-wave quadratures"] --> H6
  H3 --> H4["H4 high-frequency levels"]
  S6 --> H4
  H6 -.->|default order, D6| H4
  H2 --> H5["H5 complex k"]
  H4 --> H5
  H3 --> H7["H7 device"]
  H4 --> H7
  S5["S5 cubek-fft"] --> H7
  H4 --> H8["H8 distributed"]
  CHR2["CHR.2 RLST 0.12 pin, first"] --> H2
  CHR2 --> CHR3["CHR.3 FFTW wrapper"]
  CHR4["CHR.4 FFTW on the machines, first"] --> S9["S9 FFT plans and bits"]
  S9 --> CHR3
  S9 --> C46a["CH4.6a optional rustfft back end"]
  H4 --> C46a
  CHR3 --> C46b["CH4.6b optional FFTW back end"]
  H4 --> C46b
```

| ID | Component | Acceptance (initial) | Depends on |
| --- | --- | --- | --- |
| **H0** | **Spikes** (`spikes/`, outside the workspace, never in CI) | | |
| CH0.1 | S1: orthogonal rotation blocks at large degree (Gumerov–Duraiswami 2014 recursion) in the orthonormal real basis | orthogonality and agreement with an arbitrary-precision reference to p = 1000; agreement with N-conjugated `tetraleaf_math::rotation::blocks` at p ≤ 30; the degree up to which the conjugated blocks stay accurate; the relation between the blocks of β and π − β; time per block set | none |
| CH0.2 | S2: coaxial (S\|R), (S\|S), (R\|R) coefficients by recursion | relative error against an arbitrary-precision reference for p up to 300 and k a up to 300, real, complex and imaginary k; the imaginary parts of (S\|S) and (R\|R) zero to round-off for real k; the index symmetry used to halve the tables | none |
| CH0.3 | S3: j_n, h_n, i_n, k_n for real and complex arguments; the scaling of Section 3.4, with exponential scaling for Yukawa above κ r ≈ 1 | accuracy against arbitrary precision on the argument and degree ranges of every operator (the leaf ranges bounded by Section 3.7); the scaling chosen | none |
| CH0.4 | S4: quadratures of the Helmholtz exponential M2L per k w_l | how FMM3D obtains them, and a generator or table for this library with its accuracy over the k w_l of low-frequency levels | none |
| CH0.5 | S5: cubek-fft for the φ step (Section 6.7) | f64 accuracy against the product transform in f64 and an extended-precision DFT; time against the transform as a GEMM, N_φ = 64 to 1024 at the batch sizes of S8's final pass (amended at CH0.8b), on the GH200 and the CPU runtime; the cost of the per-butterfly twiddles and of power-of-two padding, in time and memory; adopt, contribute upstream, or keep the GEMM (D10; signed off before the spike, the GEMM, so the spike is a bounded measurement: amended at the plan of 2026-12-12) | none |
| CH0.6 | S6: stability of the diagonal form in full 3D (Section 3.6; the script of Appendix B.1 is its seed) | the S → F, diagonal, F → R chain of Section 5.4 in f64 and f32, transfer functions from extended precision rounded to the working precision, for every one of the 34 classes, against extended-precision RCR and the direct sum. Realistic conditions: sources and targets filling the boxes (uniform, concentrated at corners, and surface patches cut from W1), multipoles formed by P2M from those points rather than synthetic coefficients, k a from 3 to 400, ε from 10⁻³ to 10⁻¹⁰, P from the formula of Section 3.5 and from S7's tables, Im k > 0 up to the pruning cut, and \|t\| = 3w as a control. Outputs: C_T and θ with the largest observed under-prediction; the table of classes on RCR per (k a, ε); the f32 verdict (D3); whether interpolating T in ŝ · t̂ keeps the bound; prototype times of diagonal and RCR per class. Accepted when the bound never under-predicts the measured error by more than 2× over the sweep, and the reading of Gumerov and Duraiswami is confirmed or Sections 3.5 and 5.4 corrected | CH0.3; CH0.7 for the calibrated runs |
| CH0.7 | S7: truncation under realistic geometry | the chain P2M → M2M → M2L → L2L → L2P over two levels, and M2M and L2L chains over three, on all 316 offsets, with points filling the boxes (uniform, corners, W1 patches), for real, complex and imaginary k, in extended precision with the S1 and S2 prototypes, so that only truncation is measured. Output: p as a function of (k a, ε, operator) on the low- and high-frequency ranges against the formula of Section 3.5, meeting ε with a stated margin on every placement; fed to S6, S8, Section 7 and CH2.3, CH3.3, CH4.3 | CH0.1, CH0.2, CH0.3 |
| CH0.8 | S8: workload census | trees of W1–W4 over the kD sweep from `tetraleaf-octree` with a prototype maximum leaf width (c_leaf from 0.25 to 2) and the points-per-leaf rule. Per level: occupied boxes; U, V (by distance class), W and X list sizes; p_l (formula and S7); regime and per-class choice (S6's bound); the memory model of Section 7 (multipoles, locals, signatures, tables, replicated top per rank and per node) and an operation count per operator. Outputs: c_leaf (D11); confirmation that no leaf is high frequency; the numbers that replace Section 7's; batch sizes for S5 and S9. No FMM is run | none for a first pass with the formula p; CH0.6 and CH0.7 for the final pass |
| CH0.9 | S9: FFT plans, bits and host timing | a spike crate outside the workspace (a `[workspace]` table of its own, so nothing enters the root lock file) on RLST 0.12's `rlst::fftw` with `fftw_system`, the code path of CH4.6, and rustfft. Per-box plans of 2P − 1 rings and of 2P (one zero ring), interleaved scratch against split plans, executed on boxes at different positions in a batch, in batches of different sizes, from different threads and in fresh processes, with buffers in class 0: bits identical; plan fingerprints compared across two ranks. For the record, whether plans over varying batch or stride change bits. Time per box for the product, FFTW (`Rigor::Estimate`) and rustfft, for P from 34 to 262 on smooth and power-of-two grids, on the M3 Max, locust and Kathleen, with `rlst::fftw::version()` recorded per machine. Outputs: the plan layout and scratch storage of Section 6.7 confirmed or revised, the batch (2P − 1 or 2P), D7 per machine | CHR.4 |
| **H1** | **Conventions, math, reference** | | |
| CH1.1 | CONVENTIONS §3.15 (Section 4) | signed off by the user, after the two-point check of CH1.4 | CH0.1, CH0.2, CH0.3, CH1.4 |
| CH1.2 | `tetraleaf-math`: harmonics, radial functions (with the Yukawa scaling), rotation blocks | the identities of §3.15; the reality of the M2M and L2L coefficients for real k | CH1.1 |
| CH1.3 | `tetraleaf-ref`: direct-sum oracle, reference operators, direct and RCR translations, the diagonal form in extended precision | addition theorems; the k → 0 limit with the tolerances of Section 9; Yukawa two ways; the direct sum against the FMM3D fixtures of CH1.4 to round-off | CH1.2, CH1.4 |
| CH1.4 | FMM3D convention check and fixtures (Section 9.2): `hfmm3d` in `tools/fmm3d/driver.f90`, a generator in `tools/fixtures/` | on two points, FMM3D's factor, sign of k, gradient and branch identified and matching the draft §3.15 (or the draft corrected); fixtures for real, complex and purely imaginary k, and real and complex charges, committed with release, routine and `eps`; whether FMM3D is accurate for purely imaginary zk (R12) | a draft of §3.15 |
| **H2** | **Yukawa on the host** | | |
| CH2.0 | Laplace's real host drivers (Dense, Classes, Rotation, Batched) made generic over the kernel (Section 6.2) | constraint 1 of Section 2: no new dispatch below the level call, layouts and tables unchanged, Laplace outputs bit for bit unchanged, Laplace benchmarks within noise on the M3 Max, locust and Kathleen; the pull request states how p reaches Laplace's inner loops today and how the trait supplies it; else dropped and Yukawa gets copies | CH1.3, D9, CHR.2 (passed or fallen back) |
| CH2.1 | Real `HelmholtzOperator` path on the drivers of CH2.0 (or on copies); Rotation and Dense M2L | FMM against the direct sum on W1, W3 and W4 for κ D from 10⁻² to 10³; deterministic | CH2.0 |
| CH2.2 | Per-level tables in `tetraleaf-tables` with per-level cache keys | build cost and memory reported; reuse of levels across an octave sweep shown | CH2.1 |
| CH2.3 | Pruning rule and calibration of p_l | relative error within target for κ D from 10⁻² to 10³; on pruned levels V, W and X lists empty and buffers zeroed; the same levels pruned on every rank of a two-rank run; θ_D set | CH2.1, CH0.7 |
| CH2.4 | Yukawa P2P in `tetraleaf-simd`, on a P2P loop skeleton shared with Laplace if constraint 1 holds | an accuracy contract like simd-p2p.md's; cost per pair against Laplace; Laplace P2P bit for bit unchanged and at least 90 % of the spike (C3S.4) | CH1.2 |
| CH2.5 | Gate: Yukawa against FMM3D | both codes against the same sampled direct sum over κ D on W1 and W3, and the full-target crosscheck, on Kathleen or the M3 Max; skipped, with the reason recorded, if CH1.4 found FMM3D unreliable for purely imaginary zk | CH2.3, CH1.4 |
| **H3** | **Helmholtz on the host, RCR on every level** (correct at any kD; the first Helmholtz deliverable) | | |
| CH3.0 | Builder: the leaf rule and complex densities | no leaf wider than c_leaf λ on W1–W4; if `tetraleaf-octree` gains the maximum leaf width, Laplace's trees and outputs bit for bit unchanged (constraint 1); complex charges in and potentials and gradients out as split planes (§3.15 item 9), one complex expansion per complex charge vector | CH1.3, D11 |
| CH3.1 | Complex planes; RCR M2M and L2L (real coaxial steps for real k) and RCR M2L on every level, on the shared drivers if CH3.5 holds | FMM against the direct sum on W1, W3 and W4 for kD ≤ 100 and on W1 at kD = 500; deterministic | CH3.0, CH3.5 |
| CH3.2 | Dense, Classes and Batched where the node budget allows; CH3.2d the M2L rule per level (Auto), added at CH3.2c | measured against Rotation per p, including the cost of the cube-group transforms that move the z-axis; CH3.2d: the rule's choice within 1.10 of the best per level on the three machines | CH3.1 |
| CH3.3 | Calibration of p_l over (k a_l, ε) | S7's low-frequency tables confirmed in the full FMM | CH3.1, CH0.7 |
| CH3.4 | Helmholtz P2P (real and complex k), on the P2P skeleton of CH2.4 | accuracy contract over k r up to 22 c_leaf; cost per pair | CH2.4 |
| CH3.5 | The shared drivers extended to complex expansions (two planes, real shifts for real k, the epilogue) | constraint 1 of Section 2, as CH2.0; else the complex operator gets its own drivers. Closed as a record, no driver change: the target-by-target drivers already pass whole blocks (amended at H3.G) | CH2.0 |
| CH3.6 | Gate: RCR on every level against FMM3D | both codes against the same sampled direct sum on W1, W3 and W4 for kD ≤ 100, and on W1 at kD = 500 with time reported; the full-target crosscheck | CH3.3, CH1.4, CH3.4 (the user, 2026-10-28: timed with the vectorised P2P) |
| **H6** | **Exponential M2L on low-frequency levels** (adopted under `Auto` by D8; before H4 by default; amended at H6.G) | | |
| CH6.1 | The §3.14 machinery generalised: six directions, per-level quadratures, merge and shift; done as CH6.1a–h (the quadratures, the generator, the pair chain, merge and shift, the precision per level, and the resolving degree below 10⁻⁶, Section 3.5) | errors within about 1.1× Rotation's, as T13's budget for Laplace | CH0.4, CH3.1 |
| CH6.2 | Measured against Rotation and the table-based strategies on the three machines, and against `hfmm3d`'s exponential M2L; done as CH6.2a–i (the waves buffer, the times per level, FMM3D, the counts, the coarse levels' split, D8's rule, and CH6.2i, the same split in Laplace's plane-wave M2L) | per-level accuracy and time beside FMM3D's on the same problems; adopted as a strategy where it wins, else kept opt-in or dropped (D8: adopted under `Auto`, CH6.2h) | CH6.1, CH1.4 |
| **H4** | **High-frequency levels** | | |
| CH4.0 | The M2L rule's sparse-level term (added at CH3.2d): a per-level term from the global tree, rank-invariant | CH3.2d's sweeps within 1.10 on every case of the three machines, sparse levels included | CH3.2d |
| CH4.0b | The worst-box concentration (added at H3.G): where CH3.6's worst box at 30–146× the all-target ℓ2 error comes from, on all-RCR trees | the cause stated; whether a pointwise criterion joins Section 9.1's ℓ2 proposed | CH3.6 |
| CH4.0c | The degree rule beyond its measured range (added at H3.G): W1 at kD ≈ 1000 and 10⁻⁸, all-RCR, against the direct sum; the under-resolved W3 (N = 10⁶, kD = 200 and 500) | within ε, or the rule corrected or S7's degrees named per level | CH3.6 |
| CH4.1 | S → F and F → R by the transform as a product; per-box aligned signature buffers; source signatures kept per level call and target accumulators chunked under the node budget | round trips to the bandwidth of the grid; bits independent of the chunk size; scratch within the budget on W1 at kD = 1000 | CH3.1 |
| CH4.2 | Diagonal M2L per (level, class), with transfer functions per class read through the class permutations | against RCR on the same class within E(l, c); determinism with the RCR pairs added after F → R | CH4.1, CH0.6 |
| CH4.3 | The per-(level, class) rule, calibrated | C_T and θ from S6 confirmed in the full FMM on W1 and W3; the time crossover per class; the fallback of a whole level to RCR when the scratch budget binds | CH4.2 |
| CH4.4 | kD sweep, with the FMM3D gate | FMM against the direct sum (sampled targets) on W1 to kD = 1000, W2 to 500 and W3 to 200, beside `hfmm3d` against the same sum; the full-target crosscheck mapped to levels and classes, with no error concentrated at a class boundary; time, memory and build cost per k | CH4.3, CH1.4 |
| CH4.5 | Host performance against FMM3D at matched accuracy | as C6.8: for each of our tolerances the `eps` of FMM3D with the closest error; time and memory, setup apart, one node, on the sweep of CH4.4 | CH4.4 |
| CH4.6a | Optional rustfft back end of the φ step, behind an optional feature of `tetraleaf-exec` (added at CH0.9, D7) | against the product to round-off; per-box plans with bits identical across batch positions, batch sizes and thread counts; at build rustfft's version, N_φ and the dispatched CPU features all-gathered, and with one of two ranks made to differ (a test hook) both ranks run the product; the feature off by default, one CI job with the feature; a level's grid (the product's or the smooth one) chosen by its measured time; the time per level against the product on the M6, locust and Kathleen (amended at CH4.6a2: the product's grid at every level, by the times measured on Kathleen and locust; the M6 not timed, at the user's word) | CH4.1, CH0.9 |
| CH4.6b | Optional FFTW back end of the φ step, behind the `fftw` feature (CH4.6 until CH0.9; off the priority list, D7) | against the product to round-off; per-box plans with bits identical across batch positions, batch sizes and thread counts, and fingerprints all-gathered at build; the feature off by default, a default build linking no FFTW, the `cargo deny` check, one CI job with the feature; the GPL warning of Section 6.7 in the crate documentation, the README, the builder option and `Cargo.toml` | CH4.1, CHR.3, CH0.9 |
| CH4.7 | The form choice prices the tables' build for small trees (added at CH4.5, its question 4; the row added at CH4.7a) | the build's fixed steps reduced on small trees (the pool's threads capped by the work, no M2L table where no far pair), bit for bit; each level's M2L form chosen on its tables' build plus n evaluations (n = 1 by default, settable), the build's constants per machine class; the FMM's errors within ε where a choice changes; the nine flagged runs of CH9.1 and CH4.5's six small Kathleen rows not slower than FMM3D's call, or each that stays named with its cause, and CH4.5's large cases unchanged, on Kathleen and locust | CH4.5 |
| **H5** | **Complex wavenumber** | | |
| CH5.1 | Classifier and pruning for Im k > 0 | regimes as Section 3.6, with S6's damped results; error within target over a grid of (Re k D, Im k D) on W1 | CH2.3, CH4.3 |
| CH5.2 | Damping-dependent truncation and bound on high-frequency levels | error within target for weakly damped cases | CH5.1, CH0.6 |
| CH5.3 | Gate: complex k against FMM3D | both codes against the same sampled direct sum over the (Re kD, Im kD) grid, and the full-target crosscheck | CH5.2, CH1.4 |
| **H7** | **Device path** | | |
| CH7.1 | Complex-plane rotation kernels, real coaxial steps of M2M and L2L, the complex (S\|R) step of the M2L; stacked GEMM where Dense applies | device output within the host's error | CH3.1 |
| CH7.2 | Device P2P for Helmholtz and Yukawa | an accuracy contract as the host's; cost per pair against the host and Laplace's device P2P (amended at the H7 gate: not isolated at CH7.6, the device P2P being asynchronous; the roadmap's CH7.9) | CH3.4 |
| CH7.3 | Device leaf operators: P2M, L2P, M2P, P2L with radial recursions | against the host operators within error | CH3.1 |
| CH7.4 | Diagonal M2L and the transforms (cubek-fft where S5 adopted it, else the transform as a GEMM) | as CH4.2 on the device; device locals against the host's within error (the grids may differ, Section 6.5) | CH4.2, CH7.1 (not CH0.5, D10 being signed off: amended at the plan of 2026-12-12) |
| CH7.5a–c | Laplace's plane-wave M2L on the device (added at CH7.5a): the merge and shift kernels (CH7.5a), the device's `PlaneWave` behind an opt-in setting (CH7.5b), measured and adopted or dropped (CH7.5c) | T13's requirement 1 on the device (within 1.1× Dense's errors against the direct sum), bit for bit run to run and on P ranks against one rank; adopted where it wins at p ≥ 12 (T13's gate), else dropped (amended at CH7.5e: on CUDA the device `Auto` takes them at f64 p = 6–20 and f32 p = 6–10, where they won with `Auto`'s near pairs; `Dense` at the other degrees) | Phase 6 T13 |
| CH7.5d | Exponential M2L on the device, on CH7.5a's kernels (CH7.5 before CH7.5a); D8 adopted it on the host (amended at H6.G) | as CH6.1 on the device | CH7.5c, CH6.2, CH7.1 |
| CH7.6 | Device performance against FMM3D at matched accuracy | as CH4.5, the device path labelled beside the host's, as T9 reported Laplace's; run as the locust part of the final comparison's campaign (the roadmap's CH9.1; amended at the plan of 2026-12-12) | CH7.2, CH7.3, CH7.4, CH4.5 |
| **H8** | **Distributed path** | | |
| CH8.1 | Byte cap for the replicated top, counted per node; exchange of the high-frequency levels | bit for bit the one-rank output on P ranks; memory per rank and per node bounded | CH4.4 |
| CH8.2 | Kathleen scaling at kD of a few hundred | efficiency and memory reported as Phase 5S | CH8.1 |
| **H9** | **Dipoles and the final comparison with FMM3D** (roadmap tasks, added at H1.G and on 2026-11-07; amended at H9.G) | | |
| CH9.0 | Dipole sources, D5's task: CONVENTIONS version 5 §3.15 (complex moments, d · ∇_y G_k), `tetraleaf-ref`'s dipole operators and direct sum, the host FMM's dipole source type; done in CH9.0a–c | the host FMM's dipoles within ε on W1 and W3 at real, complex and imaginary k, 10⁻³ to 10⁻⁸; FMM3D's `dipvec` checked against §3.15 | CH1.1, Laplace's C6.4 |
| CH9.1 | The final comparison with FMM3D under every default, after H4 to H8 | ours beside `hfmm3d`'s `default` and `fastker` builds at matched accuracy on one node of locust and Kathleen, the build apart, every case where FMM3D is more than 1.1× faster traced to its stage and level; CH7.6 its locust part; at most two hours per machine (the plan of 2026-12-12 as amended at CH9.1a1), the other rows the roadmap's CH9.1d | H4.G–H8.G, CH9.0 |
| **HR** | **RLST's FFTW interface and its adoption** (RLST's part done; CHR.2 and CHR.4 are the first implementation tasks) | | |
| CHR.1 | RLST's FFTW rework: tasks F0 to F8 of `rlst-fftw-design.md` | **Done**: RLST 0.11.0 (2026-10-25), with 0.12.0 (2026-10-26) the release to pin. The tests of RLST's design Section 7 (correctness matrix, identities, plans and arrays, concurrency, determinism in fresh processes) in CI on ubuntu-24.04 and macos-26; the licence warning in the README, the guide, the module documentation and `Cargo.toml` | none |
| CHR.2 | First implementation task, before CH2.0: tetraleaf's RLST pins moved to 0.12.0, the workspace dependency and `tetraleaf-octree/Cargo.toml`'s own pin together; the `[patch]` for green-kernels left on 0.10.2, since green-kernels uses `rlst::simd`, which 0.12 removes; `CLAUDE.md`, `tetraleaf-plan/CLAUDE.md` and `docs/design/workspace-structure.md` updated; the `fftw` feature not yet added | compiled and run, since the review of draft 0.7 compiled nothing: the default members build, pass Clippy with `-D warnings`, test and document; the MPI tests (tetraleaf-plan's `mpi_regressions`, octree's MPI examples) and the weekly examples job pass; `cargo check --workspace --all-targets` builds the spikes, green-kernels on its own RLST 0.10.2; `cargo tree -e normal` on the default members lists no fftw-sys; a `cargo deny` licence check of the default set added to CI; the `cmake` install of CI and the `cmake` entry of `tools/gh200/spack.yaml`, which names RLST's build as its reason, kept or dropped by a build without them, since RLST 0.11 dropped its `cmake`, `cc`, `bindgen` and `git2` build dependencies (other crates may still need `cmake`: checked, not assumed); the weekly `run-dependency-checks` job (`cargo upgrades`) no longer reports `rlst`; constraint 1 of Section 2: Laplace fixtures and bit identity across threads, overlap and ranks, and Laplace benchmarks within noise on the M3 Max, locust and Kathleen (D9). Fallback: if any condition fails, tetraleaf stays on RLST 0.10.2 and does not offer the `fftw` feature; nothing else is affected | CHR.1, D9 |
| CHR.3 | A thin internal wrapper in `tetraleaf-exec`, behind the `fftw` feature (`fftw = ["rlst/fftw_system"]`), over RLST's plans for the φ step: one plan per (level, N_φ) of 2P − 1 (or 2P) rings along the φ axis, interleaved per-box scratch, `Rigor::Estimate`, executed per box by any rayon worker; fingerprints all-gathered at build | against the product path on the layout of one high-frequency level, to round-off; a box's bits identical across batch positions, batch sizes and thread counts; with a fingerprint made to differ on one of two ranks (a test hook), both ranks run the product; the feature off by default; the CI job with the feature, with `pkg-config`, the FFTW version report and the `cargo deny` entry for fftw-sys (closed unrun, the wrapper CH4.6b's: amended at the plan of 2026-12-12) | CHR.2, CH0.9 |
| CHR.4 | First implementation task, beside CHR.2: the FFTW builds of the machines of record | compiled and run: `pkg-config --modversion fftw3 fftw3f` and `rlst::fftw::version()` (its SIMD suffixes) on the M3 Max (Homebrew), locust (spack's FFTW through `tools/gh200/env.sh`, not the RPM's 3.3.8), Kathleen (`fftw/3.3.10`) and CI; RLST 0.12's own `cargo test --features fftw_system` on each, `fftw_determinism` included; the FFTW version, precisions and SIMD of each machine recorded in `tools/*/machine.md`. Fallback: a machine without FFTW in both precisions runs the product, or rustfft (D7) | none |

## 11. Alternatives considered

| Scheme | Low-frequency levels | High-frequency levels | Verdict here |
| --- | --- | --- | --- |
| **Gumerov–Duraiswami 2009** | spherical harmonics, RCR | same expansions; M2L via one conversion per box to signatures, diagonal | adopted as the skeleton, with the diagonal form per offset class (Section 3.6) instead of per level |
| Diagonal form per level, as in draft 0.6 | | the level switch P − p_hi ≤ 2 | replaced: unstable for the nearest classes at ε ≤ 10⁻⁶ by the bound of Section 3.6 |
| Two-box separation on high-frequency levels | | larger V lists; the nearest offset at 3w | not adopted: stabilises the diagonal form much further down, but changes the U and V lists, so `tetraleaf-plan`, and enlarges the near field; the per-class rule gets the stability without it |
| Cheng et al. 2006 | spherical harmonics with six-direction exponential M2L | signatures with interpolation and filtering between levels | its low-frequency M2L adopted as an optional strategy (H6); its high-frequency part not, because the per-box conversion of the skeleton needs no interpolation |
| Cecka–Darve 2013 | none (low-frequency breakdown) | uniform (θ, φ) signatures, FFT interpolation, diagonal M2M, M2L and L2L | upgrade path for the high-frequency levels beyond kD ≈ 10³; its reflection classes adopted |
| Chaillat–Collino 2015 | plane waves, propagating and evanescent | plane waves | not adopted: plane waves on the low-frequency levels, where most boxes are, replace the operators this library is fast at, and the evanescent part is directional; its error estimates are useful for p_l and the regime boundary |
| FMM3D `hfmm3d` as built | spherical harmonics with plane waves up to boxes of 8 wavelengths (amended at CH0.4; 32 by its documentation) | point and shoot (sub-optimal, by its documentation) | benchmark |
| Directional (Engquist–Ying; Messner–Schanz–Darve; Börm–Melenk; Chollet et al.) | | | excluded (Section 1.3) |
| DMK (Jiang–Greengard), kernel-independent (kiFMM, Kailasa's extension to kD of 50–100) | | | excluded; kifmm-rs is a useful external baseline at low kD |

Practical record of the skeleton: the authors' 2009 code (Fortran 95, OpenMP, a 4-core PC)
solved kD = 500 with 1.5 million unknowns in 4.7 GB, with only the near field and the
low-frequency M2L parallelised; it was used for head-related transfer functions to 20 kHz,
extended to the indirect BEM, tested by ESI before inclusion in its products, and ported to
a CPU/GPU hybrid reported at about 10× on one PC (a 2017 abstract only). Their runs used a
prescribed 10⁻⁴, where their switch and the bound of Section 3.6 agree. Unproven: the
diagonal form at tighter tolerances, the high-frequency levels in parallel, translation
operators on a GPU, and coaxial stability at large degree. S6, H0 and H8 address exactly
these.

Cecka and Darve's diagonal M2M and L2L have a measured price now: the census puts this library's O(p³) M2M and L2L at
21 % (kD = 500) and 31 % (kD = 1000) of W1's modelled work at 10⁻⁶, on the coarse levels whose shared rows limit H8's
scaling (Section 6.6) (amended at the HR, H0 and H8 gate). They stay the upgrade path, not a task.

## 12. Decisions needed

| ID | Decision | Proposal |
| --- | --- | --- |
| D1 | Target kD range and tolerances | sets the memory budget and, with D6, the order of H4 and H6; for example kD ≤ 500 at 10⁻³ to 10⁻⁸, knowing from Section 3.6 that the diagonal form is expected to pay mainly at 10⁻³ to 10⁻⁶ and on the top levels only at tighter tolerances (S6 confirms) |
| D2 | Placement: modules in the layer crates (A) or separate crates (B) | A (Section 6.1) |
| D3 | f32 scope | f64 only until H7; then f32 on low-frequency configurations that pass an accuracy contract; high-frequency levels in f32 only if S6 finds classes stable in f32. No high-frequency Helmholtz on Metal otherwise (Section 1.3). At H7's close the Helmholtz device path is f64 only; f32 and Metal are refused at build, the f32 contracts the roadmap's CH7.7 (amended at the plan of 2026-12-12). Read again at CH7.7: f32 at ε ≥ 10⁻⁴ on every regime measured, host and device (CUDA, Metal), the high-frequency levels by the form's f32 bound or RCR; below 10⁻⁴ refused |
| D4 | Yukawa: own operator type, or the wavenumber kind as a type parameter of one operator | one operator, `HelmholtzOperator<T, K>`, with K resolved at build (Section 6.3), if CH2.1 shows no cost to the complex path. Signed off at CH2.1b (2026-11-28, amended at CH2.1b): one operator, `HelmholtzOperator<T>`, the kind a field resolved at build and read per level call or leaf body; no cost to the complex path measured (Section 6.3) |
| D5 | Source types in the first release | charges, real and complex, with potentials and gradients; dipoles when C6.4 exists for Laplace. Decided at CH1.1 (charges now, dipoles a later task); done at CH9.0 (CONVENTIONS version 5, §3.15; amended at H9.G) |
| D6 | Order of H4 and H6 | H6 first by default (Sections 7 and 10); H4 first only if D1 puts most of the work at kD of several hundred or more and loose tolerances |
| D7 | Host back ends for the φ step | the product as the default and reference; FFTW through RLST 0.12 behind the optional `fftw` feature (CH4.6), with the GPL warning; rustfft as a fast default without FFTW if S9 shows it deterministic per box and faster than the product, decided per machine (Homebrew's FFTW on the M3 Max has no SIMD); all behind a trait internal to `tetraleaf-exec`, since RLST provides none (its DF4). Signed off at CH0.9 (2026-11-26, amended at CH0.9; Section 6.7): the product the default and reference on every machine; rustfft the one optional FFT back end (CH4.6a), with a check across ranks and the M6's times; FFTW (CHR.3, CH4.6b) kept, off the priority list. Amended at CH4.6a2 (2026-11-26): the M6's times not taken (the user: "Skip the M6"); rustfft on the product's grid; the time rule's costs the product's under either φ step. CHR.3 closed unrun, the FFTW wrapper CH4.6b's (amended at the plan of 2026-12-12) |
| D8 | Whether the exponential M2L may become a default on low-frequency levels | after CH6.2, as Laplace's T11 decides for `PlaneWave`. Signed off at CH6.2h (2026-11-08), amended at CH6.1g and CH6.1h (2026-11-11): `Auto` takes it by the rule of Section 5.3; amended at CH4.3b2c (2026-11-22): unless the diagonal form's time rule, the default since, moves the level (Sections 5.3, 6.4); on real and complex k; on Yukawa by Section 5.5's cost model per machine class (CH2.1d3b), without the 5π bound (amended at H2.G) |
| D9 | What "within noise" means in constraint 1 of Section 2 | the run-to-run spread of the Laplace baseline, repeated on each machine of record before the change, per benchmark; plus the C3S.4 throughput gate. No timed run on the M6: the machines of record for timings are locust and Kathleen (amended at the plan of 2026-12-12) |
| D10 | cubek-fft on the device | after S5 (CH0.5): adopt it (a new dependency, and the cubecl pin moved to the current 0.11.x, 0.11.3 on 2026-10-22, if 0.3.1 is needed), contribute twiddle tables and radix 3 and 5 upstream first, or keep the transform as a GEMM. Signed off 2026-12-12, before the spike: keep the transform as a GEMM; CH0.5 records the comparison (amended at the plan of 2026-12-12) |
| D11 | The maximum leaf width c_leaf (Section 3.7) | from S8: the largest c_leaf at which P2P and leaf costs stay within 10 % of their best on W1 and W3, expected between 0.5 and 1 |
| D12 | The reference workloads (Section 9.1) | the set of Section 9.1, fixed before H2 |
| D13 | RLST's `fftw_mkl` back end | **withdrawn**: RLST 0.11 removed `fftw_mkl` (its DF5) |
| D14 | Ownership and schedule of Phase HR | **closed**: RLST's maintainers shipped it in 0.11.0 (2026-10-25) and 0.12.0 (2026-10-26); tetraleaf's adoption is CHR.2 to CHR.4 |

## 13. References

### Sources consulted for this document

- N. A. Gumerov, R. Duraiswami, *A broadband fast multipole accelerated boundary element
  method for the 3D Helmholtz equation*, J. Acoust. Soc. Am. 125(1), 191–205 (2009);
  preprint: http://users.umiacs.umd.edu/~ramanid/pubs/Gumerov_Duraiswami_FMMBEM_Helm_revised.pdf
  (the truncation rule, the switch, the high-frequency M2L, the measurements quoted here).
- N. A. Gumerov, R. Duraiswami, *Recursive computation of spherical harmonic rotation
  coefficients of large degree* (2014), https://arxiv.org/abs/1403.7698.
- N. A. Gumerov, A. E. O'Donovan, R. Duraiswami, D. N. Zotkin, *Computation of the
  head-related transfer function via the fast multipole accelerated boundary element method
  and its spherical harmonic representation*, J. Acoust. Soc. Am. 127(1), 370–386 (2010).
- N. A. Gumerov, R. Duraiswami, *Fast multipole accelerated boundary element method for the
  Helmholtz equation in three dimensions on heterogeneous architectures*, abstract,
  J. Acoust. Soc. Am. 141(5), 3535 (2017).
- H. Cheng, W. Y. Crutchfield, Z. Gimbutas, L. F. Greengard, J. F. Ethridge, J. Huang,
  V. Rokhlin, N. Yarvin, J. Zhao, *A wideband fast multipole method for the Helmholtz
  equation in three dimensions*, J. Comput. Phys. 216, 300–325 (2006).
- C. Cecka, E. Darve, *Fourier-based fast multipole method for the Helmholtz equation*,
  https://arxiv.org/abs/0911.4114; published in SIAM J. Sci. Comput. 35(1) (2013)
  (volume and issue to be verified against the journal).
- S. Chaillat, F. Collino, *A wideband fast multipole method for the Helmholtz kernel:
  theoretical developments*, Comput. Math. Appl. (2015), https://hal.archives-ouvertes.fr/hal-01121687.
- E. Grasso, S. Chaillat, M. Bonnet, J.-F. Semblat, *Application of the multi-level
  time-harmonic fast multipole BEM to 3-D visco-elastodynamics*, Eng. Anal. Bound. Elem.
  (2012), https://hal-ensta-paris.archives-ouvertes.fr/hal-00645208.
- cubek-fft (part of cubek), https://github.com/tracel-ai/cubek/tree/main/crates/cubek-fft,
  read at 0.3.0 and on main (2026-10-20): `src/fft/cfft.rs`, `src/fft/fft_parallel.rs`,
  `src/fft/limits.rs`, `tests/fft/cfft.rs`.
- RLST 0.12.0, https://github.com/tbetcke/rlst (tag `v0.12.0`): `CHANGELOG.md` (0.10.3 to
  0.12.0), `rlst/Cargo.toml`, `rlst/build.rs`, `rlst/src/fftw.rs`, `rlst/src/fftw/plan.rs` (the
  rules on threads and determinism), `rlst/tests/fftw_determinism.rs`, the CI workflow;
  `docs/fftw/rlst-fftw-design.md` (draft 0.19, implemented in 0.11.0: Sections 3, 4.6, 4.7,
  10 and 11) and `docs/fftw/F8b-benchmarks.md`. RLST 0.10.2, `src/fftw.rs`, for the interface
  it replaced.
- green-kernels at rev 7d757c5, https://github.com/bempp/green-kernels: `Cargo.toml` and its
  use of `rlst::simd` in `src/laplace_3d.rs`, `src/helmholtz_3d.rs` and
  `src/modified_helmholtz_3d.rs`.
- FFTW's licence: https://fftw.org/doc/License-and-Copyright.html (GPL version 2 or later)
  and MIT's Technology Licensing Office,
  https://tlo.mit.edu/technologies/fftw-fastest-fourier-transform-west (non-free licences).
- FMM3D documentation, https://github.com/flatironinstitute/FMM3D/blob/master/docs/index.rst
  (plane waves for Helmholtz up to boxes of 32 wavelengths, point and shoot above; its code,
  `src/Helmholtz/hfmm3d.f` of v2.1.0, stops at Re(k w) ≤ 16π, boxes of 8 wavelengths:
  amended at CH0.4, spikes/pw-quadrature/SPIKE_REPORT.md §2.4).
- FMM-Yukawa (exponential expansions for screened Coulomb interactions),
  https://data.mendeley.com/datasets/wrt6627sr8.
- S. Jiang, L. Greengard, *A dual-space multilevel kernel-splitting framework for discrete and
  continuous convolution*, https://arxiv.org/abs/2308.00292 (excluded here).
- S. Kailasa, PhD thesis, UCL, https://discovery.ucl.ac.uk/id/eprint/10208866;
  kifmm-rs, J. Open Source Softw., https://joss.theoj.org/papers/10.21105/joss.07124.
- The review of draft 0.6 (2026-10-21): the numerical checks behind Sections 3.6 and 7 and
  Appendix B, with the seed script of Appendix B.1.
- The review of draft 0.7 against RLST 0.12 (2026-10-26), from the repositories only.
- This repository: laplace-fmm-plan.md (§2.4, §3.2, §3.3, §5.4, §6.2, §6.3, §8.2, Phase 3
  C3.4), CONVENTIONS §3.3, §3.6–§3.9, §3.12–§3.14, node-m2l.md, scale-out.md,
  docs/phase6/README.md (decision 6), docs/phase6/T9-fmm3d-comparison.md and
  `tools/fmm3d/` (the pinned FMM3D v2.1.0 build, the driver and its normalisation check),
  `tetraleaf_tables::rotation`; for draft 0.8 the root and `tetraleaf-octree/` manifests, `Cargo.lock`,
  `.github/workflows/`, `CLAUDE.md`, `docs/design/simd-p2p.md` (§8.4), `tools/kathleen/` and
  `tools/gh200/`.

### Further reading (cited from the reference lists above; verify before citing)

- V. Rokhlin, *Diagonal forms of translation operators for the Helmholtz equation in three
  dimensions*, Appl. Comput. Harmon. Anal. 1, 82–93 (1993).
- L. Greengard, J. Huang, V. Rokhlin, S. Wandzura, *Accelerating fast multipole methods for
  the Helmholtz equation at low frequencies*, IEEE Comput. Sci. Eng. 5(3), 32–38 (1998).
- N. A. Gumerov, R. Duraiswami, *Recursions for the computation of multipole translation and
  rotation coefficients for the 3-D Helmholtz equation*, SIAM J. Sci. Comput. 25(4),
  1344–1381 (2003) (the identity (S|S) = (R|R) of Section 3.1 and the coaxial recursions);
  *Fast Multipole Methods for the Helmholtz Equation in Three Dimensions*, Elsevier (2004).
- E. Darve, *The fast multipole method I: error analysis and asymptotic complexity*, SIAM J.
  Numer. Anal. 38, 98–128 (2000); *The fast multipole method: numerical implementation*,
  J. Comput. Phys. 160, 195–240 (2000) (the low-frequency breakdown of the diagonal form).
- J. Sarvas, *Performing interpolation and anterpolation entirely by fast Fourier transform in
  the 3-D multilevel fast multipole algorithm*, SIAM J. Numer. Anal. 41, 2180–2196 (2003).
- Q. Carayol, F. Collino, *Error estimates in the fast multipole method for scattering
  problems*, Parts 1 and 2, ESAIM: M2AN 38 and 39 (2004).
- L. Greengard, J. Huang, *A new version of the fast multipole method for screened Coulomb
  interactions in three dimensions*, J. Comput. Phys. 180 (2002).

## Appendix A. Revision history

- **Draft 0.1** (2026-10-20): first written from the design discussion of that day.
- **Draft 0.2** (2026-10-20): code shared with Laplace no longer excluded but governed by a
  measurable rule (Section 2, constraint 1); shared drivers extracted only when a second
  user exists, first for Yukawa in Phase H2 (Section 6.2).
- **Draft 0.3** (2026-10-20): FMM3D an independent correctness reference from Phase H1 on,
  with a two-point convention check (CH1.4), fixtures generated through `tools/fixtures/`,
  and comparisons at matched accuracy after H4 and H7.
- **Draft 0.4** (2026-10-20): the φ step of the signature transforms uses an FFT where one is
  available: FFTW through RLST behind an optional feature, off by default, with a GPL
  warning; the product transform stays the default and the reference; cubek-fft assessed
  on the device by spike S5.
- **Draft 0.5** (2026-10-20): a complete rework of RLST's FFTW interface instead of narrow
  extensions, designed in `rlst-fftw-design.md`.
- **Draft 0.6** (2026-10-20): the RLST rework made a prerequisite phase, HR, ahead of H0;
  the RLST pin move (CHR.2) and the tetraleaf wrapper (CHR.3) added.
- **Draft 0.7** (2026-10-21), after a review of draft 0.6. Major changes:
  - **Stability of the diagonal form (Section 3.6).** With the transfer-function bandwidth
    2P − 2 of Section 5.4 and the nearest V-list offsets at two box widths, the transfer
    functions carry terms of up to 10¹⁵ on levels that draft 0.6 classed as high frequency at
    10⁻⁶. The level switch of draft 0.6 is replaced by a choice per (level, offset class)
    between the diagonal form and RCR, decided by a rounding bound computed at build time and
    confirmed by spike S6. In exact arithmetic both give the same truncated M2L, so the choice
    is about rounding and time only.
  - **Phase HR off the critical path (Sections 6.7 and 10).** The RLST FFTW rework becomes an
    independent track. No Helmholtz phase waits for it; only the optional FFTW back end of the
    φ step (CH4.6) uses its release. S5 takes the product transform and an
    extended-precision DFT as references. CHR.2 gains a fallback. §3.15 waits only for spikes
    S1–S3 and the FMM3D convention check.
  - **Real coaxial coefficients for real k (Sections 3.1 and 5.2).** (S|S) = (R|R) are real
    for real k, so M2M and L2L are real operators; only (S|R) is complex.
  - **Complex densities first-class (Sections 3.3, 4 and 6.3).** Split charge planes form one
    complex expansion at P2M; outputs are split planes.
  - **Leaves kept low frequency (Section 3.7).** A maximum leaf width in wavelengths sets a
    minimum depth, so every leaf, and therefore every M2P and P2L, is on a low-frequency level.
  - **Memory model (Section 7).** Signature scratch, padding, the RCR tables of
    high-frequency levels and the replicated top per node are counted, for a sphere-surface
    workload as well as the full cube.
  - **FFT plans per box (Section 6.7)**, so that a box's bits do not depend on batch shape.
  - **Device phase (H7)** gains P2P and the leaf operators.
  - **Reference workloads (Section 9.1)** define the kD gates and the error norms.
  - **Phase order.** RCR on every level (H3) is the first deliverable, correct at any kD; the
    exponential M2L (H6) comes before the high-frequency levels (H4) by default.
  - **New spikes:** S6 (stability of the diagonal form), S7 (truncation under realistic
    geometry), S8 (workload census and memory model), S9 (FFT plans, bits and host timing).
  Smaller corrections:
  - Section 3.2: the span of the Racah scale factors stated precisely (√((n!)²/(2n)!) per
    degree; (2n)!/(n!)² across a rotation block; f64 range left near n ≈ 515).
  - Section 3.4: the k → 0 limit called asymptotic, with the orders of its corrections;
    exponential scaling for Yukawa above κ r ≈ 1.
  - Section 5.3: the cube group acts by signed permutations only for the elements that fix
    the z-axis; Classes and Batched listed as Helmholtz strategies.
  - Section 5.2: one rotation block set per M2M level (β and π − β related by a signed
    permutation).
  - Section 5.5: pruning stated for the V, W and X lists, with zeroed buffers and a
    geometric criterion.
  - Section 6.7: the padding claim corrected (at most about 10 % above 4P − 3 from p ≈ 33,
    not 3 %); `fftw_mkl` not supported until tested; `cargo deny` and docs.rs features for
    licence hygiene.
  - Section 6.3: the table cache keyed per level, with an eviction cap; p calibrated per
    (k a_l, ε) rather than per kD band.
  - Section 10: the dependency diagram matches the component table; H7 no longer depends on
    H6, nor H8 on H7; CH1.4 depends only on a draft of §3.15.
  - Units: MiB used throughout for table and buffer sizes.
  - Appendix B.1: the seed script for spike S6, kept in this document.
- **Draft 0.8** (2026-10-26), after a review of draft 0.7 against RLST 0.12. Major changes
  are listed at the top of the document. Smaller corrections:
  - Section 3.3 and Section 4 item 7: signatures interleaved on the host, split planes on
    the device.
  - Section 5.7: green-kernels' Helmholtz and modified-Helmholtz kernels as an external P2P
    baseline.
  - Section 6.1: spikes are workspace members outside `default-members`; S9 outside the
    workspace.
  - Section 6.7: RLST's repository on GitHub; the API names of RLST 0.12; one measured
    per-box FFTW time; packed per-box buffers stay in class 0; the warning names the
    fftw-sys bindings; the CI job adds `pkg-config` and an FFTW version report;
    `cargo tree -e normal` replaces the lock-file check.
  - Section 8: R15, R16 and R19 updated; R21 and R22 added.
  - Section 9 item 6: fingerprints across ranks.
  - Section 10, CHR.2: the `cmake` installs of CI and of locust's spack environment
    checked, since RLST 0.11 dropped its `cmake`, `cc`, `bindgen` and `git2` build
    dependencies; the weekly `cargo upgrades` job named.
  - Section 12: D7 (an internal trait, decided per machine), D10 (cubecl 0.11.3), D13
    withdrawn, D14 closed.
- **Amended at H3.G, 2026-11-02** (draft 0.8 stays the plan of record; signed off by the
  user, "i agree with the recommendations"; `docs/helmholtz/gates/H3.md` §4, C1–C6):
  - Section 3.5: the calibrated rule of CH3.3, its plateau and the measured degrees beside
    the formula's; the Laplace comparison with the measured Helmholtz plateau (C1).
  - Section 5.3: the measured degree range (7 to 24 in D1's range, not 20 to 60); Batched as
    its own level call (CH3.2c); the Auto rule (CH3.2d) (C2).
  - Section 7: an "H3 measurements" paragraph, the work split re-estimated with the
    calibrated degrees; CH0.8b's census on the calibrated rule (C3).
  - Section 10 table: CH3.6 also depends on CH3.4; CH3.2d in CH3.2's row; CH3.5 closed as
    a record; CH4.0, CH4.0b and CH4.0c added to H4 (C4).
  - Section 10 diagram and text: the edge H2 → H3 is CH2.0 and CH2.4 (C5).
  - Section 9.1: the box measure of the full-target crosscheck, reported, not gated (C6).
- **Amended at CH0.4, 2026-11-03** (spike S4, spikes/pw-quadrature/SPIKE_REPORT.md; signed off
  by the user on PR #178, "yes to 2 and 3"; this line added at H6.G): FMM3D's plane waves stop
  at boxes of 8 wavelengths, Re(k w) ≤ 16π, not the 32 of its documentation (Sections 5.3,
  9.2, 11 and 13).
- **Amended at CH7.5a, 2026-11-05** (signed off by the user on PR #187, "Please do as
  recommended"): Section 10 table, CH7.5 split into Laplace's plane-wave M2L on the device
  (CH7.5a–c, a new row) and Helmholtz's exponential M2L on the device (CH7.5d, the former
  CH7.5, now needing CH7.5c); Section 6.5's device list names CH7.5d.
- **Amended at CH0.6, 2026-11-06** (spike S6, spikes/diagonal/SPIKE_REPORT.md; signed off
  by the user on PR #191, "i agree with the recommendations", questions 1–7): Section 3.6's
  bound (C_T = 0.15, C₀ = 200, θ = 1/2, the damping factor e^{Im(k)(|t| + 2a)}; f32
  C_T = 0.18, C₀ = 50; interpolated T C_T = 0.23), its classes table at kD = 500, the f32
  and complex-k paragraphs and the seed's errors in 3D; Section 3.5 notes the 2007 report's
  p_high term; Sections 5.4 and 5.6: T from extended precision (per sample or
  interpolated), the damping factor; Sections 1 and 6.5: f32 on high-frequency levels by
  D3.
- **Amended at CH6.2h, 2026-11-08** (D8, tetraleaf-validate/results/helmholtz-ch6-2h.md; signed off
  by the user on PR #200, "1–5 as recommended"; this line added at H6.G): Section 5.3, `Auto`
  takes the exponential M2L by default on the levels of its rule at ε ≥ 10⁻⁶; Section 6.4, the
  selection on low-frequency levels with it, no boxes term.
- **Amended at CH6.1g, 2026-11-11** (tetraleaf-validate/results/helmholtz-ch6-1g.md; signed off by the
  user on PR #203, "Lift for 10⁻⁸–10⁻⁷ only (Recommended)"; this line added at H6.G): Section
  5.3, D8 also at 10⁻⁸ ≤ ε < 10⁻⁷, iprec 3 with the level's degree raised to max(p_l, 32).
- **Amended at CH6.1h, 2026-11-11** (tetraleaf-validate/results/helmholtz-ch6-1h.md; signed off by the
  user on PR #204, "Lift it (Recommended)"; this line added at H6.G): Section 5.3, D8 also at
  10⁻⁷ ≤ ε < 10⁻⁶, the M2L alone raised to max(p_l, 28).
- **Amended at H6.G, 2026-11-12** (draft 0.8 stays the plan of record; signed off by the user,
  C1–C8 "Accept all (Recommended)"; `docs/helmholtz/gates/H6.md` §4):
  - Section 5.3: the exponential M2L's bullet restated as built, with D8's rule and the
    measured gains; the three reasons kept as the expectation (C1).
  - Section 3.5: the M2L's resolving degree p_w on levels with waves below 10⁻⁶ (C2).
  - Section 7: an "H6 measurements" paragraph, the waves buffer under the node budget, the
    raised stores, the build and the times (C3).
  - Section 8: R7's mitigation as done and what remains (C4).
  - Section 2, constraint 9: the execution split may read the threads and a rank's computed
    boxes when no bit depends on it (C5).
  - Section 9.2: the H6 row's coverage; FMM3D's misses of ε at eps = 10⁻³, so time at matched
    accuracy (C6).
  - Sections 10 and 12: H6 adopted under `Auto`; CH6.1a–h and CH6.2a–i; CH7.5d; D8's row (C7).
  - Appendix A: the lines of CH0.4, CH6.2h, CH6.1g and CH6.1h (C8).
- **Amended at the review after the H6 gate, 2026-11-12** (`docs/reviews/2026-11-12-H6.md`,
  M10 and B1; signed off by the user on PR #209, question 5, "I agree"), editorial:
  - The header: draft 0.8 is the plan of record (D0), no longer "nothing here is signed off".
  - Section 3.5: under the example table, the built tree's leaves on level 7, not 8.
  - Section 7: the 22.4 s of W1 at kD = 500 is our evaluation with the build apart, FMM3D's
    times its whole call.
  - Sections 3.4 and 3.1 against CONVENTIONS §3.15 (M2) are left to CH1.3d.
- **Amended at CH4.0, 2026-11-12** (tetraleaf-validate/results/helmholtz-ch4-0.md; signed off by the
  user on PR #211, question 3, "yes to Q3"): Section 6.4, Batched under `Auto` only where its
  columns per table read reach m* of the machine class, its blocks split by the threads with no
  bit changed, and the dense tables under a node budget (8 GiB, question 1).
- **Amended at CH4.0b, 2026-11-12** (tetraleaf-validate/results/helmholtz-ch4-0b.md; signed off by
  the user on PR #212, "Sign off 1 and 2 as recommended"): Section 9.1, the box measure a gate bound
  of 100 ε beside the ℓ2 tolerance, which ε stays (question 1); the charges of §9.1 unchanged
  (D12), with the smooth densities in the verification of CH4.0c, CH4.3 and CH4.4 (question 2).
- **Amended at CH4.0c, 2026-11-13** (tetraleaf-validate/results/helmholtz-ch4-0c.md; PR #214, its
  question 1, signed off by the user after the merge, "Sign off as recommended"): Section 3.5,
  the degree rule also checked at x = 216 and 108 (W1 at kD = 1000): within ε, and the levels
  beyond the measured x ≤ 65 move the error by under 1 % when raised. A check of accuracy, not
  of the smallest degrees: CH4.3's recalibration stays.
- **Amended at CH4.0d3, 2026-11-14** (tetraleaf-validate/results/helmholtz-ch4-0d3.md; PR #219, its
  questions 1–4 as built, signed off by the user, "I agree with the recommendation"): Section 3.7, the
  builder's c_leaf 2 (D11's 1 the leaf rule's constant; CH4.3 re-decides it with the
  high-frequency rule) and the P2P's phase below 44 c_leaf with V pairs made near pairs.
- **Amended at CHA.1, 2026-11-19** (`spikes/README.md`, `docs/helmholtz/tasks/CHA.1.md`;
  review 2026-11-12, K3 and U1; signed off by the user at CHA.1's plan, "Keep all, none
  archived (Recommended)" and "One spikes workspace (Recommended)"): Section 6.1's `spikes/`
  row, the spikes a workspace of their own with their own lock file, out of the root's.
- **Amended at CH1.3d2, 2026-11-19** (CONVENTIONS §3.15 at version 4,
  `docs/helmholtz/tasks/CH1.3d2.md`; review 2026-11-12, M2, left to this task by question 5
  of #209, the user, "I agree"; the corrections of CH1.1's sign-off 2 on #135, "1 and 2 as
  recommended"; the signature storage by the user at CH1.3d2's plan, "Leave layout to CH4.1
  (Recommended)"): Section 3.1, the locals carry 4π ik, applied by M2L, M2P and P2L;
  Section 3.4, the scale on the circumradius, the per-box damping factor, the exponential
  scaling on every level and no double factorial absorbed, and the level units; Section 4,
  item 6 (Yukawa's tables real as i^{n−n′} (E|F)) and item 7 (the signatures' storage left
  to CH4.1).
- **Amended at H1.G, 2026-11-19** (`docs/helmholtz/gates/H1.md` §4, corrections C1–C3; the
  user on #230, "Close, accept all (Recommended)"): Section 8, R12's row, and Section 9.2's
  "Limits" and H2 row record CH1.4's result for purely imaginary zk (CH1.4's question 3, signed
  off 2026-10-28, applied here); Section 4, items 1 and 3, the factor 4π ik on the crossing
  operators and S3's adopted Yukawa scaling (review 2026-11-19, M14); Section 9, item 2, the
  bound E read as measured ≤ 2E (CH1.3d1's sign-off on #228).

- **Amended at CH4.1a, 2026-11-19** (`tetraleaf-validate/results/helmholtz-ch4-1a.md` §1–§3; PR
  #234, its question 3, signed off by the user, "Q1-3 as recommended. Merge when green"):
  Section 6.7, the product's count as built (2P³ + 8P³ real multiply-adds per conversion,
  against about 68P³ in the table's count), the measured per-box cost (1–3 RCR pairs) and the
  FFT's bound (about 1–2 % of W1 at kD = 500's run).
- **Amended at CH4.2c2, 2026-11-20** (`tetraleaf-validate/results/helmholtz-ch4-2c2.md` §2–§3; PR #241,
  its question 1, signed off by the user, "Both questions as recommended"): Section 5.4, the
  interpolated build of the transfer functions the default, the per-sample build the trusted
  path.
- **Amended at CH4.3c2, 2026-11-21** (`tetraleaf-validate/results/helmholtz-ch4-3c2.md`; PR #249,
  its questions 1 and 2, signed off by the user, "Merge when green" and "q2 and Q3 as you
  recommend"): Section 3.5, the calibrated rule's high-frequency branch refitted (excess linear
  in L, raised by 2 for the constant density, capped by CH3.3's branch), CH3.3's rule kept
  beside it, and the example table's calibrated degrees on levels 2 and 3.
- **Amended at CH4.3b2c, 2026-11-22** (`tetraleaf-validate/results/helmholtz-ch4-3b2c.md` §5, §9; PR
  #251, its questions 1–5, signed off by the user, "Q1-5 as recommended"): Section 5.3, D8's bullet,
  a level of D8's rule keeps the waves unless the diagonal form's time rule moves it; Section 6.4,
  the time rule the builder's default; Section 12, D8's row.
- **Amended at CH4.3d1, 2026-11-22** (`tetraleaf-validate/results/helmholtz-ch4-3d1.md` §7, §8; PR
  #252, its questions 1–3, signed off by the user, "Q1-3 as recommended"): Section 3.6, the
  shorter transfer function analysed (⌈3(P − 1)/2⌉ and the excess-bandwidth length per pair at the
  FMM's degrees) and 2P − 2 kept; review 2026-11-12, M8, closed with it.
- **Amended at CH4.3c3, 2026-11-22** (`tetraleaf-validate/results/helmholtz-ch4-3c3.md` §2–§6, §8;
  PR #254, its questions 1–3, signed off by the user, "1-3 as recommended"): Section 3.5, the
  calibrated rule's high-frequency branch refitted on the worst density (W1's constant density
  scanned at x = 6.8–216 beside CH4.3c2's random charges; C = 2.00, a = −0.55, b = −4.66, d = 2),
  its cap raised from CH3.3's 0.80 to 0.82, so one degree above CH3.3's rule at x = 8–21 for
  ε ≤ 2 · 10⁻⁷; CH4.3c2's rule kept beside it; the example table's calibrated degrees on levels 3
  and 4 and the top level at kD = 100.
- **Amended at CH4.3e, 2026-11-22** (`tetraleaf-validate/results/helmholtz-ch4-3e.md` §6; PR
  #253, its questions 1–3, signed off by the user, "Q1-3 as recommended"): Section 3.7, leaves on
  levels of k a ≥ 2.8 whatever their M2L, with W and X lists, the leaf operators independent of
  the regime, under-resolved inputs with leaves up to c_leaf λ, and the builder's c_leaf 4;
  Section 5.1, the leaves' arguments; Section 5.7, the phase range (176 radians at c_leaf 4,
  the sine and cosine tested to 2¹⁰); D11 amended.
- **Amended at CH4.4b, 2026-11-23** (`tetraleaf-validate/results/helmholtz-ch4-4b.md` §4–§6; PR
  #256, its questions 1–3, signed off by the user, "Q1-3 as recommended"): Section 9.1, the worst
  box's 100 ε bound gated within D1's range (kD ≤ 500) and reported beyond it, the cause of the
  one worst box above it (W1 at kD = 1000, the plane wave's trace, 10⁻⁸: 114.7 ε, the tangent-point
  placement on levels 2–5 at once), and "no error concentrated at a class boundary" read
  one-sided (the default at most 1.1× RCR on each level).
- **Amended at H4.G, 2026-11-24** (`docs/helmholtz/gates/H4.md` §4, correction R3; the user on
  #258, "Accept all (Recommended)"): Section 7, the paragraph "H4 measurements": the signature
  scratch against the model, the fallback at one rank per core, the FMM's resident growth and
  build per k against FMM3D's, the diagonal form's gain.
- **Amended at CH4.8b, 2026-11-25** (`tetraleaf-validate/results/helmholtz-ch4-8a.md` §8,
  questions 2 and 3, signed off by the user on #260, "All decisions as recommended.";
  `tetraleaf-validate/results/helmholtz-ch4-8b.md`; PR of CH4.8b): Section 3.5, the calibrated
  rule's high-frequency branch with one degree of margin after its cap (`DegreeRule::margin`;
  CH4.3c3's rule kept as `DegreeRule::CH4_3C3`), the plateau unchanged, for W2's constant density;
  the example table's calibrated degrees on levels 2–6 and the top level at kD = 100 and 500.
- **Amended at H4.G, 2026-11-25** (the gate's second run, `docs/helmholtz/gates/H4.md` §0.5,
  corrections R7–R9; review `docs/reviews/2026-11-25-H4.md`, M20–M23 and B17; the user on #262,
  "Accept all (Recommended)"): Section 9.1, the worst box within D1 under the default (76.3 ε, a sample
  maximum, on both machine classes' trees) and ε relative to ‖φ_ref‖; Section 3.5, the rule verified
  for D1's tree depths, its missing level-count term and `h2` the recorded fallback; Section 7, "H4
  measurements", level 2's degrees under the default and the build at kD = 1000 at one rank × 40
  threads.
- **Amended at CH0.9, 2026-11-26** (`spikes/fft-plans/SPIKE_REPORT.md` §6; PR #264, its
  questions 1–3, signed off by the user, "Q1-3 as recommended"): Section 6.7, the plans per box
  confirmed (2P − 1 rings; the per-thread scratch of two boxes; split plans measured), the
  product's grid as built (`azimuth_count`, not 7-smooth) with a level's FFT grid left to its back
  end, and D7's outcome (rustfft the one optional FFT back end, FFTW off the priority list);
  Section 9, item 6; Section 10, CH4.6 split into CH4.6a (rustfft) and CH4.6b (FFTW), the diagram
  and the text after the phase list; Section 12, D7 signed off.

- **Amended at CH4.6a2, 2026-11-26** (`tetraleaf-validate/results/helmholtz-ch4-6a2.md`; PR #266,
  its questions 1–3, signed off by the user, "Q1-3 as recommended"): Section 6.7, "Grid sizes" (the
  product's grid at every level with rustfft, the smooth grid not built, CH4.6a3 closed unrun);
  Section 10, the CH4.6a row (the grid chosen, the M6 not timed); Section 12, D7 (the M6's times
  not taken; the time rule's costs the product's under either φ step).

- **Amended at CH2.1b, 2026-11-28** (`tetraleaf-validate/results/helmholtz-ch2-1b.md`; PR #274, its
  questions 1 and 2, signed off by the user, "Q1 and Q2 as recommended"): Section 5.5, D4's outcome
  and Yukawa's M2L as built (Rotation and Dense, Auto as Rotation, CH2.1d for the rest); Section
  6.3, the operator's kind a field resolved at build in place of the type parameter K, with the
  complex path's measured time; Section 12, D4 signed off.

- **Amended at CH2.2a, 2026-11-28** (`tetraleaf-validate/results/helmholtz-ch2-2a.md` §5; PR #277, its
  questions 1 and 2, signed off by the user, "Q1 and Q2 as recommended"): Section 6.3, "Table
  cache" (the store as built: in memory, per process, keyed per part, no on-disk store, the
  measured gains); Section 7, "Build cost" (the top level's share of the RCR tables' cost, an
  octave's and the same k's measured savings). Question 2 (the RCR M2L tables the diagonal form
  never reads) went to CH2.2b's roadmap line, no proposal text.

- **Amended at CH2.3c, 2026-11-30** (`tetraleaf-validate/results/helmholtz-ch2-3c.md`; PR #285, its
  questions 1–3, signed off by the user, "Q1-3 as recommended", question 1 subject to the transition
  runs on W3 at 10⁶, which passed, job 677675; question 1 then amended by the user, "Switch to 0.01 as
  recommended"): Section 5.5, θ_D = 0.01 and pruning the default on Yukawa with a tolerance.
  Question 3 (the pruned levels' zeros left out of the exchanges) became CH2.3e on the roadmap, off
  the priority list, no proposal text.

- **Amended at CH2.3d1, 2026-12-01** (`tetraleaf-validate/results/helmholtz-ch2-3d1.md`; PR #286, its
  questions 1–4, signed off by the user, "Q1-4 as recommended"): Section 3.5, "Truncation" (on Yukawa
  p_l reads κ a₀ beside κ a_l, CH2.3d1's rule, the FMM binding over the pair evidence); Section 5.5,
  "Degrees". Questions 1 and 3 (the rule opt-in until CH2.3d2; random charges paying 1.09–1.22× at
  κD ≥ 10) are on CH2.3d2's roadmap line.

- **Amended at CH2.3d2, 2026-12-01** (`tetraleaf-validate/results/helmholtz-ch2-3d2.md`; PR #287, its
  questions 1–4, signed off by the user, "Q1-4 as recommended"): Section 3.5, "Truncation" (the
  Yukawa term the default, its damping constant 0.10 for CH2.3d1's 0.15); Section 5.5, "Degrees"
  (`DegreeRule::CALIBRATED` the default). The cost on random charges (1.16× by geometric mean) and
  the plateau's own +1 left unamended need no proposal text.

- **Amended at CH2.1d3a, 2026-12-03** (`tetraleaf-validate/results/helmholtz-ch2-1d3a.md`; PR #291, its
  questions 1–3, signed off by the user, "Q1-3 as recommended"): Section 5.5, the last paragraph (Auto
  on Yukawa by its own Batched rule: crossover 14 x86, 12 NEON, 10 scalar; m* at μ = 1.2 x86, 1.45
  NEON; no waves until CH2.1d3b). The sweep's misses against 1.10 accepted as named and the V rule's
  price under Auto left to CH2.1d3c need no proposal text.
- **Amended at CH2.1d3b, 2026-12-03** (`tetraleaf-validate/results/helmholtz-ch2-1d3b.md`; PR #292, its
  questions 1–4, signed off by the user, "Q1-4 as recommended"): Section 5.5, the last paragraph (Auto on
  Yukawa takes the waves by a cost model per machine class on the wave count, after the plan; no 5π bound
  on Yukawa; the V rule prices candidates as the Batched rule's M2L; the halving off the list). The V
  rule's pricing by the M2L the operator runs, left to CH2.1d3c, needs no proposal text.
- **Amended at CH2.5, 2026-12-03** (`tetraleaf-validate/results/helmholtz-ch2-5.md` §7; PR #295, its
  questions 1 and 2, signed off by the user, "Q1 and 2 as recommended"): Section 8, R12 (measured on
  random charges; on W1's constant density FMM3D's ∇φ misses inside the reliable region, up to 33×;
  at κD = 1000 and 10⁻⁸ a 1.56× miss); Section 9.1, which of φ and ∇φ is the safer measure depends on
  the field (φ under Yukawa on that density); Section 9.2, "Limits" and the H5 row (CH5.3 reads both).
  Question 2 (the acceptance as read) needs no proposal text.
- **Amended at H2.G, 2026-12-04** (`docs/helmholtz/gates/H2.md` §4; review
  `docs/reviews/2026-12-03-H2.md`, M24, A14, M25, M27, B19; signed off by the user, "Close, accept all"):
  Section 3.5, "Truncation" (C3: the Yukawa term calibrated with RCR on every level, its field-norm
  cause not measured, RCR's error under damping a measured alternative, a₀ the domain's circumradius,
  CH2.3f to recheck it; "not per kD band" qualified for κ a₀); Section 5.5, "Pruning" (C1: the pruned
  levels' multipoles still exchanged as zeros until CH2.3e) and "Degrees" (C3); Section 9.1 (C4: the
  sentence on φ and ∇φ reworded; the sampled norm against the all-target one); Section 12, D8 (C2: on
  Yukawa Auto takes waves by Section 5.5's cost model).
- **Amended at CH2.3f1, 2026-12-04** (`tetraleaf-validate/results/helmholtz-ch2-3f1.md` §7; PR #302, its
  questions 1–4, signed off by the user, "Q1-4 as recommended"): Section 3.5, "Truncation" (what the
  Yukawa term compensates as measured: mostly the truncated (S|R) M2L's error under damping, at κD 100–300
  a residual the waves share, the field norm not the binding cause at κD ≥ 500; the term kept as the
  default, within ε and the bound on AVX-512, AVX2 and NEON); Section 5.5, "Degrees" (the same, and named
  Rotation with the near rules off stated as outside the term's cover, up to 444 ε at κD = 1000).
  Question 1 (the term kept) changes no rule; question 3 (CH2.3h, the plateau without gradients, off the
  priority list) and question 4 (CH2.3f2 closed with this amendment) are on the roadmap.
- **Amended at CH5.1b, 2026-12-05** (`tetraleaf-validate/results/helmholtz-ch5-1b.md` §10; PR #304, its
  questions 1–4, signed off by the user, "Sign off Q1–4, then merge (Recommended)"): Section 3.5,
  "Calibrated" (complex k's degrees at Re(k) a and the tolerance of the complex-k term c = 12, c₂ = 0.10,
  F = 100, the waves at the same ε_l, "not per kD band" qualified for Im(k) a₀; why Re(k) a alone and Yukawa's term at κ = Im k miss; the evidence on
  three machine classes and the cost); Section 5.6 (the degrees read the damping through that term; the
  damped bound under them CH5.1c's). Questions 2 (c₂ = 0.10) and 3 (the term's tightening kept at
  Im kD ≈ 1) are in the term's constants; question 4 (two notes for CH5.1c) is on the roadmap.
- **Amended at CH5.1c1, 2026-12-05** (`tetraleaf-validate/results/helmholtz-ch5-1c1.md` §8; PR #305, its
  questions 1–4, signed off by the user, "Q1-4 as rexommended"): Section 3.6, "Complex k" (S6's factor
  covers S6's placements, not clusters at the farthest corners, where the per-pair rounding grows like
  e^{Im(k)(|t| + 4a)}; the rule judged by the input-relative measure per pair and the FMM's errors; the
  radii's factor e^{Im(k) 2a} fitted there, CH5.1c2 to confirm it; C_T and C₀ kept). Question 1 (within 2E
  read as within 2 c E_d, c = 1.25) and question 2 (CH5.1c2 confirms e^{Im(k) 2a}) are on the roadmap's
  CH5.1c2; question 4 (C_T and C₀ unchanged, the real-k cases in CH5.1c2) too.
- **Amended at CH5.1c2, 2026-12-05** (`tetraleaf-validate/results/helmholtz-ch5-1c2.md` §10; PR #306, its
  questions 1–4, signed off by the user, "Q1-4 as recommended"): Section 3.6, "Complex k" (the FMM refuted the
  radii's factor as a default: 1.58–1.60 ε on damped W1 at 10⁻⁵ on every class, a 317 ε box on W1@16 at 10⁻⁸;
  S6's factor stays the default, the radii's an f64 option); Section 9.1 (the diagonal form's 1.1× against
  the form off read against RCR on the form's levels with the added error, at most 0.1 ε, for real and
  complex k). Question 3 (C_T and C₀ kept) and question 4 (CH5.1c's second Also closed) change no section.
- **Amended at CH5.2, 2026-12-06** (`tetraleaf-validate/results/helmholtz-ch5-2.md` §9; PR #307, its
  questions 1–3, signed off by the user, "Q1-3 as recommended"): Section 5.6 (its last sentence: S6's factor
  stays the bound's under the complex-k degrees, and the FMM is within target on weakly damped cases with no
  rule changed). Question 2 (the references shared across machine classes accepted) and question 3 (the
  all-target ℓ2 reported beside the samples, not gated) change no section.
- **Amended at CH5.3, 2026-12-06** (`tetraleaf-validate/results/helmholtz-ch5-3.md` §7; PR #308, its
  questions 1–3, signed off by the user, "Q1-3 as recommended"): Section 8 (R12's row: for complex k the region
  read by Im k, FMM3D's ∇φ on W1's constant density missing inside it by up to 62.6×), Section 9.1 (the worst box
  under complex k, 86.3 ε in the full-target crosscheck, its measure named beside `helmholtz_boxes`' 61.6 ε),
  Section 9.2 ("Limits" for complex k; the H5 row, what CH5.3 compared). Question 3 (the acceptance as read)
  changes no section.
- **Amended at the H5 gate, 2026-12-07** (`docs/helmholtz/gates/H5.md` §4; review
  `docs/reviews/2026-12-06-H5.md`, M28–M31, A18, B24; PR #309, its question 2, signed off by the user, "Accept
  all C1–C5 (Recommended)"; H5 kept open for CH5.4 and CH5.5): Section 5.6 (C1: decay helps the pruning, not
  the truncation; the exception at Im kD ≈ 6–7 and the NaN with pruning off; M31's 10× at Im kD = 1); Section 8,
  R8 (C2: the mitigation as built); Section 3.5, "Calibrated" (C3: the need 1× at Im kD = 1 and 10× at 3; its
  closed-form cause; the ramp's window of misses, CH5.4's; the verified range; the over-solve on random charges
  and `CH2_3D2` the opt-out); Section 3.6, "The bound", and Section 9, item 2 (C4: ≤ 2E on S6's placements, up
  to about 2.3 E at the farthest corners); Section 9.1 (C5: the two box measures named, a gate reads the one it
  names, real k's W2 at 86.5 ε in the measure as defined).
- **Amended at CH5.4b2, 2026-12-08** (`tetraleaf-validate/results/helmholtz-ch5-4b2.md` §12; PR #312, its
  questions 1–3, signed off by the user, "Q1-3 as recommended"): Section 3.5, "Calibrated" (the default's
  complex-k term with the field's norm in S, `CH5_4B_COMPLEX`; the evidence on three machine classes, the cost and
  the verified range, W1 at 30 + 1000i left to CH5.5); Section 3.6, "The rule" (on complex k a class is tested at
  θ ε_l, `DiagonalTolerance::Level`); Section 5.6 (the window's misses mended; the NaN reachable under the
  defaults, CH5.5's). Question 1 (the default) is the code of PR #312; question 3 (the verified range) is in
  Section 3.5.
- **Amended at CH5.5, 2026-12-08** (`tetraleaf-validate/results/helmholtz-ch5-5.md` §8; PR #313, its questions 1–2,
  signed off by the user, "Q1-2 as recommended"): Section 3.6, "Complex k" (the bound and the transfer function
  under strong damping, Im(k)|t| ≥ 600; such classes on RCR under S6's factor, none refused; the H5 gate's G1);
  Section 3.5, "Calibrated" (the verified range includes W1 at 30 + 1000i); Section 5.6 (the NaN mended). Question 2
  ("sent to RCR", and CH5.4b2's Also by the M6 run) is in the roadmap's CH5.5 line.
- **Amended at the H5 gate's second run, 2026-12-08** (`docs/helmholtz/gates/H5.md` §0.5; review
  `docs/reviews/2026-12-08-H5.md`; questions 1–3, signed off by the user: "Close H5 (Recommended)", "Accept all
  (Recommended)"): Section 3.5, "Calibrated" (C6: the complex-k paragraph rewritten to the default as it stands, its
  history being CH5.1b's ramp `CH5_1B_COMPLEX`, the first run's window of misses at Im kD ≈ 6–7 with about half of it
  the form's, CH5.4b2's term with the form at ε_l, CH5.5's range; the verified range with the gate's runs; the waves'
  10⁻⁸ floor not binding, M32; the windows as run, M34); Section 5.6 (C6: the same, the tightening up to
  min(e^{Im kD}, |k|D/2), 250 at kD = 500); Section 9.1 (C7: the third measure, B27). The triage (question 3) and
  CHA.15 (question 4) are in the roadmap.
- **Amended at CH8.0d, 2026-12-10** (`tetraleaf-validate/results/helmholtz-ch8-0d.md` §4; PR #326, its questions
  1–3, signed off by the user, "Q1-3 as recommended"): Section 6.4 (the tables one copy per node by default where
  a node holds more than one rank, `NodeTables::Auto`, the node budget then undivided; per rank at one rank per
  node). The budgets kept (question 2) and locust's backing of the windows in `/dev/shm` (question 3) are in the
  roadmap's CH8.0d line and `tools/gh200/env.sh`.
- **Amended at CH8.1a, 2026-12-12** (`tetraleaf-validate/results/helmholtz-ch8-1a.md` §4, §6; PR #333, its questions
  1–3, signed off by the user, "Q1-3 as recommended"): Section 6.6 (the replicated top measured and its byte cap, 1 GiB
  of all-gather buffers per node, Laplace's box cap unchanged; the high-frequency levels exchange multipoles, the open
  question closed). The local store without the ghosts' locals (question 2) is the roadmap's CH8.1d.
- **Amended at the plan of 2026-12-12** (the roadmap's "The plan to H9.G": three lanes to close HR, H0, H7, H8 and H9
  by 2026-12-18; signed off by the user, "The proposal looks good. All decisions as recommended, apart from the M6 timed run. All timed runs should be outside the M6"): Section 6.5 (the Helmholtz device path f64 only at H7's close, f32 and
  Metal refused at build, the roadmap's CH7.7); Section 10 (CH0.5 a bounded measurement, CH7.4 without CH0.5, CHR.3
  closed unrun into CH4.6b, CH7.6 as the locust part of CH9.1's campaign); Section 12 (D3; D7; D9 without the M6's
  timings; D10 signed off, the transform as a GEMM).
- **Amended at CH0.8b, 2026-12-12** (`spikes/census/SPIKE_REPORT.md` Part 2, §2.2 and §2.11; PR #339, its questions
  1–3, signed off by the user, "Q1-3 as recommended"): Section 7 (the initial model's tables replaced by the census's
  final pass under the defaults: the per-level table of W1 at kD = 500, the kD = 1000 line, the under-resolved volume
  in place of the full cube, "What follows"; the title's "(initial)" dropped; the H6 paragraph's sentence on CH6.2a's
  forced setting); Sections 6.7 and 10 (CH0.5's range N_φ = 64 to 1024, from 256 to 2048, question 2). CH0.5's
  roadmap line carries the same range, and CH8.5 off the list (question 3) is in the roadmap.
- **Amended at CH8.2, 2026-12-13** (`tetraleaf-validate/results/helmholtz-ch8-2.md` §6; PR #347, its question 1,
  signed off by the user, "Adopt 4 GiB (Recommended)"): Section 6.6 (the replicated top's byte cap 4 GiB of all-gather
  buffers per node, each rank's 4 GiB over the ranks per node; Laplace's box cap unchanged). The cut kept off (question
  2, "Keep off (Recommended)") and CH8.6 before H8.G (question 3, "Before H8.G") are in the roadmap.
- **Amended at CH8.6b, 2026-12-14** (`tetraleaf-validate/results/helmholtz-ch8-6.md` §1; PR #352; the reading signed off
  by the user at CH8.6's plan, 2026-12-13, "As in the plan (Recommended)", with the approach "One rank per box
  (Recommended)"): Section 6.6 (the shared ancestors' locals formed on one sharer each and copied, the Helmholtz default).
- **Amended at the HR, H0 and H8 gate, 2026-12-14** (`docs/helmholtz/gates/H8.md` §4; review
  `docs/reviews/2026-12-14-H8.md`, M35, M36, A28, A29; the user, 2026-12-14: "Apply C1–C4 (Recommended)"): Section 7's
  "Where the time goes" rewritten to the census, its H3 paragraph and its tables of the formula's p marked as the initial
  model, and Section 6.6's top table given the census's and the measured figures (C1); Section 6.6's share of the shared
  ancestors' rows corrected (C2); Section 11's diagonal translations given the census's M2M and L2L share (C3); Section
  6.6's multipole exchange buffers stated as outside the cap, CH8.8 (C4).
- **Amended at CH7.1c, 2026-12-15** (`docs/helmholtz/tasks/CH7.1c.md`; PR #371, question 1; the user, 2026-12-15:
  "Q1 as recommended"): Section 6.5's "Split planes, real kernels" names the device's form of the matrix M2L levels
  (Laplace's grouped GEMM on the split planes' columns, the four real products as entries, −A_i stored: 1.5 times
  Batched's table bytes for two planes; p > 20 and Classes on the host).
- **Amended at CH8.8, 2026-12-15** (`tetraleaf-validate/results/helmholtz-ch8-8.md`; PR #377; the user, 2026-12-15:
  "A: one level at a time (Recommended)" at the plan, "Adopt Shared (Recommended)" on the runs): Section 6.6's multipole
  exchange buffers held one level's at a time in the Helmholtz FMM, with the measured bound.
- **Amended at CH8.9, 2026-12-15** (`tetraleaf-validate/results/helmholtz-ch8-9.md`; PR #379; the reading signed off by
  the user at the plan, 2026-12-15, "As proposed (Recommended)", which adopts 1 GiB when its three parts pass, as they
  did): Section 6.6 (the replicated top's byte cap 1 GiB of all-gather buffers per node again, under the shared
  exchange buffers of CH8.8).
- **Amended at CH7.5e, 2026-12-16** (`tetraleaf-validate/results/helmholtz-ch7-5e.md`; PR #381, questions 1 and 2; the
  user, 2026-12-16: "Adopt (Recommended)", "Amend inline (Recommended)"): Section 10's CH7.5a–c row, the device `Auto`
  on CUDA takes merge and shift at f64 p = 6–20 and f32 p = 6–10.
- **Amended at the H7 gate, 2026-12-16** (`docs/helmholtz/gates/H7.md` §4, review `docs/reviews/2026-12-16-H7.md`; the
  user, 2026-12-16: "Apply C1–C3 (Recommended)"): Section 6.5 "Transforms" (C1, review M38: the device on the host's φ
  grid, signatures to rounding, the locals of a diagonal level within a fraction of E) and a new bullet "Residency" (C2,
  review A30 and C20: the per-call regions, CH7.6's transfers, CH7.8); Section 10's CH7.2 row (C3, the gate's G6: the
  cost per pair to the roadmap's CH7.9).
- **Amended at the H9 gate, 2026-12-17** (`docs/helmholtz/gates/H9.md` §4, the gate's G9 and G11; the user,
  2026-12-17: "1-4 as recommended"): Section 9.2's per-phase H6 row (C1: 10⁻⁸ per evaluation in CH9.1, per level at
  10⁻⁷ and 10⁻⁸ the roadmap's CH9.1d) and a new H9 row; Section 10's phase H9 with rows CH9.0 and CH9.1, and its opening
  paragraph's state at H9's close (C2, C3); Section 12's D5 row (done at CH9.0, C2).
- **Amended at CH4.7a, 2026-12-17** (`docs/helmholtz/tasks/CH4.7a.md`; the user, 2026-12-17, at CH4.7a's plan: "Add a
  CH4.7 row (Recommended)", "n = 1, settable (Recommended)", "a, b1, b2 on; c off (Recommended)"): Section 10's new CH4.7
  row (the roadmap's task since CH4.5, without a row until then; the H9 gate's G11 rule).
- **Amended at CHA.9, 2026-12-18, group I** (`docs/helmholtz/tasks/group-i.md`; reviews 2026-11-24 M17, second item,
  and 2026-12-06 M31), the standing rule of 2026-12-17 (every question takes the recommended option, recorded in the
  PR): Section 3.6's table, its column "p_l, calibrated" set to Section 3.5's 129, 71, 41 and 26 (CH4.8b's rule; it
  held 131, 72, 41 and 25, CH3.3's on levels 2 and 3).
- **Amended at CH7.7, 2026-12-18** (`docs/helmholtz/tasks/CH7.7.md`, `tetraleaf-validate/results/helmholtz-ch7-7.md`),
  the standing rule of 2026-12-17 (every question takes the recommended option, recorded in the PR): Sections 1.3,
  3.6 ("f32"), 6.5 ("Precision"), 8 (R7, R9) and 12 (D3 read again): f32 at ε ≥ 10⁻⁴ on the host and the device (CUDA,
  Metal), refused below; RCR's f32 range checked before the build; CONVENTIONS §3.15 "Range (f32)", version 6.

- **Amended at CH2.3h and CH2.3g (group D), 2026-12-18** (`tetraleaf-validate/results/helmholtz-group-d.md`, record
  `docs/helmholtz/tasks/group-d.md`; taken as recommended under the standing rule, the user, 2026-12-17: "whenever the agents
  have questions about the implementation the recommended option should be chosen"): Section 3.5, "Calibrated" (complex k's
  term without CH5.1b's ramp; no term without gradients) and the Yukawa term's paragraph (the plateau without gradients);
  Section 5.5, "Pruning" (the second clause by the points' spacing).

- **Amended at CH2.3e (group E), 2026-12-18** (`tetraleaf-validate/results/helmholtz-group-e.md`, record
  `docs/helmholtz/tasks/group-e.md`; taken as recommended under the standing rule, the user, 2026-12-17: "whenever the agents
  have questions about the implementation the recommended option should be chosen"): Section 5.5, "Pruning" (the pruned
  levels moved by no exchange, with the measured share and time).

- **Amended at CH4.0m, 2026-12-19** (`tetraleaf-validate/results/helmholtz-ch4-0m.md`, record `docs/helmholtz/tasks/CH4.0m.md`;
  taken as recommended under the standing rule, the user, 2026-12-17: "whenever the agents have questions about the
  implementation the recommended option should be chosen"): Section 5.3 (Auto's Batched term: a level of one block runs
  Rotation; its measured gain at 1 × 40 and 40 × 1, its cost at one thread).

- **Amended at CH2.3i, 2026-12-19** (`tetraleaf-validate/results/helmholtz-ch2-3i.md`, record `docs/helmholtz/tasks/CH2.3i.md`;
  taken as recommended under the standing rule of 2026-12-17, no question to the user): Section 3.5, "Truncation": Yukawa's
  term multiplied by (3.3 / n̄)^{2.5} on trees whose mean points per occupied leaf n̄ lies below 3.3, and the 10⁻⁸ limit of
  the exponential M2L on W1 at 2 points per leaf, κD = 1000.
- **Amended at CH2.3k, 2026-12-19** (`tetraleaf-validate/results/helmholtz-ch2-3k.md`, record `docs/helmholtz/tasks/CH2.3k.md`;
  taken as recommended under the standing rule of 2026-12-17, no question to the user): Section 3.5, "Truncation": CH2.3i's
  factor only on trees whose occupied boxes grow by less than 6 per level (from level 3, at 4 points per box), and complex k's
  10⁻⁸ limit on W1 at 2 points per leaf, kD = 30 + 1000i.
- **Amended at CH2.3j, 2026-12-19** (`tetraleaf-validate/results/helmholtz-ch2-3j.md`, record `docs/helmholtz/tasks/CH2.3j.md`;
  taken as recommended under the standing rule of 2026-12-17, no question to the user): Section 3.5, "Truncation": Yukawa's 10⁻⁸
  limit mended, complex k's kept (CH6.1j); Section 6, the exponential M2L's "As built": on Yukawa at ε < 2·10⁻⁸ no waves on a
  level whose ε_l lies below ε / 1500.

## Appendix B. The stability check behind Section 3.6

The numbers of Section 3.6 come from an axisymmetric model of the diagonal M2L as Section
5.4 specifies it: signatures of bandwidth P − 1 with P from Section 3.5, transfer functions
of bandwidth 2P − 2 whose terms are computed in extended precision and rounded to f64,
Gauss–Legendre quadrature with 2P − 1 nodes in cos θ (exact for the product), one-box
separation with the nearest offset at |t| = 2w and a = (√3/2) w. Sources and targets sit
on the translation axis at radius a, on the far sides of their boxes, so that the
truncation is benign and the remaining error is the rounding of the transfer function. The
result is compared against the exact kernel.

The estimate E(l, c) of Section 3.6 was fitted to those runs: it matches them within about
3× (at kD = 500 and ε = 10⁻⁶ it over-predicts levels 2 and 4 by 2.3× and 1.7× and
under-predicts levels 3 and 5 by 1.2× and 1.4×). The tables of Section 3.6 apply it with C_T = 2 and θ = 1. The
shares of V pairs on RCR for W1 come from occupied boxes and V lists counted on a sphere
sampled at six million points; the full-cube shares are the class sizes among the 189
offsets of an interior box.

The model is one-dimensional: it uses the worst direction (ŝ along t̂, where P_l = 1) but
not the 34 classes, not points that fill a box, not multipoles from real sources, and not
f32 or complex k. Spike S6 replaces it with all of these. The seed script of Appendix B.1
reproduces the direct test, the switch comparison and the calibrated-P numbers of
Section 3.6.

### B.1 Seed script for spike S6

Save as `spikes/s6-diagonal-stability/seed.py` and run with `python3 seed.py` (numpy, scipy
and mpmath; about a minute). It is a starting point for S6, not part of any crate, and is
never run in CI.

```python
#!/usr/bin/env python3
"""Seed for spike S6 (helmholtz-fmm-proposal.md, Section 3.6 and Appendix B.1).

Axisymmetric check of the diagonal M2L as the proposal specifies it: signatures of
bandwidth P - 1, transfer functions of bandwidth 2P - 2, Gauss-Legendre quadrature with
2P - 1 nodes in cos(theta), one-box separation (nearest offset |t| = 2w), a = (sqrt 3 / 2) w.
Sources and targets sit on the translation axis at radius a on the far sides, so the
truncation error is benign and what remains is the rounding of the transfer function.

This is a 1-D model of a 3-D question. S6 replaces it with the full chain on the 34 offset
classes, realistic point placements, f32 as well as f64, and complex k.

Requires numpy, scipy, mpmath. Runs in about a minute.
"""
import math

import mpmath as mp
import numpy as np
from scipy.special import eval_legendre, spherical_jn

mp.mp.dps = 40
U_F64 = 1.1e-16


def truncation(ka, eps, delta=2.0):
    """Gumerov-Duraiswami (2009, eq. 18): returns (P, p_hi); P counts degrees 0..P-1."""
    p_hi = ka + (1.5 * math.log(1 / eps)) ** (2 / 3) * ka ** (1 / 3)
    p_lo = 1 - math.log(eps * (1 - 1 / delta) ** 1.5) / math.log(delta)
    return (p_lo**4 + p_hi**4) ** 0.25, p_hi


def hankel(l, x):
    """Spherical Hankel function of the first kind, in extended precision."""
    f = mp.sqrt(mp.pi / (2 * x))
    return f * (mp.besselj(l + 0.5, x) + 1j * mp.bessely(l + 0.5, x))


def diagonal_error(kw, eps, t_in_w=2.0):
    """Relative error of the f64 diagonal M2L against the exact kernel (units k = 1)."""
    a = math.sqrt(3) / 2 * kw
    P = math.ceil(truncation(a, eps)[0])
    L = 2 * P - 2
    kt = t_in_w * kw
    mu, wq = np.polynomial.legendre.leggauss(2 * P - 1)
    # transfer function: terms computed in extended precision, rounded to f64, summed in f64
    h = np.array([complex(hankel(l, kt)) for l in range(L + 1)])
    Pl = np.array([eval_legendre(l, mu) for l in range(L + 1)])
    T = ((2 * np.arange(L + 1) + 1) * (1j) ** np.arange(L + 1) * h) @ Pl
    n = np.arange(P)

    def plane_wave(z):  # e^{i mu z} band-limited to degree P - 1
        return ((2 * n + 1) * (1j) ** n * spherical_jn(n, abs(z)) * np.sign(z) ** n) @ Pl[:P]

    u = (1j / (16 * math.pi**2)) * 2 * math.pi * np.sum(wq * T * plane_wave(a) * plane_wave(a))
    r = kt + 2 * a
    exact = np.exp(1j * r) / (4 * math.pi * r)
    return P, abs(u - exact) / abs(exact)


def bound(ka, eps, t_in_w=2.0, P=None, u=U_F64, c_t=2.0):
    """E(l, c) of Section 3.6: C_T * k|t| * u * max_j (2j + 1) |h_j(k|t|)|, j <= 2P - 2."""
    P = P or math.ceil(truncation(ka, eps)[0])
    L = 2 * P - 2
    kt = t_in_w * 2 * ka / math.sqrt(3)
    log_max = max(math.log(2 * j + 1) + float(mp.log(abs(hankel(j, kt))))
                  for j in range(max(0, L - 40), L + 1))
    return c_t * kt * u * math.exp(log_max)


def draft06_switch(eps):
    """k a at which P - p_hi <= 2 (the level switch of draft 0.6)."""
    lo, hi = 0.01, 500.0
    for _ in range(100):
        mid = (lo + hi) / 2
        P, p_hi = truncation(mid, eps)
        lo, hi = (lo, mid) if P - p_hi <= 2 else (mid, hi)
    return hi


def stable_from(eps, eps_formula=None, t_in_w=2.0):
    """Smallest k a from which the bound at offset |t| meets eps."""
    eps_formula = eps_formula or eps
    lo, hi = 1.0, 3000.0
    for _ in range(40):
        mid = math.sqrt(lo * hi)
        P = math.ceil(truncation(mid, eps_formula)[0])
        lo, hi = (lo, mid) if bound(mid, eps, t_in_w, P) <= eps else (mid, hi)
    return hi


def wavelengths(ka):
    return 2 * ka / math.sqrt(3) / (2 * math.pi)


if __name__ == "__main__":
    print("Direct test, kD = 500, eps = 1e-6 (relative error at |t| = 2w and 3w)")
    for level in range(2, 6):
        kw = 500 / 2**level
        P, e2 = diagonal_error(kw, 1e-6, 2.0)
        _, e3 = diagonal_error(kw, 1e-6, 3.0)
        print(f"  level {level}: box {kw / (2 * math.pi):5.1f} lambda, P = {P:3d}: "
              f"{e2:.1e} at 2w, {e3:.1e} at 3w, bound {bound(math.sqrt(3) / 2 * kw, 1e-6):.1e}")
    print("\nSwitch of draft 0.6 against the bound (nearest class)")
    for eps in (1e-4, 1e-6, 1e-8):
        s = draft06_switch(eps)
        print(f"  eps {eps:.0e}: switch {wavelengths(s):4.1f} lambda, bound there "
              f"{bound(s, eps):.1e}, stable from {wavelengths(stable_from(eps)):5.1f} lambda")
    print("\nCalibrated P (formula at a looser eps)")
    for eps, eps_f in ((1e-6, 1e-4), (1e-8, 1e-6)):
        print(f"  eps {eps:.0e} with the {eps_f:.0e} formula: stable from "
              f"{wavelengths(stable_from(eps, eps_f)):5.1f} lambda")
```
