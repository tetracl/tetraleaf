//! The φ step of the diagonal form's conversions (Helmholtz CH4.6a1; proposal §6.7, D7).
//!
//! S → F and F → R are a Legendre step in θ and a φ step along each ring
//! (`tetraleaf_tables::helmholtz::diagonal`). The product (`Conversions::{s2f, f2r}`) does both
//! as products over a block of boxes; it is the default, always built, and the reference. With
//! the optional feature `rustfft` or `fftw` the φ step can be an FFT instead
//! ([`HelmholtzPhiStep::RustFft`], [`HelmholtzPhiStep::Fftw`]): `Conversions::s2f_modes` stops S → F after the Legendre step
//! with each ring's Fourier modes laid out as the input of an inverse DFT of length N_φ, written
//! into the box's own signature, which the level's plan transforms in place; F → R transforms an
//! accumulator in place with the forward plan and `Conversions::f2r_modes` takes it from there.
//! The two paths agree to rounding, not bit for bit.
//!
//! # The back ends
//!
//! An FFT back end is a [`PhiTransform`], the trait internal to this crate that proposal §6.7
//! asks for (RLST provides none): an unnormalised inverse and forward DFT of length N_φ run in
//! place over the 2p + 1 rings of one box with a thread's scratch. rustfft is one back end (D7,
//! signed off at CH0.9; feature `rustfft`), FFTW through RLST 0.12 the other (Helmholtz CH4.6b;
//! feature `fftw`, which links the GPL-licensed FFTW: the warning below).
//!
//! # FFTW
//!
//! > **Warning: FFTW is licensed under the GNU General Public License (version 2 or later).**
//! > The optional `fftw` feature links FFTW and the GPL-licensed fftw-sys bindings through RLST.
//! > tetraleaf itself is licensed MIT OR Apache-2.0, but a program built with this feature links
//! > a GPL-licensed library, and distributing such a program is subject to the terms of the GPL
//! > unless you hold a non-free FFTW licence from MIT's Technology Licensing Office. Cargo
//! > enables a feature for the whole build when any crate in the dependency graph requests it,
//! > so check your graph (for example with `cargo tree -e features`). The feature is off by
//! > default; without it the library uses its own transforms. This note is not legal advice;
//! > check the licences that apply to your use.
//!
//! The feature is `fftw = ["rlst/fftw_system"]`: the system's FFTW, 3.3.4 or later in both
//! precisions, found by pkg-config (proposal §6.7, "Host back ends" item 2). Per level and
//! direction one in-place c2c plan of N_φ points over the box's 2p + 1 rings (FFTW's howmany),
//! made by `rlst::fftw::Planner::new()` (`Rigor::Estimate`, single-threaded, alignment class 0,
//! no wisdom of tetraleaf's own), held by the operator and never stored in the table cache. A
//! box is copied into the 64-byte-aligned window of the thread's scratch, transformed there and
//! copied back, so the plan only ever sees class-0 buffers of one box, whatever the alignment of
//! the signature buffer (the copy is 16 N_φ (2p + 1) bytes each way in f64, against the
//! transform's ~5 N_φ log₂ N_φ (2p + 1) flops).
//!
//! # Determinism
//!
//! One plan per (level, N_φ, direction), made once at the operator's build by a fresh planner,
//! executed box by box on the box's own samples by whichever worker holds the box: the plan never
//! sees the batch, so a box's bits do not depend on its position, the batch size or the thread
//! (spike S9 measured this on the M6, locust and Kathleen for both back ends,
//! `spikes/fft-plans/SPIKE_REPORT.md` §3, and the unit test
//! `a_box_has_the_same_bits_in_every_batch_and_thread` in `operator_diagonal.rs` checks it).
//! rustfft's planner chooses its algorithms by the
//! length and the CPU features it detects (AVX with FMA, or SSE4.1, on x86_64; NEON on aarch64),
//! so two ranks of one build on CPUs of different features may get different bits. The builder
//! therefore agrees each level's [`fingerprint`] (rustfft's version, the architecture, the
//! dispatched features, N_φ and the precision) over the ranks, and where they differ every rank
//! runs that level's product (`HelmholtzFmmBuilder::build`; constraints 2 and 9).
//!
//! FFTW's plans give the same bits on two ranks when they are the same plan (RLST's rule: the same
//! layout, alignment classes, options and threads, the same FFTW build on a CPU of the same SIMD
//! support, the same wisdom in the process; an embedding application's `Measure` plans or wisdom
//! imports can change tetraleaf's `Estimate` plans on its ranks alone). The level's fingerprint
//! therefore holds both plans' `Plan::fingerprint` (a hash of FFTW's own description of the
//! algorithm it chose) beside FFTW's version, the architecture, N_φ, the rings and the
//! precision, and is agreed in the same way.

use tetraleaf_math::Complex;
use tetraleaf_simd::SimdScalar;

/// The φ step of the diagonal form's S → F and F → R (Helmholtz CH4.6a1; proposal §6.7, D7;
/// `HelmholtzOperator::with_phi_step`, `HelmholtzFmmBuilder::phi_step`). Non-exhaustive: a
/// variant exists only with its feature, and features unify across a build.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum HelmholtzPhiStep {
    /// The transform written as a product (`Conversions::{s2f, f2r}`): the default and the
    /// reference, always built.
    #[default]
    Product,
    /// rustfft's FFT, per box and ring (feature `rustfft`; off by default): the product to
    /// rounding, faster on the timed machines' high-frequency levels (S9). Where the ranks'
    /// rustfft builds differ (the build's agreement), a level runs the product.
    #[cfg(feature = "rustfft")]
    #[cfg_attr(docsrs, doc(cfg(feature = "rustfft")))]
    RustFft,
    /// FFTW's FFT through RLST, per box (feature `fftw`; off by default): the product to rounding.
    /// Where the ranks' plans differ (the build's agreement of their fingerprints), a level runs
    /// the product.
    ///
    /// **Warning: FFTW is licensed under the GNU General Public License (version 2 or later).**
    /// The optional `fftw` feature links FFTW and the GPL-licensed fftw-sys bindings through RLST;
    /// distributing a program built with it is subject to the terms of the GPL unless you hold a
    /// non-free FFTW licence from MIT's Technology Licensing Office (the crate documentation,
    /// "Features", has the full note; it is not legal advice).
    #[cfg(feature = "fftw")]
    #[cfg_attr(docsrs, doc(cfg(feature = "fftw")))]
    Fftw,
}

/// One level's φ step by FFT: an unnormalised inverse DFT (synthesis, e^{+2πi mJ/N}) and forward
/// DFT (analysis, e^{−2πi mJ/N}) of the level's length N_φ, each run in place over the rings of
/// one box (its 2p + 1 rings, `rings × N_φ` values, as the plans were made for) with a thread's
/// scratch of [`scratch_len`](Self::scratch_len).
pub(super) trait PhiTransform<T>: Send + Sync {
    /// The inverse DFT of every ring of one box's `rings`, in place.
    fn synthesis(&self, rings: &mut [Complex<T>], scratch: &mut [Complex<T>]);
    /// The forward DFT of every ring of one box's `rings`, in place.
    fn analysis(&self, rings: &mut [Complex<T>], scratch: &mut [Complex<T>]);
    /// The scratch either direction needs.
    fn scratch_len(&self) -> usize;
    /// What the back end's planner chose, as a hash (FFTW's plans' fingerprints), or 0 where the
    /// back end's [`fingerprint`] text already determines its plans (rustfft).
    fn plan_fingerprint(&self) -> u64;
}

/// The level's φ step by FFT under `step` at length N_φ = `azimuths` over `rings` rings per box
/// (2p + 1): `None` for the product, and for FFTW where its planner refuses the plans on this
/// rank (its fingerprint then 0, so the build's agreement puts the level on the product on every
/// rank rather than one rank panicking before a collective).
pub(super) fn transform<T: SimdScalar>(
    step: HelmholtzPhiStep,
    azimuths: usize,
    rings: usize,
) -> Option<Box<dyn PhiTransform<T>>> {
    match step {
        HelmholtzPhiStep::Product => {
            let _ = (azimuths, rings);
            None
        }
        #[cfg(feature = "rustfft")]
        HelmholtzPhiStep::RustFft => Some(rust::plans::<T>(azimuths)),
        #[cfg(feature = "fftw")]
        HelmholtzPhiStep::Fftw => fftw::plans::<T>(azimuths, rings),
    }
}

/// The FFTW the feature `fftw` links, as it names itself (`rlst::fftw::version()`, e.g.
/// `fftw-3.3.10-sse2-avx`; a suffix names the SIMD codelets it was built with), for the record
/// of a run (proposal §6.7: results record which back end ran). Feature `fftw`; see the GPL
/// warning in the crate documentation.
#[cfg(feature = "fftw")]
#[cfg_attr(docsrs, doc(cfg(feature = "fftw")))]
pub fn fftw_version() -> &'static str {
    rlst::fftw::version()
}

/// The version of rustfft the feature builds, the workspace's exact pin (`Cargo.toml`; a unit
/// test holds the two together).
pub const RUSTFFT_VERSION: &str = "6.4.1";

/// The CPU features rustfft 6.4 dispatches on, detected at run time: on x86_64 `avx` and `fma`
/// (its AVX algorithms need both) and `sse4.1`, on aarch64 `neon`; none elsewhere.
pub fn rustfft_cpu_features() -> Vec<&'static str> {
    #[allow(unused_mut)]
    let mut found = Vec::new();
    #[cfg(target_arch = "x86_64")]
    {
        if std::arch::is_x86_feature_detected!("sse4.1") {
            found.push("sse4.1");
        }
        if std::arch::is_x86_feature_detected!("avx") {
            found.push("avx");
        }
        if std::arch::is_x86_feature_detected!("fma") {
            found.push("fma");
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        if std::arch::is_aarch64_feature_detected!("neon") {
            found.push("neon");
        }
    }
    found
}

/// A level's fingerprint under `step` (0 for the product): FNV-1a of the back end's name, its
/// version, the architecture, N_φ = `azimuths` and the precision's `value_bytes`, with rustfft
/// the CPU features it dispatches on, with FFTW the rings per box and `plans`' fingerprint (what
/// FFTW's planner chose), xor `salt` (a test hook; 0 in every real build). Two ranks with equal
/// fingerprints make the same plans, so a box's bits agree across them.
pub(super) fn fingerprint(
    step: HelmholtzPhiStep,
    azimuths: usize,
    value_bytes: usize,
    plans: u64,
    rings: usize,
    salt: u64,
) -> u64 {
    match step {
        HelmholtzPhiStep::Product => {
            let _ = (azimuths, value_bytes, plans, rings, salt);
            0
        }
        #[cfg(feature = "fftw")]
        HelmholtzPhiStep::Fftw => {
            let text = format!(
                "fftw {} {} {azimuths} {rings} {value_bytes} {plans:016x};",
                fftw_version(),
                std::env::consts::ARCH,
            );
            (fnv1a(text.as_bytes()) ^ salt).max(1)
        }
        #[cfg(feature = "rustfft")]
        HelmholtzPhiStep::RustFft => {
            let mut text = format!(
                "rustfft {RUSTFFT_VERSION} {} {} {azimuths} {}",
                std::env::consts::ARCH,
                rustfft_cpu_features().join(","),
                value_bytes
            );
            text.push(';');
            (fnv1a(text.as_bytes()) ^ salt).max(1)
        }
    }
}

/// FNV-1a, 64 bits.
#[cfg_attr(not(any(feature = "rustfft", feature = "fftw")), allow(dead_code))]
fn fnv1a(bytes: &[u8]) -> u64 {
    bytes.iter().fold(0xcbf2_9ce4_8422_2325, |h, &b| {
        (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3)
    })
}

#[cfg(feature = "rustfft")]
mod rust {
    //! rustfft's plans, one per direction of a level's N_φ.

    use super::PhiTransform;
    use rustfft::{Fft, FftNum, FftPlanner};
    use std::any::{Any, TypeId};
    use std::sync::Arc;
    use tetraleaf_math::Complex;
    use tetraleaf_simd::SimdScalar;

    /// The two plans of one length, from a fresh planner.
    struct Plans<F: FftNum> {
        synthesis: Arc<dyn Fft<F>>,
        analysis: Arc<dyn Fft<F>>,
    }

    impl<F: FftNum> Plans<F> {
        fn new(n: usize) -> Self {
            let mut planner = FftPlanner::<F>::new();
            Self {
                synthesis: planner.plan_fft_inverse(n),
                analysis: planner.plan_fft_forward(n),
            }
        }
    }

    impl<F: FftNum> PhiTransform<F> for Plans<F> {
        fn synthesis(&self, rings: &mut [Complex<F>], scratch: &mut [Complex<F>]) {
            let need = self.synthesis.get_inplace_scratch_len();
            self.synthesis
                .process_with_scratch(rings, &mut scratch[..need]);
        }

        fn analysis(&self, rings: &mut [Complex<F>], scratch: &mut [Complex<F>]) {
            let need = self.analysis.get_inplace_scratch_len();
            self.analysis
                .process_with_scratch(rings, &mut scratch[..need]);
        }

        fn scratch_len(&self) -> usize {
            self.synthesis
                .get_inplace_scratch_len()
                .max(self.analysis.get_inplace_scratch_len())
        }

        fn plan_fingerprint(&self) -> u64 {
            0
        }
    }

    /// The plans of length `n` for `T`, f32 or f64 (`SimdScalar` is sealed to the two): made for
    /// the concrete type and handed back through `Any`, so no bound beyond `SimdScalar` is needed.
    pub(super) fn plans<T: SimdScalar>(n: usize) -> Box<dyn PhiTransform<T>> {
        let any: Box<dyn Any> = if TypeId::of::<T>() == TypeId::of::<f64>() {
            Box::new(Box::new(Plans::<f64>::new(n)) as Box<dyn PhiTransform<f64>>)
        } else if TypeId::of::<T>() == TypeId::of::<f32>() {
            Box::new(Box::new(Plans::<f32>::new(n)) as Box<dyn PhiTransform<f32>>)
        } else {
            unreachable!("SimdScalar is f32 or f64")
        };
        *any.downcast::<Box<dyn PhiTransform<T>>>()
            .expect("the plans' type is T's")
    }
}

#[cfg(feature = "fftw")]
mod fftw {
    //! FFTW's plans through RLST 0.12, one per direction of a level's (N_φ, rings), executed on
    //! the 64-byte-aligned window of the thread's scratch (the `phi` module docs, "FFTW").

    use super::PhiTransform;
    use rlst::fftw::{
        AlignmentClass, C2c, Dim, Direction, FftwReal, InPlace, Layout, PLAN_ALIGNMENT, Placement,
        Plan, Planner,
    };
    use std::any::{Any, TypeId};
    use tetraleaf_math::Complex;
    use tetraleaf_simd::SimdScalar;

    /// The two in-place plans of one box's rings: synthesis FFTW's backward transform (e^{+}),
    /// analysis its forward one (e^{−}), both unnormalised, as rustfft's.
    struct Plans<F: FftwReal> {
        synthesis: Plan<F, C2c, InPlace>,
        analysis: Plan<F, C2c, InPlace>,
        /// The values of one box, `rings × N_φ`.
        samples: usize,
    }

    impl<F: FftwReal> Plans<F> {
        /// The plans, or `None` where FFTW or RLST refuses them on this rank (an FFTW older than
        /// RLST's minimum at run time, a failed plan): never a panic before the build's
        /// agreement, which then puts the level on the product on every rank.
        fn new(n: usize, rings: usize) -> Option<Self> {
            let (n, howmany) = (isize::try_from(n).ok()?, isize::try_from(rings).ok()?);
            let layout = Layout::new(
                &[Dim { n, is: 1, os: 1 }],
                &[Dim {
                    n: howmany,
                    is: n,
                    os: n,
                }],
                Placement::InPlace,
            )
            .ok()?;
            // `Rigor::Estimate` (the planner's default), alignment class 0, one thread.
            let planner = Planner::<F>::new();
            Some(Self {
                synthesis: planner.c2c_inplace(&layout, Direction::Backward).ok()?,
                analysis: planner.c2c_inplace(&layout, Direction::Forward).ok()?,
                samples: n.checked_mul(howmany)?.unsigned_abs(),
            })
        }

        /// The class-0 window of `scratch` of one box's length.
        fn window<'a>(&self, scratch: &'a mut [Complex<F>]) -> &'a mut [Complex<F>] {
            let first = (0..PLAN_ALIGNMENT / size_of::<Complex<F>>())
                .find(|&i| {
                    i < scratch.len()
                        && AlignmentClass::of_ptr(scratch[i..].as_ptr())
                            == AlignmentClass::default()
                })
                .expect(
                    "the φ step's scratch has no 64-byte-aligned element: its allocation is not \
                     16-byte aligned (the system allocators of macOS, glibc and Windows align \
                     every allocation of 16 bytes or more to 16; a custom global allocator may \
                     not)",
                );
            &mut scratch[first..first + self.samples]
        }

        /// `plan` on a copy of `rings` in the aligned window of `scratch`, copied back.
        fn run(
            &self,
            plan: &Plan<F, C2c, InPlace>,
            rings: &mut [Complex<F>],
            scratch: &mut [Complex<F>],
        ) {
            debug_assert_eq!(rings.len(), self.samples, "one box's rings");
            let window = self.window(scratch);
            window.copy_from_slice(rings);
            plan.execute(window)
                .expect("an aligned box fits the plan's layout");
            rings.copy_from_slice(window);
        }
    }

    impl<F: FftwReal> PhiTransform<F> for Plans<F> {
        fn synthesis(&self, rings: &mut [Complex<F>], scratch: &mut [Complex<F>]) {
            self.run(&self.synthesis, rings, scratch);
        }

        fn analysis(&self, rings: &mut [Complex<F>], scratch: &mut [Complex<F>]) {
            self.run(&self.analysis, rings, scratch);
        }

        fn scratch_len(&self) -> usize {
            // One box, and room to slide to a 64-byte boundary from any element boundary.
            self.samples + PLAN_ALIGNMENT / size_of::<Complex<F>>() - 1
        }

        fn plan_fingerprint(&self) -> u64 {
            let (s, a) = (self.synthesis.fingerprint(), self.analysis.fingerprint());
            super::fnv1a(format!("{s:016x} {a:016x}").as_bytes())
        }
    }

    /// The plans of `rings` rings of length `n` for `T`, f32 or f64 (`SimdScalar` is sealed to
    /// the two), handed back through `Any` as rustfft's; `None` where FFTW refuses them
    /// ([`Plans::new`]).
    pub(super) fn plans<T: SimdScalar>(n: usize, rings: usize) -> Option<Box<dyn PhiTransform<T>>> {
        let any: Box<dyn Any> = if TypeId::of::<T>() == TypeId::of::<f64>() {
            Box::new(Box::new(Plans::<f64>::new(n, rings)?) as Box<dyn PhiTransform<f64>>)
        } else if TypeId::of::<T>() == TypeId::of::<f32>() {
            Box::new(Box::new(Plans::<f32>::new(n, rings)?) as Box<dyn PhiTransform<f32>>)
        } else {
            unreachable!("SimdScalar is f32 or f64")
        };
        Some(
            *any.downcast::<Box<dyn PhiTransform<T>>>()
                .expect("the plans' type is T's"),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The version in the fingerprint is the workspace's pin.
    #[test]
    fn the_version_is_the_pin() {
        let manifest = include_str!("../../../Cargo.toml");
        assert!(
            manifest.contains(&format!("rustfft = \"={RUSTFFT_VERSION}\"")),
            "Cargo.toml's rustfft pin is not {RUSTFFT_VERSION}"
        );
    }

    #[test]
    fn the_products_fingerprint_is_zero() {
        assert_eq!(fingerprint(HelmholtzPhiStep::Product, 580, 8, 0, 9, 0), 0);
        assert_eq!(HelmholtzPhiStep::default(), HelmholtzPhiStep::Product);
    }

    #[cfg(feature = "rustfft")]
    #[test]
    fn the_fingerprint_reads_the_length_the_precision_and_the_salt() {
        let f = |n, salt| fingerprint(HelmholtzPhiStep::RustFft, n, 8, 0, 9, salt);
        assert_ne!(f(580, 0), 0);
        assert_eq!(f(580, 0), f(580, 0));
        assert_ne!(f(580, 0), f(588, 0));
        assert_ne!(f(580, 0), f(580, 1));
        assert_ne!(
            f(580, 0),
            fingerprint(HelmholtzPhiStep::RustFft, 580, 4, 0, 9, 0)
        );
    }

    /// FFTW's level fingerprint: stable for the same plans, and it reads N_φ, the rings, the
    /// precision, the plans' own fingerprint and the salt; FFTW's version is printed.
    #[cfg(feature = "fftw")]
    #[test]
    fn the_fftw_fingerprint_reads_the_plans_the_shape_the_precision_and_the_salt() {
        let plans = |n, rings| transform::<f64>(HelmholtzPhiStep::Fftw, n, rings).expect("FFTW");
        let f = |n: usize, rings: usize, bytes: usize, salt: u64| {
            let p = if bytes == 8 {
                plans(n, rings).plan_fingerprint()
            } else {
                transform::<f32>(HelmholtzPhiStep::Fftw, n, rings)
                    .expect("FFTW")
                    .plan_fingerprint()
            };
            fingerprint(HelmholtzPhiStep::Fftw, n, bytes, p, rings, salt)
        };
        println!(
            "FFTW {}: plans of N_φ 580 × 9 rings, fingerprint {:016x}",
            fftw_version(),
            plans(580, 9).plan_fingerprint()
        );
        assert_ne!(plans(580, 9).plan_fingerprint(), 0);
        assert_eq!(
            plans(580, 9).plan_fingerprint(),
            plans(580, 9).plan_fingerprint()
        );
        assert_ne!(f(580, 9, 8, 0), 0);
        assert_eq!(f(580, 9, 8, 0), f(580, 9, 8, 0));
        assert_ne!(f(580, 9, 8, 0), f(588, 9, 8, 0));
        assert_ne!(f(580, 9, 8, 0), f(580, 11, 8, 0));
        assert_ne!(f(580, 9, 8, 0), f(580, 9, 4, 0));
        assert_ne!(f(580, 9, 8, 0), f(580, 9, 8, 1));
        let p = plans(580, 9).plan_fingerprint();
        assert_ne!(
            fingerprint(HelmholtzPhiStep::Fftw, 580, 8, p, 9, 0),
            fingerprint(HelmholtzPhiStep::Fftw, 580, 8, p ^ 1, 9, 0)
        );
    }
}
