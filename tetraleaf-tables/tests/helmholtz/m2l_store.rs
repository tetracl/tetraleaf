//! The M2L families' tables in the store (Helmholtz CH2.2b3a; `tetraleaf_tables::helmholtz::store`,
//! "Keys"; docs/helmholtz/tasks/CH2.2b3a.md): `DenseM2l`, `BatchedM2l`, `ClassM2l` and
//! `PlaneWaveM2l::build` with a store against the builds without one, cold and warm, the
//! octave, the keys, the reports and the cap.
//!
//! Error measure: bit for bit (`to_bits`) for every matrix, pair of planes, class matrix and
//! transform block; the exponential M2L's levels by their `Debug` text (every value's shortest
//! round trip, as `parts.rs` compares them).

use std::time::Duration;

use tetraleaf_math::{Complex, RealScalar};
use tetraleaf_tables::geometry::M2L_OFFSET_COUNT;
use tetraleaf_tables::helmholtz::batched::BatchedM2l;
use tetraleaf_tables::helmholtz::classes::ClassM2l;
use tetraleaf_tables::helmholtz::dense::DenseM2l;
use tetraleaf_tables::helmholtz::plane_wave::Precision;
use tetraleaf_tables::helmholtz::plane_wave::merge::PlaneWaveM2l;
use tetraleaf_tables::helmholtz::plane_wave::quadrature::RHO_MAX;
use tetraleaf_tables::helmholtz::store::{TableBuild, TableStore};
use tetraleaf_tables::parts::{Parts, Serial};
use tetraleaf_tables::symmetry::SignedPermutation;

use super::parts::Threads;

type C = Complex<f64>;

/// The degrees of the matrix families' trees (levels 2–4 chosen) and of the octave's (the
/// same degrees one level down, levels 2–5).
const DEGREES: [usize; 5] = [0, 0, 5, 4, 3];
const OCTAVE: [usize; 6] = [0, 0, 6, 5, 4, 3];

/// Every level from 2.
fn every(degrees: &[usize]) -> Vec<bool> {
    (0..degrees.len()).map(|l| l >= 2).collect()
}

fn to_bits<T: RealScalar>(values: &[T]) -> Vec<u64> {
    values.iter().map(|&v| v.to_f64().to_bits()).collect()
}

/// One family's builds without and with a store.
trait Family<T: RealScalar>: Sized {
    const NAME: &'static str;
    fn build(
        k: C,
        degrees: &[usize],
        levels: &[bool],
        parts: &impl Parts,
        store: Option<&TableStore<T>>,
    ) -> Self;
    fn report(&self) -> &TableBuild;
    fn bytes(&self) -> usize;
    /// Every value the tables hold, as bits, level by level.
    fn bits(&self, degrees: &[usize]) -> Vec<u64>;
}

impl<T: RealScalar> Family<T> for DenseM2l<T> {
    const NAME: &'static str = "Dense";
    fn build(
        k: C,
        degrees: &[usize],
        levels: &[bool],
        parts: &impl Parts,
        store: Option<&TableStore<T>>,
    ) -> Self {
        DenseM2l::build(k, degrees, levels, parts, store)
    }
    fn report(&self) -> &TableBuild {
        self.build_report()
    }
    fn bytes(&self) -> usize {
        DenseM2l::bytes(self)
    }
    fn bits(&self, degrees: &[usize]) -> Vec<u64> {
        (0..degrees.len())
            .filter(|&l| self.is_dense(l))
            .flat_map(|l| (0..M2L_OFFSET_COUNT).flat_map(move |d| to_bits(self.matrix(l, d))))
            .collect()
    }
}

impl<T: RealScalar> Family<T> for BatchedM2l<T> {
    const NAME: &'static str = "Batched";
    fn build(
        k: C,
        degrees: &[usize],
        levels: &[bool],
        parts: &impl Parts,
        store: Option<&TableStore<T>>,
    ) -> Self {
        BatchedM2l::build(k, degrees, levels, parts, store)
    }
    fn report(&self) -> &TableBuild {
        self.build_report()
    }
    fn bytes(&self) -> usize {
        BatchedM2l::bytes(self)
    }
    fn bits(&self, degrees: &[usize]) -> Vec<u64> {
        (0..degrees.len())
            .filter(|&l| self.is_batched(l))
            .flat_map(|l| (0..M2L_OFFSET_COUNT).flat_map(move |d| to_bits(self.matrix(l, d))))
            .collect()
    }
}

impl<T: RealScalar> Family<T> for ClassM2l<T> {
    const NAME: &'static str = "Classes";
    fn build(
        k: C,
        degrees: &[usize],
        levels: &[bool],
        parts: &impl Parts,
        store: Option<&TableStore<T>>,
    ) -> Self {
        ClassM2l::build(k, degrees, levels, parts, store)
    }
    fn report(&self) -> &TableBuild {
        self.build_report()
    }
    fn bytes(&self) -> usize {
        ClassM2l::bytes(self)
    }
    fn bits(&self, degrees: &[usize]) -> Vec<u64> {
        let mut bits: Vec<u64> = (0..degrees.len())
            .filter(|&l| self.is_class(l))
            .flat_map(|l| (0..16).flat_map(move |c| to_bits(self.matrix(l, c))))
            .collect();
        if let Some(transforms) = self.transforms() {
            for element in SignedPermutation::all() {
                for n in 0..=transforms.p() {
                    bits.extend(to_bits(&transforms.block(element, n)));
                }
            }
        }
        bits
    }
}

/// The parts per level of a family on the chosen levels: one, and the class transforms one more.
fn parts_of<T: RealScalar, F: Family<T>>(levels: &[bool]) -> usize {
    let chosen = levels.iter().filter(|&&on| on).count();
    chosen + usize::from(F::NAME == "Classes" && chosen > 0)
}

/// Cold (on the reversed three-thread map) and warm (serially) against the build without a store:
/// every value
/// bit for bit, the bytes, the reports; then the octave (k̂₀ doubled, the degrees one level down)
/// at the same store: every level from 3 taken from it.
fn check_family<T: RealScalar, F: Family<T>>(k: C) {
    let what = format!("{}, k̂₀ = {k}, {}", F::NAME, std::any::type_name::<T>());
    let levels = every(&DEGREES);
    let plain = F::build(k, &DEGREES, &levels, &Serial, None);
    let expected = plain.bits(&DEGREES);
    assert!(!expected.is_empty(), "{what}");
    let parts = parts_of::<T, F>(&levels);
    assert_eq!(
        plain.report().built(),
        parts,
        "{what}: the storeless build's report"
    );
    assert_eq!(plain.report().reused(), 0, "{what}");
    assert_eq!(plain.report().store_bytes, None, "{what}");
    assert_eq!(
        plain.report().levels.iter().map(|l| l.bytes).sum::<usize>(),
        plain.bytes(),
        "{what}: the report's bytes"
    );
    let store = TableStore::<T>::unbounded();
    let cold = F::build(k, &DEGREES, &levels, &Threads, Some(&store));
    let warm = F::build(k, &DEGREES, &levels, &Serial, Some(&store));
    for (tables, name) in [(&cold, "cold"), (&warm, "warm")] {
        assert!(
            tables.bits(&DEGREES) == expected,
            "{what}: {name}, the values"
        );
        assert_eq!(tables.bytes(), plain.bytes(), "{what}: {name}");
    }
    let (c, w) = (cold.report(), warm.report());
    assert_eq!((c.built(), c.reused()), (parts, 0), "{what}: cold");
    assert!(c.seconds() > Duration::ZERO, "{what}");
    assert_eq!((w.built(), w.reused()), (0, parts), "{what}: warm");
    assert_eq!(w.seconds(), Duration::ZERO, "{what}");
    assert_eq!(w.levels, {
        let mut levels = c.levels.clone();
        for l in &mut levels {
            (l.built, l.reused, l.seconds) = (0, l.built, Duration::ZERO);
        }
        levels
    });
    assert_eq!(store.bytes(), plain.bytes(), "{what}: the store's bytes");
    assert_eq!(w.store_bytes, Some(store.bytes()), "{what}");
    assert_eq!(store.entries(), parts, "{what}");

    // The octave: level l + 1 at 2k̂₀ is level l at k̂₀, at its degree.
    let octave_levels = every(&OCTAVE);
    let fresh = F::build(k * 2.0, &OCTAVE, &octave_levels, &Serial, None);
    let octave = F::build(k * 2.0, &OCTAVE, &octave_levels, &Threads, Some(&store));
    assert!(
        octave.bits(&OCTAVE) == fresh.bits(&OCTAVE),
        "{what}: the octave's values"
    );
    let report = octave.report();
    assert!(report.levels[2].built >= 1, "{what}: the new coarse level");
    for (l, level) in report.levels.iter().enumerate().skip(3) {
        // Classes' transforms are of the largest degree, 6 on level 2 at 2k̂₀: new, there.
        assert_eq!(
            (level.built, level.reused),
            (0, 1),
            "{what}: octave level {l}"
        );
    }
}

#[test]
fn each_matrix_family_in_a_store_is_its_build_without_one() {
    for k in [C::new(8.0, 0.0), C::new(8.0, 1.0)] {
        check_family::<f64, DenseM2l<f64>>(k);
        check_family::<f64, BatchedM2l<f64>>(k);
        check_family::<f64, ClassM2l<f64>>(k);
        check_family::<f32, DenseM2l<f32>>(k);
        check_family::<f32, ClassM2l<f32>>(k);
    }
    // Yukawa: Dense (CH2.1a), Batched and Classes (CH2.1d1), one local plane.
    check_family::<f64, DenseM2l<f64>>(C::new(0.0, 8.0));
    check_family::<f64, BatchedM2l<f64>>(C::new(0.0, 8.0));
    check_family::<f64, ClassM2l<f64>>(C::new(0.0, 8.0));
    check_family::<f32, ClassM2l<f32>>(C::new(0.0, 8.0));
    check_family::<f32, BatchedM2l<f32>>(C::new(0.0, 8.0));
    check_family::<f32, BatchedM2l<f32>>(C::new(8.0, 1.0));
}

/// Every input in the key: at one store another k̂, another degree and another family build
/// their own parts; the same family again takes them all; the class transforms are shared by
/// degree (the same largest degree on other levels takes them from the store).
#[test]
fn every_input_of_a_matrix_part_is_in_its_key() {
    let store = TableStore::<f64>::unbounded();
    let k = C::new(8.0, 0.0);
    let levels = every(&DEGREES);
    let first = DenseM2l::build(k, &DEGREES, &levels, &Serial, Some(&store));
    assert_eq!(first.build_report().built(), 3);
    // k̂ by one bit: every level its own.
    let nudged = C::new(f64::from_bits(8.0f64.to_bits() + 1), 0.0);
    let other = DenseM2l::build(nudged, &DEGREES, &levels, &Serial, Some(&store));
    assert_eq!(other.build_report().built(), 3, "another k̂");
    // An imaginary part.
    let damped = DenseM2l::build(C::new(8.0, 1e-12), &DEGREES, &levels, &Serial, Some(&store));
    assert_eq!(damped.build_report().built(), 3, "Im k̂");
    // Another degree on level 4 alone.
    let degrees = [0, 0, 5, 4, 4];
    let raised = DenseM2l::build(k, &degrees, &levels, &Serial, Some(&store));
    let report = raised.build_report();
    assert_eq!(
        report.levels[2..]
            .iter()
            .map(|l| (l.built, l.reused))
            .collect::<Vec<_>>(),
        [(0, 1), (0, 1), (1, 0)],
        "another degree"
    );
    let plain = DenseM2l::<f64>::build(k, &degrees, &levels, &Serial, None);
    assert!(raised.bits(&degrees) == plain.bits(&degrees));
    // Another family at the same (k̂_l, p_l): its own parts.
    let batched = BatchedM2l::build(k, &DEGREES, &levels, &Serial, Some(&store));
    assert_eq!(batched.build_report().built(), 3, "Batched beside Dense");
    let classes = ClassM2l::build(k, &DEGREES, &levels, &Serial, Some(&store));
    assert_eq!(classes.build_report().built(), 4, "Classes beside both");
    // The transforms by degree: Classes on levels 2 and 3 alone at another k̂ with the same
    // largest degree take the transforms from the store (on level 2, the degree's finest).
    let some = [false, false, true, true, false];
    let other = ClassM2l::build(C::new(9.0, 0.0), &DEGREES, &some, &Serial, Some(&store));
    let report = other.build_report();
    assert_eq!((report.levels[2].built, report.levels[2].reused), (1, 1));
    assert_eq!((report.levels[3].built, report.levels[3].reused), (1, 0));
    let plain = ClassM2l::<f64>::build(C::new(9.0, 0.0), &DEGREES, &some, &Serial, None);
    assert!(other.bits(&DEGREES) == plain.bits(&DEGREES));
    assert_eq!(
        report.levels[2].bytes,
        ClassM2l::<f64>::level_bytes(5)
            + tetraleaf_tables::helmholtz::classes::CubeTransforms::<f64>::bytes_for(5)
    );
}

/// The exponential M2L's precisions of a tree: iprec 1 on every level from 2.
fn wave_case(degrees: &[usize]) -> Vec<Option<Precision>> {
    (0..degrees.len())
        .map(|l| (l >= 2).then_some(Precision::Iprec1))
        .collect()
}

/// Yukawa's waves (Helmholtz CH2.1d2) in a store, cold on the reversed three-thread map and
/// warm, against the storeless build serial (the `Debug` text), every level reused warm.
#[test]
fn yukawas_waves_in_a_store_are_its_build_without_one() {
    let k = C::new(0.0, 30.0);
    let degrees = [0, 0, 12, 10, 8, 6];
    let precisions = wave_case(&degrees);
    let plain =
        PlaneWaveM2l::<f64>::build(k, &degrees, &precisions, RHO_MAX, &[], false, &Serial, None);
    let parts = (0..degrees.len())
        .filter(|&l| plain.level(l).is_some())
        .count();
    assert_eq!(parts, 4);
    let store = TableStore::<f64>::unbounded();
    let cold = PlaneWaveM2l::build(
        k,
        &degrees,
        &precisions,
        RHO_MAX,
        &[],
        false,
        &Threads,
        Some(&store),
    );
    let warm = PlaneWaveM2l::build(
        k,
        &degrees,
        &precisions,
        RHO_MAX,
        &[],
        false,
        &Serial,
        Some(&store),
    );
    assert_eq!(format!("{cold:?}"), format!("{plain:?}"), "cold");
    assert_eq!(format!("{warm:?}"), format!("{plain:?}"), "warm");
    assert_eq!(
        (warm.build_report().built(), warm.build_report().reused()),
        (0, parts)
    );
    // Halved (Helmholtz CH2.1d3d): an input of the key, so the full levels are not reused, and the
    // halved build with a store is the one without, cold and warm.
    let halved =
        PlaneWaveM2l::<f64>::build(k, &degrees, &precisions, RHO_MAX, &[], true, &Serial, None);
    for warmth in ["cold", "warm"] {
        let got = PlaneWaveM2l::build(
            k,
            &degrees,
            &precisions,
            RHO_MAX,
            &[],
            true,
            &Serial,
            Some(&store),
        );
        assert_eq!(
            format!("{got:?}"),
            format!("{halved:?}"),
            "halved, {warmth}"
        );
        let reused = if warmth == "cold" { 0 } else { parts };
        assert_eq!(got.build_report().reused(), reused, "halved, {warmth}");
    }
    assert_ne!(format!("{halved:?}"), format!("{plain:?}"));
    // Complex k: `halved` changes no level, so the key does not name it.
    let k = C::new(20.0, 2.0);
    let full = PlaneWaveM2l::<f64>::build(
        k,
        &[0, 0, 8, 6],
        &wave_case(&[0, 0, 8, 6]),
        RHO_MAX,
        &[],
        false,
        &Serial,
        Some(&store),
    );
    let again = PlaneWaveM2l::<f64>::build(
        k,
        &[0, 0, 8, 6],
        &wave_case(&[0, 0, 8, 6]),
        RHO_MAX,
        &[],
        true,
        &Serial,
        Some(&store),
    );
    assert_eq!(format!("{again:?}"), format!("{full:?}"));
    assert_eq!(
        again.build_report().built(),
        0,
        "complex k reused under halved"
    );
}

/// `PlaneWaveM2l::build` with a store cold and warm against the build without one, the
/// octave, another precision, reach and degree at one store, and the reports.
#[test]
fn the_exponential_m2l_in_a_store_is_its_build_without_one() {
    let k = C::new(20.0, 2.0);
    let degrees = [0, 0, 8, 6, 5, 4];
    let precisions = wave_case(&degrees);
    let plain =
        PlaneWaveM2l::<f64>::build(k, &degrees, &precisions, RHO_MAX, &[], false, &Serial, None);
    let with_waves: Vec<usize> = (0..degrees.len())
        .filter(|&l| plain.level(l).is_some())
        .collect();
    assert!(with_waves.len() >= 3, "{with_waves:?}");
    let parts = with_waves.len();
    assert_eq!(plain.build_report().built(), parts);
    assert_eq!(plain.build_report().store_bytes, None);
    assert_eq!(
        plain
            .build_report()
            .levels
            .iter()
            .map(|l| l.bytes)
            .sum::<usize>(),
        plain.bytes()
    );
    let expected = format!("{plain:?}");
    let store = TableStore::<f64>::unbounded();
    let cold = PlaneWaveM2l::build(
        k,
        &degrees,
        &precisions,
        RHO_MAX,
        &[],
        false,
        &Threads,
        Some(&store),
    );
    let warm = PlaneWaveM2l::build(
        k,
        &degrees,
        &precisions,
        RHO_MAX,
        &[],
        false,
        &Serial,
        Some(&store),
    );
    assert_eq!(format!("{cold:?}"), expected, "cold");
    assert_eq!(format!("{warm:?}"), expected, "warm");
    assert_eq!(
        (cold.build_report().built(), cold.build_report().reused()),
        (parts, 0)
    );
    assert!(cold.build_report().seconds() > Duration::ZERO);
    assert_eq!(
        (warm.build_report().built(), warm.build_report().reused()),
        (0, parts)
    );
    assert_eq!(store.bytes(), plain.bytes());
    assert_eq!(warm.build_report().store_bytes, Some(store.bytes()));
    // The level held by the store is the warm build's.
    for &l in &with_waves {
        assert!(std::ptr::eq(cold.level(l).unwrap(), warm.level(l).unwrap()));
    }

    // The octave.
    let octave = [0, 0, 10, 8, 6, 5, 4];
    let octave_precisions = wave_case(&octave);
    let fresh = PlaneWaveM2l::<f64>::build(
        k * 2.0,
        &octave,
        &octave_precisions,
        RHO_MAX,
        &[],
        false,
        &Serial,
        None,
    );
    let shifted = PlaneWaveM2l::build(
        k * 2.0,
        &octave,
        &octave_precisions,
        RHO_MAX,
        &[],
        false,
        &Threads,
        Some(&store),
    );
    assert_eq!(format!("{shifted:?}"), format!("{fresh:?}"), "the octave");
    let report = shifted.build_report();
    for (l, level) in report.levels.iter().enumerate().skip(3) {
        let expected = if shifted.level(l).is_some() {
            (0, 1)
        } else {
            (0, 0)
        };
        assert_eq!((level.built, level.reused), expected, "octave level {l}");
    }
    assert_eq!(report.levels[2].built, 1, "the new coarse level");

    // Another precision, another reach, another degree: their own levels.
    let iprec2: Vec<_> = precisions
        .iter()
        .map(|q| q.map(|_| Precision::Iprec2))
        .collect();
    let other = PlaneWaveM2l::build(
        k,
        &degrees,
        &iprec2,
        RHO_MAX,
        &[],
        false,
        &Serial,
        Some(&store),
    );
    assert_eq!(
        format!("{other:?}"),
        format!(
            "{:?}",
            PlaneWaveM2l::<f64>::build(k, &degrees, &iprec2, RHO_MAX, &[], false, &Serial, None)
        )
    );
    assert_eq!(other.build_report().reused(), 0, "another precision");
    let near = PlaneWaveM2l::build(
        k,
        &degrees,
        &precisions,
        4.0,
        &[],
        false,
        &Serial,
        Some(&store),
    );
    assert_eq!(near.build_report().reused(), 0, "another reach");
    assert_eq!(
        format!("{near:?}"),
        format!(
            "{:?}",
            PlaneWaveM2l::<f64>::build(k, &degrees, &precisions, 4.0, &[], false, &Serial, None)
        )
    );
    let raised = [0, 0, 8, 6, 5, 5];
    let one = PlaneWaveM2l::build(
        k,
        &raised,
        &precisions,
        RHO_MAX,
        &[],
        false,
        &Serial,
        Some(&store),
    );
    let report = one.build_report();
    assert_eq!(report.levels[5].built, usize::from(one.level(5).is_some()));
    assert_eq!(
        report.reused(),
        (2..5).filter(|&l| one.level(l).is_some()).count(),
        "another degree on level 5 alone"
    );
}

/// The cap of 0 keeps nothing and the tables stay whole; every family in one store, its bytes
/// the sum of the parts'.
#[test]
fn the_m2l_families_share_a_store_and_its_cap() {
    let k = C::new(8.0, 0.0);
    let levels = every(&DEGREES);
    let empty = TableStore::<f64>::new(0);
    let dense = DenseM2l::build(k, &DEGREES, &levels, &Serial, Some(&empty));
    assert_eq!(empty.bytes(), 0);
    assert_eq!(empty.entries(), 0);
    assert!(
        dense.bits(&DEGREES)
            == DenseM2l::<f64>::build(k, &DEGREES, &levels, &Serial, None).bits(&DEGREES)
    );
    let again = DenseM2l::build(k, &DEGREES, &levels, &Serial, Some(&empty));
    assert_eq!(again.build_report().built(), 3, "nothing kept");
    let wk = C::new(20.0, 2.0);
    let wd = [0, 0, 8, 6, 5, 4];
    let precisions = wave_case(&wd);
    let plain =
        PlaneWaveM2l::<f64>::build(wk, &wd, &precisions, RHO_MAX, &[], false, &Serial, None);
    for _ in 0..2 {
        let waves = PlaneWaveM2l::build(
            wk,
            &wd,
            &precisions,
            RHO_MAX,
            &[],
            false,
            &Serial,
            Some(&empty),
        );
        assert_eq!(
            format!("{waves:?}"),
            format!("{plain:?}"),
            "the waves under a cap of 0"
        );
        assert_eq!(waves.build_report().reused(), 0, "nothing kept");
        assert_eq!(waves.build_report().store_bytes, Some(0));
    }
    let classes = ClassM2l::build(k, &DEGREES, &levels, &Serial, Some(&empty));
    assert_eq!(classes.build_report().built(), 4, "nothing kept");
    assert_eq!((empty.bytes(), empty.entries()), (0, 0));

    let store = TableStore::<f64>::unbounded();
    let dense = DenseM2l::build(k, &DEGREES, &levels, &Serial, Some(&store));
    let batched = BatchedM2l::build(k, &DEGREES, &levels, &Serial, Some(&store));
    let classes = ClassM2l::build(k, &DEGREES, &levels, &Serial, Some(&store));
    let waves = PlaneWaveM2l::build(
        wk,
        &wd,
        &precisions,
        RHO_MAX,
        &[],
        false,
        &Serial,
        Some(&store),
    );
    assert_eq!(
        store.bytes(),
        dense.bytes() + batched.bytes() + classes.bytes() + waves.bytes()
    );
    assert_eq!(store.entries(), 3 + 3 + 4 + waves.build_report().built());
    assert_eq!(waves.build_report().store_bytes, Some(store.bytes()));
}
