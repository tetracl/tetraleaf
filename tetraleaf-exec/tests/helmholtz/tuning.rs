//! The builder's tuning settings (Helmholtz CHA.5c): `HelmholtzFmmBuilder::tune` and `tuning` set
//! the measurement, oracle and rule settings of one `HelmholtzTuning`, whose `Default` is the
//! builder's. Compared by `Debug`, which prints every field of the builder (each f64 in its
//! shortest round-trip form), so two builders that print alike build alike.

use tetraleaf_exec::helmholtz::{Degrees, HelmholtzFmmBuilder, HelmholtzTuning, VNear, Wavenumber};

fn builder() -> HelmholtzFmmBuilder {
    HelmholtzFmmBuilder::new(
        Wavenumber::new(20.0, 1.0).unwrap(),
        Degrees::Tolerance(1e-6),
    )
}

fn printed(builder: &HelmholtzFmmBuilder) -> String {
    format!("{builder:?}")
}

#[test]
fn the_tuning_default_is_the_builders() {
    assert_eq!(
        printed(&builder()),
        printed(&builder().tuning(HelmholtzTuning::default()))
    );
    assert_eq!(printed(&builder()), printed(&builder().tune(|t| t)));
}

#[test]
fn tune_sets_the_tunings_fields() {
    let tuned = builder()
        .tune(|t| t.c_leaf(3.0))
        .tune(|t| t.near_v(VNear::Off));
    let named = builder().tuning(HelmholtzTuning::default().c_leaf(3.0).near_v(VNear::Off));
    assert_eq!(printed(&tuned), printed(&named));
    assert_ne!(printed(&tuned), printed(&builder()));
    // A later `tuning` replaces what an earlier `tune` set.
    let replaced = builder()
        .tune(|t| t.c_leaf(3.0))
        .tuning(HelmholtzTuning::default());
    assert_eq!(printed(&replaced), printed(&builder()));
    // The user's settings are the builder's own, kept through either.
    let threads = builder().threads(4);
    assert_eq!(
        printed(&threads.clone().tuning(HelmholtzTuning::default())),
        printed(&threads)
    );
}
