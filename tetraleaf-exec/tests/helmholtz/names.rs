//! The setting enums' words (Helmholtz CHA.5d): every variant parses back from its `Display`
//! form, the harness's words give the values the examples parsed by hand before, and anything else
//! is refused with `UnknownSetting`.

use std::fmt::Display;
use std::str::FromStr;

use tetraleaf_exec::helmholtz::{
    BatchedRows, DipolePrices, DipolePricing, FormChoice, GlobalAssignment, HelmholtzDiagonal,
    HelmholtzM2l, HelmholtzPhiStep, NodeTables, PlaneWaveRaise, Pruning, RcrSplit, UnknownSetting,
    VAfterPlan, VNear, VRaisedPrice, WaveFloor, WorkPerThread, WxNear, YukawaVPrice,
};

/// Each value parses back from its `Display` form.
fn round_trip<T>(values: &[T])
where
    T: Display + FromStr<Err = UnknownSetting> + PartialEq + std::fmt::Debug,
{
    for value in values {
        let text = value.to_string();
        assert_eq!(text.parse::<T>().as_ref(), Ok(value), "`{text}`");
    }
}

/// Each word parses to its value.
fn words<T>(pairs: &[(&str, T)])
where
    T: FromStr<Err = UnknownSetting> + PartialEq + std::fmt::Debug,
{
    for (text, value) in pairs {
        assert_eq!(text.parse::<T>().as_ref(), Ok(value), "`{text}`");
    }
}

/// Each text is refused, the error naming it.
fn refused<T>(texts: &[&str])
where
    T: FromStr<Err = UnknownSetting> + std::fmt::Debug,
{
    for text in texts {
        let error = text.parse::<T>().expect_err(text);
        assert_eq!(error.text, *text);
        assert!(error.to_string().contains(text), "{error}");
    }
}

#[test]
fn the_m2l_settings_parse_their_display() {
    round_trip(&[
        HelmholtzM2l::Rotation,
        HelmholtzM2l::Dense,
        HelmholtzM2l::Classes,
        HelmholtzM2l::Batched,
        HelmholtzM2l::PlaneWave,
        HelmholtzM2l::Auto,
    ]);
    refused::<HelmholtzM2l>(&["", "Rotation", "batched-fused", "auto-pw", "planewave:1"]);
    round_trip(&[
        PlaneWaveRaise::Rule,
        PlaneWaveRaise::Level,
        PlaneWaveRaise::Leaves,
        PlaneWaveRaise::M2l,
    ]);
    refused::<PlaneWaveRaise>(&["", "raise", "M2L"]);
    round_trip(&[RcrSplit::Auto, RcrSplit::Boxes, RcrSplit::Pairs]);
    refused::<RcrSplit>(&["", "box", "pair"]);
    round_trip(&[BatchedRows::Auto, BatchedRows::Off, BatchedRows::Slices(3)]);
    refused::<BatchedRows>(&["", "0", "on", "-1"]);
    round_trip(&[
        HelmholtzDiagonal::Off,
        HelmholtzDiagonal::Rule,
        HelmholtzDiagonal::Auto,
        HelmholtzDiagonal::Tolerance(1e-4),
        HelmholtzDiagonal::Tolerance(3.5e-7),
    ]);
    words(&[("1e-4", HelmholtzDiagonal::Tolerance(1e-4))]);
    refused::<HelmholtzDiagonal>(&["", "0", "-1e-4", "inf", "NaN", "level"]);
    round_trip(&[HelmholtzPhiStep::Product]);
    #[cfg(feature = "rustfft")]
    round_trip(&[HelmholtzPhiStep::RustFft]);
    #[cfg(not(feature = "rustfft"))]
    refused::<HelmholtzPhiStep>(&["rustfft"]);
    #[cfg(feature = "fftw")]
    round_trip(&[HelmholtzPhiStep::Fftw]);
    #[cfg(not(feature = "fftw"))]
    refused::<HelmholtzPhiStep>(&["fftw"]);
    refused::<HelmholtzPhiStep>(&["", "fft"]);
}

#[test]
fn the_near_rules_parse_their_display_and_the_harness_words() {
    round_trip(&[
        VNear::Off,
        VNear::CostModel,
        VNear::Crossover(0.0),
        VNear::Crossover(12.5),
        VNear::Crossover(f64::INFINITY),
    ]);
    words(&[
        ("inf", VNear::Crossover(f64::INFINITY)),
        ("4", VNear::Crossover(4.0)),
    ]);
    refused::<VNear>(&["", "-1", "NaN", "costs"]);
    round_trip(&[
        WxNear::Off,
        WxNear::CostModel,
        WxNear::Crossovers { w: 3.0, x: 5.0 },
        WxNear::Crossovers {
            w: f64::INFINITY,
            x: 0.0,
        },
    ]);
    words(&[
        (
            "inf",
            WxNear::Crossovers {
                w: f64::INFINITY,
                x: f64::INFINITY,
            },
        ),
        ("8", WxNear::Crossovers { w: 8.0, x: 8.0 }),
        ("w2x7", WxNear::Crossovers { w: 2.0, x: 7.0 }),
    ]);
    refused::<WxNear>(&["", "-1", "w-1x2", "w1", "x1", "w1x", "NaN"]);
    round_trip(&[VAfterPlan::Off, VAfterPlan::RaisedLevels]);
    refused::<VAfterPlan>(&["", "taken", "all"]);
    round_trip(&[VRaisedPrice::PerPair, VRaisedPrice::PerBox]);
    refused::<VRaisedPrice>(&["", "pairs"]);
    round_trip(&[YukawaVPrice::Before, YukawaVPrice::Chosen]);
    refused::<YukawaVPrice>(&["", "after"]);
    // Helmholtz CH2.3j: the waves' floor, `kept` or a factor of at least 1.
    round_trip(&[
        WaveFloor::Kept,
        WaveFloor::Below(100.0),
        WaveFloor::Below(2.5),
    ]);
    assert_eq!("1".parse::<WaveFloor>(), Ok(WaveFloor::Below(1.0)));
    refused::<WaveFloor>(&["", "0.5", "-3", "inf", "NaN", "below"]);
    round_trip(&[DipolePricing::Measured, DipolePricing::Charges]);
    let named = DipolePricing::Named(DipolePrices {
        p2p: 1.5,
        p2p_potential: 1.2,
        p2m: 2.0,
        p2l: 1.1,
    });
    refused::<DipolePricing>(&["", "named", &named.to_string()]);
}

#[test]
fn the_node_and_pruning_settings_parse_their_display() {
    round_trip(&[GlobalAssignment::Shared, GlobalAssignment::Assigned]);
    refused::<GlobalAssignment>(&["", "default"]);
    round_trip(&[NodeTables::Auto, NodeTables::PerRank, NodeTables::PerNode]);
    refused::<NodeTables>(&["", "per-rank", "default"]);
    round_trip(&[
        Pruning::Off,
        Pruning::Threshold(1e-3),
        Pruning::Threshold(0.25),
    ]);
    refused::<Pruning>(&["", "0", "-1e-3", "inf", "NaN", "default"]);
    round_trip(&[
        WorkPerThread::Machine,
        WorkPerThread::Off,
        WorkPerThread::Seconds(0.004),
        WorkPerThread::Seconds(2.5e-4),
    ]);
    refused::<WorkPerThread>(&["", "0", "-1e-3", "inf", "NaN", "default"]);
}

/// The form choice (Helmholtz CH4.7b2a, CH4.7b2b): `machine`, `rules`, `build:<n>`, `decided:<n>` and
/// `matrices:<n>` round trip, `build`, `decided` and `matrices` are one evaluation,
/// and no evaluations or a word it does not take are refused.
#[test]
fn the_form_choice_parses_its_display() {
    round_trip(&[
        FormChoice::Machine,
        FormChoice::Rules,
        FormChoice::Build { evaluations: 1 },
        FormChoice::Build { evaluations: 25 },
        FormChoice::BuildDecided { evaluations: 1 },
        FormChoice::BuildDecided { evaluations: 7 },
        FormChoice::Matrices { evaluations: 1 },
        FormChoice::Matrices { evaluations: 4 },
    ]);
    words(&[
        ("build", FormChoice::Build { evaluations: 1 }),
        ("decided", FormChoice::BuildDecided { evaluations: 1 }),
        ("matrices", FormChoice::Matrices { evaluations: 1 }),
        ("rules", FormChoice::Rules),
        ("machine", FormChoice::Machine),
    ]);
    refused::<FormChoice>(&[
        "",
        "build:0",
        "build:",
        "build:x",
        "time",
        "decided:0",
        "decided:",
    ]);
}
