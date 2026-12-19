//! The words of the Helmholtz setting enums (Helmholtz CHA.5d): `FromStr` for each setting the
//! harness names on a command line, and `Display` for those that had none. Every `FromStr` parses
//! the type's `Display` form, so `s.to_string().parse()` gives `s` back, and the harness's words
//! (review 2026-12-03, P15: the setting enums were parsed by hand in each example). The `Display`
//! impls that predate this module stay beside their types (`fmm.rs`).
//!
//! A new setting enum gets its `Display` and `FromStr` here. The types of other crates or of
//! Laplace's paths (`MultipoleBuffers`, `MultipoleRouting`, `PlaneWaveSplit`, `SourceType`,
//! `TransferBuild`, `MulAdd`, `M2lStrategy`) are parsed by the harness itself
//! (`tetraleaf_validate::helmholtz_flags`).

use std::fmt;
use std::str::FromStr;

use thiserror::Error;

use super::{
    BatchedRows, DipolePricing, FormChoice, GlobalAssignment, HelmholtzDiagonal, HelmholtzM2l,
    HelmholtzPhiStep, NodeTables, PlaneWaveRaise, Pruning, RcrSplit, VAfterPlan, VNear,
    VRaisedPrice, WaveFloor, WorkPerThread, WxNear, YukawaVPrice,
};

/// The error of parsing a Helmholtz setting from text it does not name.
#[derive(Clone, Debug, Error, PartialEq, Eq)]
#[error("`{text}` is not a {setting}; expected {expected}")]
pub struct UnknownSetting {
    /// The setting's type, in words (`"V near rule"`).
    pub setting: &'static str,
    /// The text that was parsed.
    pub text: String,
    /// The words it takes.
    pub expected: &'static str,
}

/// `Err(UnknownSetting)` of `setting` for `text`.
fn unknown<T>(
    setting: &'static str,
    text: &str,
    expected: &'static str,
) -> Result<T, UnknownSetting> {
    Err(UnknownSetting {
        setting,
        text: text.to_owned(),
        expected,
    })
}

/// A crossover in points: a number ≥ 0 (`inf` converting every pair), never NaN.
fn crossover(text: &str) -> Option<f64> {
    text.parse::<f64>().ok().filter(|n| *n >= 0.0)
}

/// Prints `rotation`, `dense`, `classes`, `batched`, `planewave` or `auto`.
impl fmt::Display for HelmholtzM2l {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Rotation => "rotation",
            Self::Dense => "dense",
            Self::Classes => "classes",
            Self::Batched => "batched",
            Self::PlaneWave => "planewave",
            Self::Auto => "auto",
        })
    }
}

/// Parses the [`Display`](fmt::Display) form.
impl FromStr for HelmholtzM2l {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "rotation" => Ok(Self::Rotation),
            "dense" => Ok(Self::Dense),
            "classes" => Ok(Self::Classes),
            "batched" => Ok(Self::Batched),
            "planewave" => Ok(Self::PlaneWave),
            "auto" => Ok(Self::Auto),
            _ => unknown(
                "Helmholtz M2L",
                s,
                "`rotation`, `dense`, `classes`, `batched`, `planewave` or `auto`",
            ),
        }
    }
}

/// Parses `off`, `cost` or a crossover ≥ 0 in source points (`inf` for every pair), the
/// [`Display`](fmt::Display) form.
impl FromStr for VNear {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "off" => Ok(Self::Off),
            "cost" => Ok(Self::CostModel),
            n => crossover(n).map(Self::Crossover).map_or_else(
                || unknown("V near rule", s, "`off`, `cost` or a crossover ≥ 0 (`inf`)"),
                Ok,
            ),
        }
    }
}

/// Parses `off`, `cost`, a crossover n ≥ 0 for both W and X (`inf` for every pair), or the
/// [`Display`](fmt::Display) form of two crossovers, `w<w>x<x>`.
impl FromStr for WxNear {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let both = |n: f64| Self::Crossovers { w: n, x: n };
        let pair = || {
            let (w, x) = s.strip_prefix('w')?.split_once('x')?;
            Some(Self::Crossovers {
                w: crossover(w)?,
                x: crossover(x)?,
            })
        };
        match s {
            "off" => Ok(Self::Off),
            "cost" => Ok(Self::CostModel),
            n => crossover(n).map(both).or_else(pair).map_or_else(
                || {
                    unknown(
                        "W and X near rule",
                        s,
                        "`off`, `cost`, a crossover ≥ 0 (`inf`) or `w<w>x<x>`",
                    )
                },
                Ok,
            ),
        }
    }
}

/// Parses `off` or `raised`, the [`Display`](fmt::Display) form.
impl FromStr for VAfterPlan {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "off" => Ok(Self::Off),
            "raised" => Ok(Self::RaisedLevels),
            _ => unknown("V rule after the plan", s, "`off` or `raised`"),
        }
    }
}

/// Parses `pair` or `box`, the [`Display`](fmt::Display) form.
impl FromStr for VRaisedPrice {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "pair" => Ok(Self::PerPair),
            "box" => Ok(Self::PerBox),
            _ => unknown("raised V price", s, "`pair` or `box`"),
        }
    }
}

/// Parses `before` or `chosen`, the [`Display`](fmt::Display) form.
impl FromStr for YukawaVPrice {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "before" => Ok(Self::Before),
            "chosen" => Ok(Self::Chosen),
            "predicted" => Ok(Self::Predicted),
            _ => unknown("Yukawa V price", s, "`before`, `chosen` or `predicted`"),
        }
    }
}

/// Parses `shared` or `assigned`, the [`Display`](fmt::Display) form.
impl FromStr for GlobalAssignment {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "shared" => Ok(Self::Shared),
            "assigned" => Ok(Self::Assigned),
            _ => unknown("global assignment", s, "`shared` or `assigned`"),
        }
    }
}

/// Parses `measured` or `charges`, the [`Display`](fmt::Display) form of those two; named prices
/// ([`DipolePricing::Named`]) have no words.
impl FromStr for DipolePricing {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "measured" => Ok(Self::Measured),
            "charges" => Ok(Self::Charges),
            _ => unknown("dipole pricing", s, "`measured` or `charges`"),
        }
    }
}

/// Prints `auto`, `rank` or `node`.
impl fmt::Display for NodeTables {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Auto => "auto",
            Self::PerRank => "rank",
            Self::PerNode => "node",
        })
    }
}

/// Parses the [`Display`](fmt::Display) form.
impl FromStr for NodeTables {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "auto" => Ok(Self::Auto),
            "rank" => Ok(Self::PerRank),
            "node" => Ok(Self::PerNode),
            _ => unknown("node tables setting", s, "`auto`, `rank` or `node`"),
        }
    }
}

/// Prints `auto`, `off` or the number of slices.
impl fmt::Display for BatchedRows {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Auto => f.write_str("auto"),
            Self::Off => f.write_str("off"),
            Self::Slices(slices) => write!(f, "{slices}"),
        }
    }
}

/// Parses the [`Display`](fmt::Display) form: `auto`, `off` or a number of slices ≥ 1.
impl FromStr for BatchedRows {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "auto" => Ok(Self::Auto),
            "off" => Ok(Self::Off),
            _ => match s.parse::<usize>() {
                Ok(slices) if slices >= 1 => Ok(Self::Slices(slices)),
                _ => unknown(
                    "Batched row split",
                    s,
                    "`auto`, `off` or a number of slices ≥ 1",
                ),
            },
        }
    }
}

/// Prints `auto`, `boxes` or `pairs`.
impl fmt::Display for RcrSplit {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Auto => "auto",
            Self::Boxes => "boxes",
            Self::Pairs => "pairs",
        })
    }
}

/// Parses the [`Display`](fmt::Display) form.
impl FromStr for RcrSplit {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "auto" => Ok(Self::Auto),
            "boxes" => Ok(Self::Boxes),
            "pairs" => Ok(Self::Pairs),
            _ => unknown("RCR split", s, "`auto`, `boxes` or `pairs`"),
        }
    }
}

/// Prints `off`, `rule`, `auto` or the tolerance.
impl fmt::Display for HelmholtzDiagonal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Off => f.write_str("off"),
            Self::Rule => f.write_str("rule"),
            Self::Auto => f.write_str("auto"),
            Self::Tolerance(e) => write!(f, "{e}"),
        }
    }
}

/// Parses the [`Display`](fmt::Display) form: `off`, `rule`, `auto`, or a tolerance, positive and
/// finite.
impl FromStr for HelmholtzDiagonal {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "off" => Ok(Self::Off),
            "rule" => Ok(Self::Rule),
            "auto" => Ok(Self::Auto),
            e => e
                .parse::<f64>()
                .ok()
                .filter(|e| *e > 0.0 && e.is_finite())
                .map(Self::Tolerance)
                .map_or_else(
                    || {
                        unknown(
                            "diagonal setting",
                            s,
                            "`off`, `rule`, `auto` or a positive tolerance",
                        )
                    },
                    Ok,
                ),
        }
    }
}

/// The φ steps this build parses, for [`UnknownSetting`]'s message.
const PHI_STEPS: &str = match (cfg!(feature = "rustfft"), cfg!(feature = "fftw")) {
    (true, true) => "`product`, `rustfft` or `fftw`",
    (true, false) => "`product` or `rustfft` (`fftw` needs the feature `fftw`)",
    (false, true) => "`product` or `fftw` (`rustfft` needs the feature `rustfft`)",
    (false, false) => {
        "`product` (`rustfft` needs the feature `rustfft`, `fftw` the feature `fftw`)"
    }
};

/// Prints `product`, `rustfft` or `fftw`.
impl fmt::Display for HelmholtzPhiStep {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Product => "product",
            #[cfg(feature = "rustfft")]
            Self::RustFft => "rustfft",
            #[cfg(feature = "fftw")]
            Self::Fftw => "fftw",
        })
    }
}

/// Parses the [`Display`](fmt::Display) form; `rustfft` and `fftw` only in a build with the
/// feature of that name, refused otherwise.
impl FromStr for HelmholtzPhiStep {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "product" => Ok(Self::Product),
            #[cfg(feature = "rustfft")]
            "rustfft" => Ok(Self::RustFft),
            #[cfg(feature = "fftw")]
            "fftw" => Ok(Self::Fftw),
            _ => unknown("φ step", s, PHI_STEPS),
        }
    }
}

/// Prints `rule`, `level`, `leaves` or `m2l`.
impl fmt::Display for PlaneWaveRaise {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Rule => "rule",
            Self::Level => "level",
            Self::Leaves => "leaves",
            Self::M2l => "m2l",
        })
    }
}

/// Parses the [`Display`](fmt::Display) form.
impl FromStr for PlaneWaveRaise {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "rule" => Ok(Self::Rule),
            "level" => Ok(Self::Level),
            "leaves" => Ok(Self::Leaves),
            "m2l" => Ok(Self::M2l),
            _ => unknown("plane-wave raise", s, "`rule`, `level`, `leaves` or `m2l`"),
        }
    }
}

/// Prints `off` or the threshold θ_D.
impl fmt::Display for Pruning {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Off => f.write_str("off"),
            Self::Threshold(theta) => write!(f, "{theta}"),
        }
    }
}

/// Parses the [`Display`](fmt::Display) form: `off`, or a threshold θ_D that
/// [`Pruning::check`] accepts (positive and finite).
impl FromStr for Pruning {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "off" => Ok(Self::Off),
            t => t
                .parse::<f64>()
                .ok()
                .map(Self::Threshold)
                .filter(|p| p.check().is_ok())
                .map_or_else(
                    || unknown("pruning", s, "`off` or a positive threshold θ_D"),
                    Ok,
                ),
        }
    }
}

/// Prints `rules`, or `build:<n>` (Helmholtz CH4.7b2a).
impl fmt::Display for FormChoice {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Machine => f.write_str("machine"),
            Self::Rules => f.write_str("rules"),
            Self::Build { evaluations } => write!(f, "build:{evaluations}"),
            Self::BuildDecided { evaluations } => write!(f, "decided:{evaluations}"),
            Self::Matrices { evaluations } => write!(f, "matrices:{evaluations}"),
        }
    }
}

/// Parses the [`Display`](fmt::Display) form, and `build`, `decided` and `matrices` for one evaluation.
impl FromStr for FormChoice {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let expected = "`rules`, `build`, `build:<n ≥ 1>`, `decided`, `decided:<n ≥ 1>`, `matrices` or `matrices:<n ≥ 1>`";
        let count = |prefix: &str| {
            s.strip_prefix(prefix)
                .and_then(|n| n.parse::<u64>().ok())
                .filter(|&n| n >= 1)
        };
        match s {
            "machine" => Ok(Self::Machine),
            "rules" => Ok(Self::Rules),
            "build" => Ok(Self::Build { evaluations: 1 }),
            "decided" => Ok(Self::BuildDecided { evaluations: 1 }),
            "matrices" => Ok(Self::Matrices { evaluations: 1 }),
            _ => match (count("build:"), count("decided:"), count("matrices:")) {
                (Some(evaluations), _, _) => Ok(Self::Build { evaluations }),
                (_, Some(evaluations), _) => Ok(Self::BuildDecided { evaluations }),
                (_, _, Some(evaluations)) => Ok(Self::Matrices { evaluations }),
                _ => unknown("form choice", s, expected),
            },
        }
    }
}

/// Prints `machine`, `off` or the modelled seconds per thread.
impl fmt::Display for WorkPerThread {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Machine => f.write_str("machine"),
            Self::Off => f.write_str("off"),
            Self::Seconds(seconds) => write!(f, "{seconds}"),
        }
    }
}

/// Parses the [`Display`](fmt::Display) form: `machine`, `off`, or positive and finite modelled
/// seconds per thread (Helmholtz CH4.7b2d1).
impl FromStr for WorkPerThread {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "machine" => Ok(Self::Machine),
            "off" => Ok(Self::Off),
            t => t
                .parse::<f64>()
                .ok()
                .filter(|w| *w > 0.0 && w.is_finite())
                .map(Self::Seconds)
                .map_or_else(
                    || {
                        unknown(
                            "work per thread",
                            s,
                            "`machine`, `off` or positive seconds per thread",
                        )
                    },
                    Ok,
                ),
        }
    }
}

/// `kept`, or the factor F of [`WaveFloor::Below`] (`100`).
impl fmt::Display for WaveFloor {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Kept => f.write_str("kept"),
            Self::Below(factor) => write!(f, "{factor}"),
        }
    }
}

/// Parses `kept` or a factor F ≥ 1, the [`Display`](fmt::Display) form.
impl FromStr for WaveFloor {
    type Err = UnknownSetting;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        const EXPECTED: &str = "`kept` or a factor of at least 1";
        if s == "kept" {
            return Ok(Self::Kept);
        }
        match s.parse::<f64>() {
            Ok(factor) if factor.is_finite() && factor >= 1.0 => Ok(Self::Below(factor)),
            _ => unknown("waves' floor", s, EXPECTED),
        }
    }
}
