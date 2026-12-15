//! Declares `cfg(tetraleaf_unoptimized)` and sets it where cargo builds the package at opt-level 0
//! (Helmholtz CHA.16). No library code reads it: tests use it to leave their slowest cases to the
//! optimised runs (CI's and Kathleen's at opt-level 1), naming each case they leave out.

fn main() {
    println!("cargo::rustc-check-cfg=cfg(tetraleaf_unoptimized)");
    println!("cargo::rerun-if-changed=build.rs");
    if std::env::var("OPT_LEVEL").as_deref() == Ok("0") {
        println!("cargo::rustc-cfg=tetraleaf_unoptimized");
    }
}
