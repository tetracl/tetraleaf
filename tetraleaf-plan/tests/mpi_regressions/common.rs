//! The settings and points the scenarios share: the multipole routings (the narrow forwarding tree,
//! the default, the caps, the shared buffers, `Direct`) and the seeded cube and Plummer sphere.

use super::*;

/// The forwarding tree at its narrowest (Phase 5S T8s): a fan-out of 2, so that boxes with
/// three readers or more are forwarded at 4–8 ranks, and made-up nodes of two ranks each,
/// so that the node split runs. With this rank's node.
pub fn narrow_tree<C: Communicator>(comm: &C) -> ExchangeOptions {
    ExchangeOptions {
        routing: MultipoleRouting::Tree { fan_out: 2 },
        node: comm.rank() as usize / 2,
        top_cap: TopCap::default(),
        multipole_buffers: MultipoleBuffers::PerLevel,
        zero_levels: 0,
    }
}

/// The default routing with this rank as its own node, as `Evaluator::new` builds it.
pub fn default_routing<C: Communicator>(comm: &C) -> ExchangeOptions {
    ExchangeOptions::default_for(comm.rank() as usize)
}

/// `options` with the replicated top's cap `top_cap` (Helmholtz CH8.1b).
pub fn capped(options: ExchangeOptions, top_cap: TopCap) -> ExchangeOptions {
    ExchangeOptions { top_cap, ..options }
}

/// `options` with the multipole exchange's buffers shared between the levels (Helmholtz
/// CH8.8).
pub fn shared(options: ExchangeOptions) -> ExchangeOptions {
    ExchangeOptions {
        multipole_buffers: MultipoleBuffers::Shared,
        ..options
    }
}

/// `options` with the levels 0..`zero_levels` zero levels (Helmholtz CH2.3e).
pub fn zeroed(options: ExchangeOptions, zero_levels: usize) -> ExchangeOptions {
    ExchangeOptions {
        zero_levels,
        ..options
    }
}

/// The direct multipole exchange (the tree's oracle), every rank a node of its own.
pub fn direct_routing() -> ExchangeOptions {
    ExchangeOptions {
        routing: MultipoleRouting::Direct,
        node: 0,
        top_cap: TopCap::default(),
        multipole_buffers: MultipoleBuffers::PerLevel,
        zero_levels: 0,
    }
}

/// A point in [0, 1)³ from `i` and `k`, the same on every rank.
fn hashed_unit(i: usize, k: u64) -> f64 {
    let hash = (i as u64 ^ k.wrapping_mul(0x5851_f42d_4c95_7f2d))
        .wrapping_mul(0x9e37_79b9_7f4a_7c15)
        .rotate_left(29)
        .wrapping_mul(0xbf58_476d_1ce4_e5b9);
    (hash >> 11) as f64 / (1u64 << 53) as f64
}

/// `n` points of the unit cube, uniform, the i-th from its index.
pub fn cube(range: Range<usize>) -> Vec<[f64; 3]> {
    range
        .map(|i| [hashed_unit(i, 1), hashed_unit(i, 2), hashed_unit(i, 3)])
        .collect()
}

/// Points of a Plummer sphere of scale 0.05 at the centre of the unit cube (radii cut at
/// 0.45), the i-th from its index.
pub fn plummer(range: Range<usize>) -> Vec<[f64; 3]> {
    range
        .map(|i| {
            let mass = hashed_unit(i, 4).max(1e-9);
            let radius = (0.05 / (mass.powf(-2.0 / 3.0) - 1.0).max(1e-12).sqrt()).min(0.45);
            let cos = 2.0 * hashed_unit(i, 5) - 1.0;
            let sin = (1.0 - cos * cos).sqrt();
            let phi = std::f64::consts::TAU * hashed_unit(i, 6);
            [
                0.5 + radius * sin * phi.cos(),
                0.5 + radius * sin * phi.sin(),
                0.5 + radius * cos,
            ]
        })
        .collect()
}
