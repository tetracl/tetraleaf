//! The dipoles' prices as the builder applies them (Helmholtz CH9.0c2b): `priced_near_costs` and
//! `priced_cost_model`, the costs the near rules and the cost model's weights (the work-weighted cut,
//! the assigned `Global` locals) read, scaled by `DipolePrices` of the source type under
//! `DipolePricing::Measured` (the class's adopted ratios: NEON's, none on x86), `Named` and not under
//! `Charges` or with charges alone.

use tetraleaf_exec::helmholtz::{
    Degrees, DipolePrices, DipolePricing, HELMHOLTZ_COSTS_NEON, HELMHOLTZ_COSTS_X86,
    HelmholtzFmmBuilder, SourceType, V_COSTS_NEON, V_COSTS_X86, WX_COSTS_NEON, WX_COSTS_X86,
    Wavenumber, WavenumberKind, adopted_dipole_prices, dipole_prices_for,
};
use tetraleaf_exec::operator::Isa;

fn builder(sources: SourceType, gradients: bool) -> HelmholtzFmmBuilder {
    HelmholtzFmmBuilder::new(
        Wavenumber::new(20.0, 0.0).unwrap(),
        Degrees::Tolerance(1e-6),
    )
    .sources(sources)
    .gradients(gradients)
}

#[test]
fn the_builder_prices_dipoles_by_the_source_type() {
    let named = DipolePrices {
        p2p: 1.5,
        p2p_potential: 1.25,
        p2m: 4.0,
        p2l: 2.0,
    };
    for gradients in [false, true] {
        // Charges alone: the class's costs, whatever the pricing.
        for pricing in [
            DipolePricing::Measured,
            DipolePricing::Charges,
            DipolePricing::Named(named),
        ] {
            let b = builder(SourceType::Charges, gradients).dipole_prices(pricing);
            assert_eq!(
                b.priced_near_costs(Isa::Neon),
                (V_COSTS_NEON, WX_COSTS_NEON)
            );
            assert_eq!(b.priced_cost_model(Isa::Avx512), HELMHOLTZ_COSTS_X86);
        }
        for sources in [SourceType::Dipoles, SourceType::ChargesAndDipoles] {
            // Charges: the class's costs.
            let b = builder(sources, gradients).dipole_prices(DipolePricing::Charges);
            assert_eq!(
                b.priced_near_costs(Isa::Neon),
                (V_COSTS_NEON, WX_COSTS_NEON)
            );
            assert_eq!(b.priced_cost_model(Isa::Neon), HELMHOLTZ_COSTS_NEON);
            // Named: scaled by the source type.
            let b = builder(sources, gradients).dipole_prices(DipolePricing::Named(named));
            assert_eq!(
                b.priced_near_costs(Isa::Avx512),
                (
                    named.v_costs(V_COSTS_X86, sources),
                    named.wx_costs(WX_COSTS_X86, sources)
                )
            );
            assert_eq!(
                b.priced_cost_model(Isa::Avx512),
                named.helmholtz_costs(HELMHOLTZ_COSTS_X86, sources, gradients)
            );
            // Measured (the default): NEON's adopted ratios, the charges' costs on x86.
            let b = builder(sources, gradients);
            let neon = dipole_prices_for(WavenumberKind::Real, Isa::Neon);
            assert_eq!(
                adopted_dipole_prices(WavenumberKind::Real, Isa::Neon),
                Some(neon)
            );
            assert_eq!(
                b.priced_cost_model(Isa::Neon),
                neon.helmholtz_costs(HELMHOLTZ_COSTS_NEON, sources, gradients)
            );
            assert_eq!(
                b.priced_near_costs(Isa::Neon),
                (
                    neon.v_costs(V_COSTS_NEON, sources),
                    neon.wx_costs(WX_COSTS_NEON, sources)
                )
            );
            for isa in [Isa::Avx512, Isa::Avx2] {
                assert_eq!(
                    b.priced_near_costs(isa),
                    builder(sources, gradients)
                        .dipole_prices(DipolePricing::Charges)
                        .priced_near_costs(isa),
                    "{isa}"
                );
                assert_eq!(
                    b.priced_cost_model(isa),
                    builder(sources, gradients)
                        .dipole_prices(DipolePricing::Charges)
                        .priced_cost_model(isa),
                    "{isa}"
                );
            }
        }
    }
}

/// With P2L priced as P2P (the measured classes' unmeasured P2L), the X rule's crossover is the
/// charges' and W's is divided by the P2P's factor.
#[test]
fn the_unmeasured_p2l_leaves_the_x_rule() {
    use tetraleaf_exec::helmholtz::wx_crossovers;
    let neon = dipole_prices_for(WavenumberKind::Real, Isa::Neon);
    assert_eq!(neon.p2l, neon.p2p);
    let b = builder(SourceType::Dipoles, true);
    let (v, wx) = b.priced_near_costs(Isa::Neon);
    for p in [7usize, 15, 26] {
        let [w, x] = wx_crossovers(&wx, &v, p);
        let [w0, x0] = wx_crossovers(&WX_COSTS_NEON, &V_COSTS_NEON, p);
        assert!((x - x0).abs() <= 1e-12 * x0, "p = {p}: X {x} against {x0}");
        assert!(
            (w - w0 / neon.p2p).abs() <= 1e-12 * w0,
            "p = {p}: W {w} against {w0}"
        );
    }
}
