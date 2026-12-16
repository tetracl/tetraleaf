//! The dipoles' prices as the builder applies them (Helmholtz CH9.0c2b): `priced_near_costs` and
//! `priced_cost_model`, the costs the near rules and the cost model's weights (the work-weighted cut,
//! the assigned `Global` locals) read, scaled by `DipolePrices` of the source type under
//! `DipolePricing::Measured` (the class's measured ratios) and `Named`, and not under `Charges` (the
//! default) or with charges alone.

use tetraleaf_exec::helmholtz::{
    Degrees, DipolePrices, DipolePricing, HelmholtzFmmBuilder, SourceType, Wavenumber,
    WavenumberKind,
};

use tetraleaf_exec::helmholtz::rules::{
    HELMHOLTZ_COSTS_NEON, HELMHOLTZ_COSTS_X86, V_COSTS_NEON, V_COSTS_X86, WX_COSTS_NEON,
    WX_COSTS_X86, dipole_prices_for,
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
            let b = builder(SourceType::Charges, gradients).tune(|t| t.dipole_prices(pricing));
            assert_eq!(
                b.priced_near_costs(Isa::Neon),
                (V_COSTS_NEON, WX_COSTS_NEON)
            );
            assert_eq!(b.priced_cost_model(Isa::Avx512), HELMHOLTZ_COSTS_X86);
        }
        for sources in [SourceType::Dipoles, SourceType::ChargesAndDipoles] {
            // Charges: the class's costs.
            let b = builder(sources, gradients).tune(|t| t.dipole_prices(DipolePricing::Charges));
            assert_eq!(
                b.priced_near_costs(Isa::Neon),
                (V_COSTS_NEON, WX_COSTS_NEON)
            );
            assert_eq!(b.priced_cost_model(Isa::Neon), HELMHOLTZ_COSTS_NEON);
            // Named: scaled by the source type.
            let b =
                builder(sources, gradients).tune(|t| t.dipole_prices(DipolePricing::Named(named)));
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
            // The default is Charges.
            let b = builder(sources, gradients);
            assert_eq!(
                b.priced_near_costs(Isa::Neon),
                (V_COSTS_NEON, WX_COSTS_NEON)
            );
            assert_eq!(b.priced_cost_model(Isa::Avx512), HELMHOLTZ_COSTS_X86);
            // Measured: the class's ratios on every class.
            let b = builder(sources, gradients).tune(|t| t.dipole_prices(DipolePricing::Measured));
            for (isa, v, wx, costs) in [
                (Isa::Neon, V_COSTS_NEON, WX_COSTS_NEON, HELMHOLTZ_COSTS_NEON),
                (Isa::Avx512, V_COSTS_X86, WX_COSTS_X86, HELMHOLTZ_COSTS_X86),
            ] {
                let prices = dipole_prices_for(WavenumberKind::Real, isa);
                assert_eq!(
                    b.priced_near_costs(isa),
                    (prices.v_costs(v, sources), prices.wx_costs(wx, sources)),
                    "{isa}"
                );
                assert_eq!(
                    b.priced_cost_model(isa),
                    prices.helmholtz_costs(costs, sources, gradients),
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
    use tetraleaf_exec::helmholtz::rules::wx_crossovers;
    let neon = dipole_prices_for(WavenumberKind::Real, Isa::Neon);
    assert_eq!(neon.p2l, neon.p2p);
    let b = builder(SourceType::Dipoles, true).tune(|t| t.dipole_prices(DipolePricing::Measured));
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
