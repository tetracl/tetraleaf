//! The arrays of the RCR translations of [`HelmholtzTables`] for a device (Helmholtz CH7.1a;
//! docs/design/helmholtz-fmm-proposal.md §6.5, "Rotation and coaxial kernels"): read-only
//! views of what [`m2m`](HelmholtzTables::m2m), [`l2l`](HelmholtzTables::l2l) and
//! [`m2l`](HelmholtzTables::m2l) apply, so that `tetraleaf-kernels`' `helmholtz_rcr` uploads
//! the tables' own values (it does not depend on this crate; `tetraleaf-exec` hands them over).
//! Nothing here builds, converts or applies a table.
//!
//! # What an application reads
//!
//! Each application is the module's three steps ("Application" in the [parent](super)) with
//! one shift's arrays:
//!
//! | Operator | Coaxial step ([`coaxial`](HelmholtzTables::coaxial)) | Blocks | Azimuth |
//! | --- | --- | --- | --- |
//! | M2M into level l from child o | [`RcrStep::M2m`]`(l)` | [`pair_blocks`](HelmholtzTables::pair_blocks)`(l, key)` | [`octant_geometry`](HelmholtzTables::octant_geometry)`(o, false)` |
//! | L2L into child o on level l | [`RcrStep::L2l`]`(l)` | [`pair_blocks`](HelmholtzTables::pair_blocks)`(l − 1, key)` | [`octant_geometry`](HelmholtzTables::octant_geometry)`(o, true)` |
//! | M2L on level l at offset d | [`RcrStep::M2l`]`(l, distance)` | [`m2l_blocks`](HelmholtzTables::m2l_blocks)`(l, angle)`, or formed per call | [`m2l_geometry`](HelmholtzTables::m2l_geometry)`(d)` |
//!
//! The key, the distance and the angle are those of the geometry ([`ShiftGeometry`]). A block
//! set holds the y-blocks of `tetraleaf_math::orthonormal::rotation` in its compact layout
//! (degree n at `compact_offset(n)`: the (n + 1)² cosine-half values over the slots m ≥ 0,
//! then the n² sine-half values over m < 0, row-major), at a degree at least the step's; a
//! level without stored M2L blocks forms them per call with `y_blocks` at the degree
//! max(p_in, p_out) from [`m2l_angle`](HelmholtzTables::m2l_angle), as the application does.
//! `tests/helmholtz/device_arrays.rs` restates the application from these arrays and gets
//! the tables' bits.

use super::{HelmholtzTables, RealScalar, Shift};

/// One coaxial step of [`HelmholtzTables`], by the operator and level it serves (the
/// [module documentation](self)).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum RcrStep {
    /// M2M from level l + 1 into level l (the parent's level).
    M2m(usize),
    /// L2L from level l − 1 into level l (the child's level, l ≥ 1).
    L2l(usize),
    /// M2L on level l at the distance key (below [`HelmholtzTables::m2l_distances`]).
    M2l(usize, usize),
}

/// The coefficients of one coaxial step, as the application reads them: per order
/// m = 0..=min(p_in, p_out) a block of rows n′ = m..=p_out by columns n = m..=p_in, row-major,
/// from `starts[m]`; the real parts and the imaginary parts at the same positions (`im`
/// empty for a real step: real k's M2M and L2L, and every step of Yukawa).
#[derive(Clone, Copy, Debug)]
pub struct CoaxialArrays<'a, T> {
    /// The input degree p_in.
    pub p_in: usize,
    /// The output degree p_out.
    pub p_out: usize,
    /// The start of each order's block.
    pub starts: &'a [usize],
    /// The real parts.
    pub re: &'a [T],
    /// The imaginary parts, or none for a real step.
    pub im: &'a [T],
}

/// The geometry of one shift: its rotation to +z and the keys of its arrays.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ShiftGeometry<T> {
    /// cos φ of the azimuth (1 on the axis).
    pub cos_phi: T,
    /// sin φ of the azimuth (0 on the axis).
    pub sin_phi: T,
    /// The key of the block set: for M2M and L2L that of [`HelmholtzTables::pair_blocks`]
    /// (0 or 1), for M2L the polar-angle key of [`HelmholtzTables::m2l_blocks`].
    pub blocks: usize,
    /// The distance key of the coaxial step: 0 for M2M and L2L (one step per level pair),
    /// for M2L that of [`RcrStep::M2l`].
    pub step: usize,
}

impl<T: RealScalar> HelmholtzTables<T> {
    /// The coefficients of a coaxial step ([`CoaxialArrays`]).
    ///
    /// # Panics
    ///
    /// If the level has no such step: M2M into the finest level or L2L into level 0, tables
    /// built without translations or without the level pair's (`TableChoice::translation_levels`,
    /// Helmholtz CH8.3), a level without M2L tables, or a distance key out of range.
    pub fn coaxial(&self, step: RcrStep) -> CoaxialArrays<'_, T> {
        let shift: &Shift<T> = match step {
            RcrStep::M2m(l) => self.levels[l].up.as_deref().expect(
                "M2M into the finest level, or tables without the level pair's translations",
            ),
            RcrStep::L2l(l) => {
                assert!(l > 0, "L2L into level 0");
                self.levels[l - 1]
                    .down
                    .as_deref()
                    .expect("L2L from a parent level of tables with the level pair's translations")
            }
            RcrStep::M2l(l, distance) => {
                let tables = &self.levels[l].m2l;
                assert!(!tables.is_empty(), "no M2L tables built on level {l}");
                &tables[distance]
            }
        };
        let (re, im) = shift.parts();
        CoaxialArrays {
            p_in: shift.p_in,
            p_out: shift.p_out,
            starts: &shift.starts,
            re,
            im,
        }
    }

    /// The geometry of the M2M shift −s_o of child octant `o`, or with `l2l` of the L2L shift
    /// s_o: the opposite azimuth (cos φ and sin φ negated) and the other polar-angle key, as
    /// [`l2l`](Self::l2l) takes them.
    ///
    /// # Panics
    ///
    /// If o ≥ 8.
    pub fn octant_geometry(&self, o: usize, l2l: bool) -> ShiftGeometry<T> {
        let (azimuth, key) = self.octants[o];
        if l2l {
            ShiftGeometry {
                cos_phi: -azimuth.cos,
                sin_phi: -azimuth.sin,
                blocks: 1 - key,
                step: 0,
            }
        } else {
            ShiftGeometry {
                cos_phi: azimuth.cos,
                sin_phi: azimuth.sin,
                blocks: key,
                step: 0,
            }
        }
    }

    /// The y-blocks of the octant polar angle `key` (0: cos θ = 1/√3, 1: −1/√3) stored on
    /// `level` for the translations between it and level + 1, at degree max(q_l, p_{l+1}):
    /// M2M into `level` and L2L out of it read them.
    ///
    /// # Panics
    ///
    /// If `level` is the finest or key ≥ 2.
    pub fn pair_blocks(&self, level: usize, key: usize) -> &[T] {
        let blocks = &self.levels[level].pair_blocks[key][..];
        assert!(
            !blocks.is_empty(),
            "no octant blocks on level {level}: the finest level, or no translations"
        );
        blocks
    }

    /// The geometry of the M2L shift at the V-list offset index `d`: its azimuth, its
    /// polar-angle key and its distance key.
    ///
    /// # Panics
    ///
    /// If d ≥ 316.
    pub fn m2l_geometry(&self, d: usize) -> ShiftGeometry<T> {
        let keys = self.offsets[d];
        ShiftGeometry {
            cos_phi: keys.azimuth.cos,
            sin_phi: keys.azimuth.sin,
            blocks: keys.angle,
            step: keys.distance,
        }
    }

    /// (cos θ, sin θ) of the M2L polar-angle key `angle`, from which a level without stored
    /// blocks forms them per call.
    ///
    /// # Panics
    ///
    /// If `angle` is not below [`m2l_polar_angles`](Self::m2l_polar_angles).
    pub fn m2l_angle(&self, angle: usize) -> (T, T) {
        self.m2l_angles[angle]
    }

    /// The stored M2L y-blocks of `level` at the polar-angle key `angle`, at degree q_l, or
    /// `None` where the level forms them per call (the [module documentation](self)).
    ///
    /// # Panics
    ///
    /// If `angle` is not below [`m2l_polar_angles`](Self::m2l_polar_angles) on a level with
    /// stored blocks.
    pub fn m2l_blocks(&self, level: usize, angle: usize) -> Option<&[T]> {
        self.levels[level]
            .m2l_blocks
            .as_ref()
            .map(|blocks| &blocks[angle][..])
    }
}
