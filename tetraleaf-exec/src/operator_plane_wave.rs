//! The plane-wave M2L level call (Phase 6 T13, C6.5; CONVENTIONS §3.14), a private part
//! of the [`operator`](super) module: its kernels, scratch and arithmetic ([module
//! documentation](super#the-plane-wave-m2l)); its traversal is the shared
//! `driver::plane` (Helmholtz CHA.6a).

use tetraleaf_simd::{Isa, IsaUnavailable, SimdScalar, WaveBlock, WaveKernel, WaveTables};
use tetraleaf_tables::PlaneWaveTables;
use tetraleaf_tables::plane_wave::{CHILDREN, Direction, MergeGeometry, SLOTS};

use super::{Kernels, Scratch};
use crate::driver::plane::{Part, PlaneKernel, Slots};

/// The plane-wave kernels of an operator: the vector kernels on the ISA of the P2P
/// choice (the scalar path for the reference) and the tables of their Fourier passes in
/// their layout.
#[derive(Clone, Debug)]
pub(crate) struct PlaneWaveKernel<T: SimdScalar> {
    pub(crate) kernel: WaveKernel<T>,
    tables: WaveTables<T>,
}

impl<T: SimdScalar> PlaneWaveKernel<T> {
    /// The kernels of `tables` on `isa`.
    pub(crate) fn new(tables: &PlaneWaveTables<T>, isa: Isa) -> Result<Self, IsaUnavailable> {
        let blocks: Vec<WaveBlock> = tables
            .blocks()
            .iter()
            .map(|b| WaveBlock {
                start: b.start,
                len: b.len,
                modes: b.modes,
                mode_start: b.mode_start,
                trig: b.trig,
            })
            .collect();
        let kernel = WaveKernel::new(isa)?;
        Ok(Self {
            tables: kernel.tables(&blocks, tables.cos(), tables.sin()),
            kernel,
        })
    }
}

/// The scratch of one thread's plane-wave work: a box's frame coefficients and modes
/// (outgoing), a parent's slots (the traversal's), offset lists, accumulators and children's
/// incoming waves, a child's sums and frame local (incoming), and the work buffer of the
/// λ-power steps. Sized at construction: (2 a + 32) H + 2 (p + 1)² + 8 F + w values and
/// 3 · 216 + a indices, with a the most accumulators of a direction, F the modes of all the λ
/// nodes and w = 4 (p + 1) s (`PlaneWaveTables::work_len`).
#[derive(Clone, Debug)]
pub(crate) struct PlaneScratch<T> {
    rotated: Vec<T>,
    modes: Vec<T>,
    slots: Slots,
    wave_offsets: Vec<usize>,
    shift_offsets: Vec<usize>,
    acc_offsets: Vec<usize>,
    accs: Vec<T>,
    incoming: Vec<T>,
    sums: Vec<T>,
    frame: Vec<T>,
    work: Vec<T>,
}

impl<T: SimdScalar> PlaneScratch<T> {
    /// Its bytes: the values, the offset lists' capacity and the slots.
    pub(crate) fn bytes(&self) -> usize {
        let values = self.rotated.len()
            + self.modes.len()
            + self.accs.len()
            + self.incoming.len()
            + self.sums.len()
            + self.frame.len()
            + self.work.len();
        let indices = self.wave_offsets.capacity()
            + self.shift_offsets.capacity()
            + self.acc_offsets.capacity();
        values * size_of::<T>() + indices * size_of::<usize>() + self.slots.bytes()
    }

    /// The scratch of `tables`.
    pub(crate) fn new(tables: &PlaneWaveTables<T>) -> Self {
        let (n, w, a) = (
            (tables.p() + 1).pow(2),
            tables.wave_len(),
            tables.geometry().max_accumulators(),
        );
        Self {
            rotated: vec![T::zero(); n],
            modes: vec![T::zero(); 4 * tables.mode_count()],
            slots: Slots::new(a),
            wave_offsets: Vec::with_capacity(SLOTS),
            shift_offsets: Vec::with_capacity(SLOTS),
            acc_offsets: Vec::with_capacity(a),
            accs: vec![T::zero(); a * w],
            incoming: vec![T::zero(); 2 * CHILDREN * w],
            sums: vec![T::zero(); 4 * tables.mode_count()],
            frame: vec![T::zero(); n],
            work: vec![T::zero(); tables.work_len()],
        }
    }
}

impl<T: SimdScalar> Kernels<T> {
    /// The plane-wave tables and kernels, under `PlaneWave`.
    #[inline]
    pub(crate) fn plane_waves(&self) -> Option<(&PlaneWaveTables<T>, &PlaneWaveKernel<T>)> {
        self.tables.plane_waves().zip(self.waves.as_ref())
    }

    /// The waves of `frame` of vector v of box `b`'s multipole (`multipole`, (p + 1)²
    /// values) into `out`, 4H values: the up waves, then the down waves.
    #[inline]
    pub(crate) fn plane_outgoing(
        &self,
        frame: usize,
        multipole: &[T],
        out: &mut [T],
        scratch: &mut Scratch<T>,
    ) {
        let (tables, waves) = self.plane_waves().expect("PlaneWave tables");
        let plane = scratch.plane.as_mut().expect("PlaneWave scratch");
        let rotated: &[T] = if frame == 0 {
            multipole
        } else {
            tables.rotate_multipole(frame, multipole, &mut plane.rotated);
            &plane.rotated
        };
        tables.outgoing_modes(rotated, &mut plane.modes, &mut plane.work);
        let (up, down) = out.split_at_mut(tables.wave_len());
        waves.kernel.waves(&waves.tables, &plane.modes, up, down);
    }
}

/// One pass (vector `v`, `frame`) of a plane-wave level call: the arithmetic the traversal
/// (`driver::plane`) calls per parent, on `waves`, the waves of `frame` of every box of the
/// level (4H values per box: up, then down).
pub(crate) struct PlanePass<'a, T: SimdScalar> {
    /// The plane-wave tables.
    tables: &'a PlaneWaveTables<T>,
    /// The vector kernels and their tables.
    waves_kernel: &'a PlaneWaveKernel<T>,
    /// The values of one vector's local, (p + 1)².
    n: usize,
    /// The pass's frame.
    frame: usize,
    /// The pass's vector.
    v: usize,
    /// The waves of `frame` of every box of the level.
    waves: &'a [T],
}

impl<'a, T: SimdScalar> PlanePass<'a, T> {
    /// The pass of vector `v` and `frame` over `waves` with the tables and kernels of
    /// `kernels`, resolved once.
    pub(crate) fn new(kernels: &'a Kernels<T>, (frame, v): (usize, usize), waves: &'a [T]) -> Self {
        let (tables, waves_kernel) = kernels.plane_waves().expect("PlaneWave tables");
        Self {
            tables,
            waves_kernel,
            n: (kernels.p + 1).pow(2),
            frame,
            v,
            waves,
        }
    }
}

/// Per direction of the frame, every accumulator over its slots present by
/// `WaveKernel::merge` (from zero), each child's accumulators by `WaveKernel::gather`, each
/// child's local by `WaveKernel::sums` and the tables' conversions.
impl<T: SimdScalar> PlaneKernel<T> for PlanePass<'_, T> {
    type Scratch = Scratch<T>;
    type Plane = PlaneScratch<T>;
    type Mark = ();

    #[inline]
    fn plane<'s>(&self, scratch: &'s mut Scratch<T>) -> &'s mut PlaneScratch<T> {
        scratch.plane.as_mut().expect("PlaneWave scratch")
    }

    #[inline]
    fn slots(plane: &mut PlaneScratch<T>) -> &mut Slots {
        &mut plane.slots
    }

    #[inline]
    fn geometry(&self) -> &MergeGeometry {
        self.tables.geometry()
    }

    #[inline]
    fn frame(&self) -> usize {
        self.frame
    }

    #[inline]
    fn merge_source(
        &self,
        (direction, half): (Direction, usize),
        (_, first): (usize, bool),
        (slot, source): (u8, u32),
        plane: &mut PlaneScratch<T>,
    ) {
        let tables = self.tables;
        if first {
            plane.wave_offsets.clear();
            plane.shift_offsets.clear();
        }
        plane
            .wave_offsets
            .push((2 * source as usize + half) * tables.wave_len());
        plane.shift_offsets.push(
            tables
                .source_shift_offset(direction, slot as usize)
                .expect("a slot of an accumulator has a shift"),
        );
    }

    #[inline]
    fn merge_end(&self, _: Direction, a: usize, plane: &mut PlaneScratch<T>) {
        let (tables, kernels) = (self.tables, self.waves_kernel);
        let w = tables.wave_len();
        let acc = &mut plane.accs[a * w..(a + 1) * w];
        acc.fill(T::zero());
        kernels.kernel.merge(
            acc,
            self.waves,
            &plane.wave_offsets,
            tables.source_shifts(),
            &plane.shift_offsets,
        );
    }

    #[inline]
    fn gather_accumulator(
        &self,
        _: (usize, usize),
        (a, first): (usize, bool),
        plane: &mut PlaneScratch<T>,
    ) {
        if first {
            plane.acc_offsets.clear();
        }
        plane.acc_offsets.push(a * self.tables.wave_len());
    }

    #[inline]
    fn gather_end(
        &self,
        (direction, half): (Direction, usize),
        o: usize,
        plane: &mut PlaneScratch<T>,
    ) {
        let (tables, kernels) = (self.tables, self.waves_kernel);
        let w = tables.wave_len();
        let incoming = &mut plane.incoming[(2 * o + half) * w..(2 * o + half + 1) * w];
        kernels.kernel.gather(
            incoming,
            &plane.accs,
            &plane.acc_offsets,
            tables.child_shift(direction, o),
        );
    }

    /// The sums of its up and down waves (a half without waves zero), the local in the
    /// frame, and back into the box's frame.
    #[inline]
    fn convert(&self, o: usize, has: [bool; 2], local: &mut [T], plane: &mut PlaneScratch<T>) {
        let (tables, kernels) = (self.tables, self.waves_kernel);
        let (w, n) = (tables.wave_len(), self.n);
        let incoming = &mut plane.incoming[2 * o * w..(2 * o + 2) * w];
        for (half, &has) in has.iter().enumerate() {
            if !has {
                incoming[half * w..(half + 1) * w].fill(T::zero());
            }
        }
        let (up, down) = incoming.split_at(w);
        kernels
            .kernel
            .sums(&kernels.tables, up, down, &mut plane.sums);
        tables.local_from_sums(&plane.sums, &mut plane.frame);
        let at = self.v * n;
        tables.add_local_from_frame(self.frame, &plane.frame, &mut local[at..at + n]);
    }

    #[inline]
    fn mark(&self) {}

    #[inline]
    fn split(&self, _: Part, _: (), _: &mut PlaneScratch<T>) {}
}
