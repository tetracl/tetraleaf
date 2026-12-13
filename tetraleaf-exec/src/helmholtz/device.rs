//! The Helmholtz device operator (Helmholtz CH7.2a; feature `gpu`): the skeleton of the device
//! path of the [Helmholtz FMM](super::fmm), on which the device kernels of H7 run (CH7.2c's
//! P2P, CH7.3's leaf operators, CH7.1's and CH7.4's translations). Proposal §6.5; the plan to
//! H9.G, decisions 7 and 11 (docs/helmholtz/roadmap.md). Laplace's device operator,
//! [`crate::device`], is its model; nothing of it changes.
//!
//! # Precision and backends
//!
//! f64 only, on the CPU runtime and CUDA (proposal §6.5, amended at the plan of 2026-12-12):
//! [`HelmholtzFmmBuilder::build`](super::fmm::HelmholtzFmmBuilder::build) refuses f32 with a
//! device backend and refuses Metal, which has no f64, before any table is built, agreed in
//! step 1 ([`HelmholtzFmmError::DevicePrecision`](super::fmm::HelmholtzFmmError::DevicePrecision)).
//! The f32 contracts are the roadmap's CH7.7.
//!
//! # Placement per kind
//!
//! Every operator kind runs on the host path unless its device kernel exists: the wrapped
//! [`HelmholtzOperator`] runs it, on the same data, in the same order, so a kind on the host
//! gives the host FMM's bits. In CH7.2a every kind is on the host
//! ([`HelmholtzFmm::placement`](super::fmm::HelmholtzFmm::placement)).
//!
//! # Residency
//!
//! | Data | On the device | Uploaded | Downloaded |
//! | --- | --- | --- | --- |
//! | source store | every leaf of the numbering, the `LeafStore` layout (CONVENTIONS §3.13, §3.15) | the local leaves every evaluation (coordinates and strengths); on several ranks the ghost tail at `HostData::ReceivedSources` | never |
//! | target input | the `LeafStore` layout | once at build | never |
//! | target output | the `LeafStore` layout | by host-fallback calls of L2P, M2P and P2P | once per evaluation, and by host-fallback calls |
//! | multipoles, locals | not on the device: the evaluator's host stores | never | never |
//!
//! The multipoles and locals stay in the evaluator's host stores until a kind that writes or
//! reads them runs on the device (CH7.3's P2M is the first). So P2M, M2M, M2L, P2L and L2L
//! hand their batch to the host operator unchanged and move nothing, and on several ranks every
//! exchange but the sources' runs on the host stores as it does without a device; the source
//! exchange's ghost tail is uploaded when it arrives. Every M2L call reaches the host operator,
//! with no early return here: a level with the diagonal form's source signatures per node is a
//! collective over the node there (Helmholtz CH8.0c2a).
//!
//! A host-fallback call of L2P, M2P or P2P downloads its leaves' region of the device target
//! output into a host mirror (one sync), runs the host operator on the mirror, and uploads the
//! region; a call whose leaves hold no target value moves nothing. After the evaluator's stages
//! the device operator downloads the whole target output into the mirror, and the FMM's output
//! pass reads it there: the host output pass, unchanged.
//!
//! A host-fallback upload copies its region (`Device::write`), an allocation inside the level
//! call that the crate's rules otherwise forbid: the fallback is the skeleton's transitional
//! path, which the device kernels replace kind by kind. With [`Backend::Cpu`](crate::fmm::Backend::Cpu)
//! the FMM keeps its rayon pool, unlike Laplace's device path, since every kind but those on
//! the device runs on the host: the CPU runtime and the pool then share the cores.
//!
//! **Per evaluation**, with every kind on the host: one upload of (3 + w) N_s values (the
//! local source store, w strengths per source), one download of the target output, and per
//! level with targets one download and one upload for each of L2P, M2P and P2P; on several
//! ranks one upload of the ghost tail.
//!
//! # Device errors
//!
//! A device operation that fails keeps its error and every later device operation is skipped,
//! so every rank runs the stages to the end. The FMM agrees the error in one all-reduce after
//! the output's download: the rank that failed returns
//! `FmmError::Device` (as `HelmholtzFmmError::Build`), the others `HelmholtzFmmError::OtherRank`
//! (Laplace's decision 12 of Phase 4).
//! `HelmholtzFmm::inject_device_error` (doc-hidden) is the test hook.

use std::any::{Any, TypeId};
use std::ops::Range;

use mpi::traits::Equivalence;
use tetraleaf_kernels::{Device, DeviceBuffer, KernelError, movement};
use tetraleaf_plan::operator::{
    FmmOperator, FmmSizes, HostData, L2l, L2p, M2l, M2m, M2p, P2l, P2m, P2p,
};
use tetraleaf_plan::store::LeafStore;

use super::operator::HelmholtzOperator;
use crate::device::Counters;
use crate::fmm::{FmmError, OperatorKind, Placement};
use crate::operator::SimdScalar;

/// The transfers, launches and syncs of the Helmholtz device operator: of its build and of
/// the last evaluation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct HelmholtzDeviceCounters {
    /// Everything from opening the device to the end of the build.
    pub build: Counters,
    /// Everything from the local source store's upload (before the evaluator's `reset`) to
    /// the output's download of the last evaluation.
    pub evaluation: Counters,
}

/// The Helmholtz device operator as the FMM drives it, for any `T` of the FMM; only f64 has
/// one ([`driver`]).
pub(crate) trait HelmholtzDriver<T: SimdScalar>: FmmOperator<Value = T> + Send {
    /// The wrapped host operator.
    fn host(&self) -> &HelmholtzOperator<T>;
    /// Where `kind` runs.
    fn placement(&self, kind: OperatorKind) -> Placement;
    /// Allocates the device's stores once the evaluator exists, and uploads its copy of the
    /// target input after step 8: `source_counts` the points of every leaf of the source
    /// store's numbering, of which the first `local_sources` are local (the ghost tail after
    /// them); the source store's coordinates follow with every evaluation. No level call
    /// runs before it.
    ///
    /// # Errors
    ///
    /// [`FmmError::Device`] if an allocation or the upload fails.
    fn attach(
        &mut self,
        source_counts: &[usize],
        local_sources: usize,
        target_input: &LeafStore<T>,
    ) -> Result<(), FmmError>;
    /// Uploads the local leaves of the source store, `values` its values (the coordinates
    /// and the strengths of this evaluation), before the evaluator's stages.
    fn begin_evaluation(&mut self, values: Vec<T>);
    /// Downloads the target output of the evaluation into the host mirror, or returns the
    /// first error of the evaluation's device operations.
    fn read_output(&mut self) -> Result<(), KernelError>;
    /// The host mirror of the target output, every leaf in the `LeafStore` layout: after
    /// [`read_output`](Self::read_output), the evaluation's.
    fn output(&self) -> &[T];
    /// The transfers of the build and of the last evaluation.
    fn counters(&self) -> HelmholtzDeviceCounters;
    /// The test hook: the next evaluation fails on this rank at its download.
    fn inject_error(&mut self);
}

/// Why a level call finds the stores: the build attaches them before the evaluator runs.
const ATTACHED: &str = "the build attaches the stores before any call";

/// The device and the first error of its operations.
struct Link {
    device: Device,
    error: Option<KernelError>,
}

impl Link {
    /// Runs `op` on the device unless an earlier operation failed, and keeps its failure.
    fn run<R>(&mut self, op: impl FnOnce(&mut Device) -> Result<R, KernelError>) -> Option<R> {
        if self.error.is_some() {
            return None;
        }
        op(&mut self.device)
            .map_err(|error| self.error = Some(error))
            .ok()
    }

    /// [`run`](Self::run) at build, where a failure ends the build.
    fn build<R>(
        &mut self,
        op: impl FnOnce(&mut Device) -> Result<R, KernelError>,
    ) -> Result<R, FmmError> {
        self.run(op).ok_or_else(|| {
            FmmError::Device(
                self.error
                    .take()
                    .map_or_else(String::new, |error| error.to_string()),
            )
        })
    }
}

/// The value range of `leaves` in a store of `point_offsets` and `point_size`.
fn values_of(point_offsets: &[usize], point_size: usize, leaves: Range<usize>) -> Range<usize> {
    point_size * point_offsets[leaves.start]..point_size * point_offsets[leaves.end]
}

/// The device's stores and the host mirror of the target output, allocated by
/// [`HelmholtzDriver::attach`].
struct Stores {
    /// The source store, every leaf of the numbering.
    sources: DeviceBuffer<f64>,
    source_offsets: Vec<usize>,
    /// The local leaves of the source store (the ghost tail after them).
    local_sources: usize,
    /// The target input, which the device kernels of CH7.2c on read.
    #[expect(dead_code, reason = "read by the device P2P from Helmholtz CH7.2c on")]
    target_input: DeviceBuffer<f64>,
    target_output: DeviceBuffer<f64>,
    /// The host mirror of the target output: the host-fallback calls' and the output pass's.
    mirror: LeafStore<f64>,
}

/// The Helmholtz device operator in f64 ([module documentation](self)).
struct HelmholtzDevice {
    host: HelmholtzOperator<f64>,
    link: Link,
    placement: [Placement; OperatorKind::ALL.len()],
    /// `None` until [`HelmholtzDriver::attach`].
    stores: Option<Stores>,
    /// The counters when the device was opened.
    opened: Counters,
    build: Counters,
    /// The counters at the evaluation's start.
    start: Counters,
    evaluation: Counters,
    inject: bool,
}

impl HelmholtzDevice {
    /// The device operator of `host` on `device`, its stores not yet allocated.
    fn new(host: HelmholtzOperator<f64>, device: Device) -> Self {
        Self {
            host,
            opened: device.counters(),
            link: Link {
                device,
                error: None,
            },
            placement: [Placement::Host; OperatorKind::ALL.len()],
            stores: None,
            build: Counters::default(),
            start: Counters::default(),
            evaluation: Counters::default(),
            inject: false,
        }
    }

    /// Runs a host-fallback call of a leaf-output kind on `leaves`: the region of the device
    /// target output into the mirror, `call` on the mirror's region, the region back.
    fn on_output(
        &mut self,
        leaves: Range<usize>,
        call: impl FnOnce(&mut HelmholtzOperator<f64>, &mut LeafStore<f64>),
    ) {
        let stores = self.stores.as_mut().expect(ATTACHED);
        let size = stores.mirror.point_size();
        let values = values_of(stores.mirror.point_offsets(), size, leaves.clone());
        if !values.is_empty() {
            let mut region = stores.mirror.range_mut(leaves.clone());
            let output = stores.target_output.slice(values.clone());
            self.link.run(|d| d.download(output, region.as_mut_slice()));
        }
        call(&mut self.host, &mut stores.mirror);
        if !values.is_empty() {
            let region = stores.mirror.range(leaves);
            let output = stores.target_output.slice_mut(values);
            self.link.run(|d| d.write(output, region.as_slice()));
        }
    }
}

/// The counters between two readings.
fn counters_between(before: Counters, after: Counters) -> Counters {
    Counters {
        upload_bytes: after.upload_bytes - before.upload_bytes,
        uploads: after.uploads - before.uploads,
        download_bytes: after.download_bytes - before.download_bytes,
        downloads: after.downloads - before.downloads,
        launches: after.launches - before.launches,
        syncs: after.syncs - before.syncs,
        windows: after.windows - before.windows,
    }
}

impl FmmSizes for HelmholtzDevice {
    type Value = f64;

    fn multipole_size(&self, level: usize) -> usize {
        self.host.multipole_size(level)
    }

    fn local_size(&self, level: usize) -> usize {
        self.host.local_size(level)
    }

    fn source_point_size(&self) -> usize {
        self.host.source_point_size()
    }

    fn target_input_point_size(&self) -> usize {
        self.host.target_input_point_size()
    }

    fn target_output_point_size(&self) -> usize {
        self.host.target_output_point_size()
    }
}

impl FmmOperator for HelmholtzDevice {
    // The kinds that write the multipoles or locals: the host operator on the batch as given
    // (the expansions live in the evaluator's host stores; module documentation).
    fn p2m(&mut self, batch: P2m<'_, f64>) {
        self.host.p2m(batch);
    }

    fn m2m(&mut self, batch: M2m<'_, f64>) {
        self.host.m2m(batch);
    }

    fn m2l(&mut self, batch: M2l<'_, f64>) {
        // No early return: a level with source signatures per node is a collective there.
        self.host.m2l(batch);
    }

    fn p2l(&mut self, batch: P2l<'_, f64>) {
        self.host.p2l(batch);
    }

    fn l2l(&mut self, batch: L2l<'_, f64>) {
        self.host.l2l(batch);
    }

    // The kinds that add into the target output, which lives on the device.
    fn l2p(&mut self, batch: L2p<'_, f64>) {
        let leaves = batch.leaves.clone();
        self.on_output(leaves.clone(), |host, mirror| {
            host.l2p(L2p {
                target_output: mirror.range_mut(leaves),
                ..batch
            });
        });
    }

    fn m2p(&mut self, batch: M2p<'_, f64>) {
        let leaves = batch.leaves.clone();
        self.on_output(leaves.clone(), |host, mirror| {
            host.m2p(M2p {
                target_output: mirror.range_mut(leaves),
                ..batch
            });
        });
    }

    fn p2p(&mut self, batch: P2p<'_, f64>) {
        let leaves = batch.leaves.clone();
        self.on_output(leaves.clone(), |host, mirror| {
            host.p2p(P2p {
                target_output: mirror.range_mut(leaves),
                ..batch
            });
        });
    }

    fn host_data(&mut self, data: HostData<'_, f64>) {
        match data {
            HostData::Reset => {
                let stores = self.stores.as_mut().expect(ATTACHED);
                let output = stores.target_output.as_slice_mut();
                self.link.run(|d| movement::zero(d, output));
            }
            HostData::ReceivedSources { leaves, sources } => {
                let stores = self.stores.as_mut().expect(ATTACHED);
                let size = sources.point_size();
                let values = values_of(&stores.source_offsets, size, leaves.clone());
                if !values.is_empty() {
                    let ghosts = sources.range(leaves);
                    let slice = stores.sources.slice_mut(values);
                    self.link.run(|d| d.write(slice, ghosts.as_slice()));
                }
            }
            // The expansions live in the evaluator's host stores, and the source exchange
            // reads the host's source store, which the FMM keeps current.
            _ => {}
        }
    }
}

impl HelmholtzDriver<f64> for HelmholtzDevice {
    fn host(&self) -> &HelmholtzOperator<f64> {
        &self.host
    }

    fn placement(&self, kind: OperatorKind) -> Placement {
        self.placement[kind as usize]
    }

    fn attach(
        &mut self,
        source_counts: &[usize],
        local_sources: usize,
        target_input: &LeafStore<f64>,
    ) -> Result<(), FmmError> {
        assert!(self.stores.is_none(), "the stores are attached once");
        let source_size = self.host.source_point_size();
        let output_size = self.host.target_output_point_size();
        let source_store = LeafStore::<f64>::new(source_counts, source_size);
        let source_offsets = source_store.point_offsets().to_vec();
        drop(source_store);
        let ntargets = target_input.nleaves();
        let target_counts: Vec<usize> = (0..ntargets).map(|j| target_input.count(j)).collect();
        let mirror = LeafStore::<f64>::new(&target_counts, output_size);
        let nsources = source_size * source_offsets[source_counts.len()];
        let npoints = mirror.point_offsets()[ntargets];
        let input = target_input.range(0..ntargets);
        let sources = self.link.build(|d| d.alloc(nsources))?;
        let target_output = self.link.build(|d| d.alloc(output_size * npoints))?;
        let target_input = self.link.build(|d| d.upload(input.as_slice()))?;
        self.stores = Some(Stores {
            sources,
            source_offsets,
            local_sources,
            target_input,
            target_output,
            mirror,
        });
        self.build = counters_between(self.opened, self.link.device.counters());
        Ok(())
    }

    fn begin_evaluation(&mut self, values: Vec<f64>) {
        self.start = self.link.device.counters();
        let size = self.host.source_point_size();
        let stores = self.stores.as_mut().expect(ATTACHED);
        let local = values_of(&stores.source_offsets, size, 0..stores.local_sources);
        assert_eq!(values.len(), local.len(), "the local source store's values");
        if !local.is_empty() {
            let slice = stores.sources.slice_mut(local);
            self.link.run(|d| d.write_owned(slice, values));
        }
    }

    fn read_output(&mut self) -> Result<(), KernelError> {
        if std::mem::take(&mut self.inject) && self.link.error.is_none() {
            self.link.error = Some(KernelError::NoDevice {
                backend: self.link.device.info().backend,
                reason: "injected at the output's download (test hook)".to_owned(),
            });
        }
        let stores = self.stores.as_mut().expect(ATTACHED);
        let n = stores.mirror.nleaves();
        let mut all = stores.mirror.range_mut(0..n);
        let output = stores.target_output.as_slice();
        self.link.run(|d| d.download(output, all.as_mut_slice()));
        self.evaluation = counters_between(self.start, self.link.device.counters());
        match self.link.error.take() {
            Some(error) => Err(error),
            None => Ok(()),
        }
    }

    fn output(&self) -> &[f64] {
        let mirror = &self.stores.as_ref().expect(ATTACHED).mirror;
        mirror.range(0..mirror.nleaves()).as_slice()
    }

    fn counters(&self) -> HelmholtzDeviceCounters {
        HelmholtzDeviceCounters {
            build: self.build,
            evaluation: self.evaluation,
        }
    }

    fn inject_error(&mut self) {
        self.inject = true;
    }
}

/// `value` as the type `U` that it is: f64 is the one type with a device operator, and the
/// build has checked that `T` is it.
fn same_type<T: 'static, U: 'static>(value: T) -> U {
    *(Box::new(value) as Box<dyn Any>)
        .downcast::<U>()
        .unwrap_or_else(|_| panic!("the two types are one"))
}

/// Whether `T` is f64, the one precision of the Helmholtz device path.
pub(crate) fn is_f64<T: 'static>() -> bool {
    TypeId::of::<T>() == TypeId::of::<f64>()
}

/// The device operator of `host` on `device` for an FMM of `T`, which the build has checked
/// to be f64; its stores come with [`HelmholtzDriver::attach`].
///
/// # Panics
///
/// If `T` is not f64.
pub(crate) fn driver<T>(host: HelmholtzOperator<T>, device: Device) -> Box<dyn HelmholtzDriver<T>>
where
    T: SimdScalar + Equivalence + Default + 'static,
{
    assert!(is_f64::<T>(), "the Helmholtz device path is f64 only");
    let host: HelmholtzOperator<f64> = same_type(host);
    let boxed: Box<dyn HelmholtzDriver<f64>> = Box::new(HelmholtzDevice::new(host, device));
    same_type(boxed)
}
