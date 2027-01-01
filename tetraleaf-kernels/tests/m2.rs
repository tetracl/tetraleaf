//! Acceptance tests A1 to A8 of M2, Tetrabridge contexts and borrowed GPU buffers
//! (docs/plans/M2.md, docs/design.md §10).
//!
//! A1 runs on the host, in CI too. The others run on every backend compiled in and fail without
//! one, so a missing GPU never passes. They are ignored, as the other device tests of this
//! crate. Run them by hand, outside the macOS sandbox, with `--features tetrabridge,metal` or
//! `tetrabridge,cuda` and `-- --include-ignored`.

mod producer;

use std::collections::BTreeSet;
use std::marker::PhantomData;
use std::ops::Range;
use std::process::Command;
use std::sync::{Mutex, MutexGuard, PoisonError};

use cubecl::client::Client;
use cubecl::server::Handle;
use tetrabridge::{AllocationId, BufferView, BufferViewMut, Context, Error, Scalar};
use tetraleaf_kernels::movement::gather_columns_borrowed;
use tetraleaf_kernels::{
    BackendKind, Counters, Device, DeviceElement, IndexBuffer, KernelError, MAX_ELEMENTS, Precision,
};

/// The element offset and the length of the borrowed ranges.
const OFFSET: usize = 3;
const LEN: usize = 17;
/// The value of every output element that no gather may touch.
const SENTINEL: i64 = 777;

/// An element type of both libraries.
trait Element: DeviceElement + Scalar {}
impl<T: DeviceElement + Scalar> Element for T {}

/// Runs a generic check in every element type of every backend compiled in: f32 and u32, and
/// f64 on CUDA.
macro_rules! on_every_backend {
    ($check:ident) => {
        let _gpu = exclusive_gpu();
        for kind in backends() {
            $check::<f32>(kind);
            $check::<u32>(kind);
            if kind == BackendKind::Cuda {
                $check::<f64>(kind);
            }
        }
    };
}

/// One test at a time uses the GPU.
fn exclusive_gpu() -> MutexGuard<'static, ()> {
    static GPU: Mutex<()> = Mutex::new(());
    GPU.lock().unwrap_or_else(PoisonError::into_inner)
}

/// The backends compiled in, at least one.
fn backends() -> Vec<BackendKind> {
    let compiled: Vec<_> = BackendKind::ALL
        .into_iter()
        .filter(|kind| kind.is_compiled())
        .collect();
    assert!(!compiled.is_empty(), "enable the feature metal or cuda");
    println!("backends run: {compiled:?}");
    compiled
}

/// A client of the device that [`Device::open`] opens, made without tetraleaf.
fn client(kind: BackendKind) -> Client {
    use cubecl::device::MetalDevice;
    match kind {
        // The default device opens without a GPU and panics in `client()`, so look for one.
        BackendKind::Metal => cubecl::Device::metal(MetalDevice::IntegratedGpu(0))
            .or_else(|_| cubecl::Device::metal(MetalDevice::DiscreteGpu(0)))
            .and_then(|_| cubecl::Device::metal(MetalDevice::DefaultDevice)),
        BackendKind::Cuda => cubecl::Device::cuda(0),
    }
    .unwrap_or_else(|e| panic!("no {kind} device: {e}"))
    .client()
}

/// A root allocation of the other library.
struct Allocation<T> {
    ctx: Context,
    handle: Handle,
    id: AllocationId,
    /// Elements of the allocation: the first `len` are available, the rest is padding.
    capacity: usize,
    len: usize,
    element: PhantomData<T>,
}

impl<T: Element> Allocation<T> {
    fn of_handle(ctx: &Context, handle: Handle, capacity: usize) -> Self {
        Self {
            ctx: ctx.clone(),
            handle,
            id: AllocationId::new(),
            capacity,
            len: capacity,
            element: PhantomData,
        }
    }

    fn new(ctx: &Context, values: &[T]) -> Self {
        let handle = ctx.client().create_from_slice(T::as_bytes(values));
        Self::of_handle(ctx, handle, values.len())
    }

    /// States `capacity` elements without having memory. Only for calls that are refused.
    fn without_memory(ctx: &Context, capacity: usize) -> Self {
        let stream = ctx.client().empty(T::BYTE_SIZE).stream;
        let bytes = (capacity * T::BYTE_SIZE) as u64;
        let handle = Handle::new(ctx.client().service_id(), stream, bytes);
        Self::of_handle(ctx, handle, capacity)
    }

    /// A second handle of the same allocation.
    fn alias(&self) -> Self {
        let (ctx, handle) = (self.ctx.clone(), self.handle.clone());
        Self {
            ctx,
            handle,
            ..*self
        }
    }

    /// The available elements.
    fn view(&self) -> BufferView<'_, T> {
        let (id, len, capacity) = (self.id, self.len, self.capacity);
        // SAFETY: `handle` is the root handle of a live allocation of `ctx`, and all aliases
        // share `id`. Each test waits before it reuses a range, and gathers between
        // overlapping ranges, between ranges without memory and on another thread only in
        // calls that have to be refused before a launch.
        unsafe { BufferView::from_handle(&self.ctx, &self.handle, id, len, capacity) }.unwrap()
    }

    /// The available elements, writable.
    fn view_mut(&mut self) -> BufferViewMut<'_, T> {
        let (id, len, capacity) = (self.id, self.len, self.capacity);
        // SAFETY: as in `view`.
        unsafe { BufferViewMut::from_handle(&self.ctx, &mut self.handle, id, len, capacity) }
            .unwrap()
    }

    /// Every element, padding included, through the owner's own handle.
    fn read(&self) -> Vec<T> {
        let client = self.ctx.client();
        client.check([&self.handle]).expect("the launch ran");
        T::from_bytes(&client.read_one(self.handle.clone()).unwrap()).to_vec()
    }
}

/// Gathers columns of `x[from]` into `y[to]`, one per index, as long as `to` has room for.
fn gather<T: Element>(
    device: &mut Device,
    indices: &IndexBuffer,
    (x, from): (&Allocation<T>, Range<usize>),
    (y, to): (&mut Allocation<T>, Range<usize>),
) -> Result<(), KernelError> {
    let n = to.len().checked_div(indices.len()).unwrap_or(1);
    let (x, mut y) = (x.view().slice(from).unwrap(), y.view_mut());
    let y = y.slice_mut(to).unwrap();
    gather_columns_borrowed(device, n, x, indices.as_slice(), y)
}

/// `1, 2, …, len`.
fn counting<T: Element>(len: usize) -> Vec<T> {
    (1..=len as i64).map(T::from_int).collect()
}

fn sentinels<T: Element>(len: usize) -> Vec<T> {
    vec![T::from_int(SENTINEL); len]
}

/// The indices `len − 1, …, 0`.
fn reverse(device: &mut Device, len: usize) -> IndexBuffer {
    let indices: Vec<u32> = (0..len as u32).rev().collect();
    device.upload_indices(&indices).unwrap()
}

fn assert_bits<T: Element>(what: &str, got: &[T], want: &[T]) {
    assert!(
        T::as_bytes(got) == T::as_bytes(want),
        "{what}: got {got:?}, want {want:?}"
    );
}

/// Runs `call`, which has to fail without a launch, a transfer or a wait.
fn refused(
    device: &mut Device,
    call: impl FnOnce(&mut Device) -> Result<(), KernelError>,
) -> KernelError {
    let before = device.counters();
    let error = call(device).expect_err("the gather has to be refused");
    assert_eq!(device.counters(), before, "after {error}");
    error
}

/// A package of a dependency graph.
#[derive(Debug)]
struct Package {
    name: String,
    /// `v<version>`, and the source if it is not crates.io.
    id: String,
    features: BTreeSet<String>,
}

/// The packages that `cargo tree` with `args` shows for the host.
fn packages(args: &[&str]) -> Vec<Package> {
    let out = Command::new(env!("CARGO"))
        .current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/.."))
        .args(["tree", "--locked", "--edges", "normal,build"])
        .args(["--prefix", "none", "--format", "{p}|{f}"])
        .args(args)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "cargo tree {args:?}: {stderr}");
    let lines: BTreeSet<&str> = std::str::from_utf8(&out.stdout).unwrap().lines().collect();
    lines
        .into_iter()
        .filter_map(|line| {
            // Cargo marks a repeated package with (*).
            let (package, features) = line.trim_end_matches(" (*)").split_once('|')?;
            let (name, id) = package.split_once(' ')?;
            Some(Package {
                name: name.to_string(),
                id: id.trim_end_matches(" (proc-macro)").to_string(),
                features: features.split_terminator(',').map(String::from).collect(),
            })
        })
        .collect()
}

/// A1: the default build and the default `tetraleaf-exec` have neither dependency. The
/// adapter has one CubeCL, leaves the features of its runtime as they are, and is pinned by
/// a full revision (ADR-0004).
#[test]
fn m2_dependency_isolation() {
    let ids = |graph: &[Package], prefix: &str| -> BTreeSet<String> {
        let found = graph.iter().filter(|p| p.name.starts_with(prefix));
        found.map(|p| p.id.clone()).collect()
    };
    let runtime_features = |graph: &[Package]| -> BTreeSet<String> {
        let mut runtime = graph.iter().filter(|p| p.name == "cubecl-runtime");
        let first = runtime.next().expect("no cubecl-runtime").features.clone();
        runtime.fold(first, |all, p| &all | &p.features)
    };

    for graph in [&[][..], &["-p", "tetraleaf-exec"]] {
        let found = packages(graph);
        assert!(found.iter().any(|p| p.name == "tetraleaf-exec"));
        assert_eq!(ids(&found, "cubecl"), BTreeSet::new(), "{graph:?}");
        assert_eq!(ids(&found, "tetrabridge"), BTreeSet::new(), "{graph:?}");
    }

    let pin = BTreeSet::from([format!("v{}", tetraleaf_kernels::CUBECL_VERSION)]);
    let kernels = ["-p", "tetraleaf-kernels", "--features"];
    let workspace = ["--workspace", "--features"];
    for (packages_of, with, without) in [
        (&kernels[..], "tetrabridge", ""),
        (&kernels, "tetrabridge,metal", "metal"),
        (&kernels, "tetrabridge,cuda", "cuda"),
        (&workspace, "tetraleaf-kernels/tetrabridge", ""),
    ] {
        let found = packages(&[packages_of, &[with]].concat());
        // Every crate of CubeCL, its runtime included, has the version of the pin.
        assert_eq!(ids(&found, "cubecl"), pin, "{with}");
        let adapter = Vec::from_iter(ids(&found, "tetrabridge"));
        assert_eq!(adapter.len(), 1, "{with}: {adapter:?}");
        let (_, rev) = adapter[0].split_once("?rev=").expect("no revision");
        let rev = rev.split('#').next().unwrap();
        let full = rev.len() == 40 && rev.bytes().all(|b| b.is_ascii_hexdigit());
        assert!(full, "not a full revision: {rev}");

        // CubeCL's `persistence` is on with Metal only, through CubeCL's own manifests
        // (device-path.md §3.4).
        let features = runtime_features(&found);
        let baseline = packages(&[packages_of, &[without]].concat());
        assert_eq!(ids(&baseline, "tetrabridge"), BTreeSet::new(), "{without}");
        assert_eq!(features, runtime_features(&baseline), "{with}");
        assert_eq!(
            features.contains("persistence"),
            without == "metal",
            "{with}"
        );
    }

    // llvm-sys 231.0.6 does not compile with the CUDA backend of CubeCL 0.11.4.
    let lock = include_str!("../../Cargo.lock");
    let entries: Vec<_> = lock.split("name = \"llvm-sys\"\nversion = \"").collect();
    assert!(entries.len() > 1, "no llvm-sys");
    for entry in &entries[1..] {
        let version = entry.split('"').next().unwrap();
        let parts: Vec<u32> = version.split('.').map(|n| n.parse().unwrap()).collect();
        assert!(parts < vec![231, 0, 6], "llvm-sys {version}");
    }
}

/// A2: a device on an existing context reports, computes, counts and refuses as one from
/// `Device::open`, and neither takes the other's buffers.
#[test]
#[ignore = "Metal or CUDA: run by hand, outside the sandbox"]
fn m2_context_attachment() {
    let _gpu = exclusive_gpu();
    for kind in backends() {
        let ctx = Context::from_cubecl(client(kind));
        let mut attached = Device::from_context(&ctx).unwrap();
        let mut opened = Device::open(kind).unwrap();
        assert_eq!(attached.info(), opened.info());
        assert_eq!(attached.counters(), Counters::default());

        for device in [&mut attached, &mut opened] {
            round_trip::<f32>(device);
            round_trip::<u32>(device);
            if kind == BackendKind::Metal {
                let refusal = KernelError::UnsupportedPrecision {
                    backend: kind,
                    precision: Precision::F64,
                };
                assert_eq!(device.require(Precision::F64), Err(refusal.clone()));
                assert_eq!(device.alloc::<f64>(LEN).unwrap_err(), refusal);
            } else {
                round_trip::<f64>(device);
            }
        }

        let mut out = vec![0; LEN];
        for (owner, other) in [(0, 1), (1, 0)] {
            let devices = [&mut attached, &mut opened];
            let buffer = devices[owner].alloc::<u32>(LEN).unwrap();
            let error = refused(devices[other], |d| d.download(buffer.as_slice(), &mut out));
            assert_eq!(error, KernelError::WrongDevice);
        }
    }
}

/// One upload, one launch and one download, counted as such.
fn round_trip<T: Element>(device: &mut Device) {
    device.reset_counters();
    let values = counting::<T>(LEN);
    let buffer = device.upload(&values).unwrap();
    let zeros = device.alloc::<T>(LEN).unwrap();
    let mut out = sentinels::<T>(LEN);
    device.download(buffer.as_slice(), &mut out).unwrap();
    assert_bits("round trip", &out, &values);
    let bytes = (LEN * T::BYTE_SIZE) as u64;
    let want = Counters {
        upload_bytes: bytes,
        uploads: 1,
        download_bytes: bytes,
        downloads: 1,
        launches: 1,
        syncs: 1,
        ..Counters::default()
    };
    assert_eq!(device.counters(), want);
    device.download(zeros.as_slice(), &mut out).unwrap();
    assert_bits("zeros", &out, &[T::from_int(0); LEN]);
}

/// A3: a range of another context, a device without a context, and another thread.
#[test]
#[ignore = "Metal or CUDA: run by hand, outside the sandbox"]
fn m2_reject_foreign_context() {
    on_every_backend!(reject_foreign_context);
}

fn reject_foreign_context<T: Element>(kind: BackendKind) {
    let ctx = Context::from_cubecl(client(kind));
    // On the same GPU, so that only the identity of the context tells them apart.
    let foreign = Context::from_cubecl(client(kind));
    let mut device = Device::from_context(&ctx).unwrap();
    let mut opened = Device::open(kind).unwrap();
    let indices = reverse(&mut device, LEN);
    let opened_indices = reverse(&mut opened, LEN);
    let mut twin = Device::from_context(&ctx).unwrap();
    let twin_indices = reverse(&mut twin, LEN);

    let x = Allocation::new(&ctx, &counting::<T>(LEN));
    let mut y = Allocation::new(&ctx, &sentinels::<T>(LEN));
    let foreign_x = Allocation::new(&foreign, &counting::<T>(LEN));
    let mut foreign_y = Allocation::new(&foreign, &sentinels::<T>(LEN));

    let all = 0..LEN;
    let wrong_device = |what: &str, device: &mut Device, indices, x, y: &mut _| {
        let (x, y) = ((x, all.clone()), (y, all.clone()));
        let error = refused(device, |d| gather(d, indices, x, y));
        assert_eq!(error, KernelError::WrongDevice, "{what}");
    };
    wrong_device("foreign input", &mut device, &indices, &foreign_x, &mut y);
    wrong_device("foreign output", &mut device, &indices, &x, &mut foreign_y);
    wrong_device("foreign indices", &mut device, &opened_indices, &x, &mut y);
    wrong_device("same context", &mut device, &twin_indices, &x, &mut y);
    wrong_device("no context", &mut opened, &opened_indices, &x, &mut y);
    let error = refused(&mut device, |d| {
        let elsewhere = || gather(d, &indices, (&x, all.clone()), (&mut y, all));
        std::thread::scope(|scope| scope.spawn(elsewhere).join().unwrap())
    });
    assert_eq!(error, KernelError::Borrowed(Error::WrongThread));

    assert_bits("output", &y.read(), &sentinels::<T>(LEN));
    assert_bits("foreign output", &foreign_y.read(), &sentinels::<T>(LEN));
}

/// A borrowed f64 range on Metal is refused, as a buffer of f64 is.
#[cfg(feature = "metal")]
#[test]
#[ignore = "Metal: run by hand, outside the sandbox"]
fn borrowed_f64_is_refused_on_metal() {
    let _gpu = exclusive_gpu();
    let backend = BackendKind::Metal;
    let ctx = Context::from_cubecl(client(backend));
    let mut device = Device::from_context(&ctx).unwrap();
    let indices = reverse(&mut device, LEN);
    let x = Allocation::new(&ctx, &counting::<f64>(LEN));
    let mut y = Allocation::new(&ctx, &sentinels::<f64>(LEN));
    let (from, to) = ((&x, 0..LEN), (&mut y, 0..LEN));
    let error = refused(&mut device, |d| gather(d, &indices, from, to));
    let precision = Precision::F64;
    assert_eq!(
        error,
        KernelError::UnsupportedPrecision { backend, precision }
    );
    assert_bits("output", &y.read(), &sentinels::<f64>(LEN));
}

/// A4: input and output that share an element of one allocation.
#[test]
#[ignore = "Metal or CUDA: run by hand, outside the sandbox"]
fn m2_reject_overlapping_writes() {
    on_every_backend!(reject_overlapping_writes);
}

fn reject_overlapping_writes<T: Element>(kind: BackendKind) {
    let ctx = Context::from_cubecl(client(kind));
    let mut device = Device::from_context(&ctx).unwrap();
    let indices = reverse(&mut device, LEN);
    let x = Allocation::new(&ctx, &counting::<T>(3 * LEN));
    let mut y = x.alias();
    // The same range, and one shared element at either end.
    for start in [LEN, 1, 2 * LEN - 1] {
        let (x, y) = ((&x, LEN..2 * LEN), (&mut y, start..start + LEN));
        let error = refused(&mut device, |d| gather(d, &indices, x, y));
        let want = KernelError::Borrowed(Error::ConflictingAccess);
        assert_eq!(error, want, "output at {start}");
    }
    assert_bits("allocation", &x.read(), &counting::<T>(3 * LEN));
}

/// A5: lengths, offsets and ends past `MAX_ELEMENTS`, on handles without memory.
#[test]
#[ignore = "Metal or CUDA: run by hand, outside the sandbox"]
fn m2_reject_index_overflow() {
    on_every_backend!(reject_index_overflow);
}

fn reject_index_overflow<T: Element>(kind: BackendKind) {
    let ctx = Context::from_cubecl(client(kind));
    let mut device = Device::from_context(&ctx).unwrap();
    let indices = reverse(&mut device, LEN);
    let first = reverse(&mut device, 1);
    let too_many = MAX_ELEMENTS + 1;
    // Becomes 0 when it is narrowed to u32 without a check.
    let wraps = u32::MAX as usize + 1;
    let huge_x = Allocation::<T>::without_memory(&ctx, wraps + LEN);
    let mut huge_y = Allocation::<T>::without_memory(&ctx, wraps + LEN);
    let x = Allocation::new(&ctx, &counting::<T>(LEN));
    let mut y = Allocation::new(&ctx, &sentinels::<T>(LEN));
    let all = 0..LEN;
    // Offsets past the limit, and the last one within it whose range ends past it.
    let offsets = [too_many - LEN, too_many, wraps].map(|start| start..start + LEN);
    let lengths = [0..too_many, 0..wraps + LEN];
    // One column of that length.
    for range in lengths.clone() {
        let (x, y) = ((&huge_x, range.clone()), (&mut huge_y, range));
        let error = refused(&mut device, |d| gather(d, &first, x, y));
        assert!(matches!(error, KernelError::TooLarge { .. }), "{error}");
    }
    for from in lengths.into_iter().chain(offsets.clone()) {
        let (x, y) = ((&huge_x, from.clone()), (&mut y, all.clone()));
        let error = refused(&mut device, |d| gather(d, &indices, x, y));
        let too_large = matches!(error, KernelError::TooLarge { .. });
        assert!(too_large, "input {from:?}: {error}");
    }
    for to in offsets {
        let (x, y) = ((&x, all.clone()), (&mut huge_y, to.clone()));
        let error = refused(&mut device, |d| gather(d, &indices, x, y));
        let too_large = matches!(error, KernelError::TooLarge { .. });
        assert!(too_large, "output {to:?}: {error}");
    }
    assert_bits("output", &y.read(), &sentinels::<T>(LEN));
}

/// A6: empty ranges at the start, inside and at the end of an output.
#[test]
#[ignore = "Metal or CUDA: run by hand, outside the sandbox"]
fn m2_empty_ranges() {
    on_every_backend!(empty_ranges);
}

fn empty_ranges<T: Element>(kind: BackendKind) {
    let ctx = Context::from_cubecl(client(kind));
    let mut device = Device::from_context(&ctx).unwrap();
    let none = reverse(&mut device, 0);
    let x = Allocation::new(&ctx, &counting::<T>(LEN));
    let mut y = Allocation::new(&ctx, &sentinels::<T>(LEN));
    let before = device.counters();
    for at in [0, OFFSET, LEN] {
        for from in [0..LEN, at..at] {
            gather(&mut device, &none, (&x, from), (&mut y, at..at)).unwrap();
        }
    }
    assert_eq!(device.counters(), before);
    assert_bits("output", &y.read(), &sentinels::<T>(LEN));
}

/// A7: an exact reverse permutation at offset 3 and length 17, between two allocations with
/// and without padding, and between adjacent ranges of one allocation.
#[test]
#[ignore = "Metal or CUDA: run by hand, outside the sandbox"]
fn m2_offset_reverse_gather() {
    on_every_backend!(offset_reverse_gather);
}

fn offset_reverse_gather<T: Element>(kind: BackendKind) {
    let ctx = Context::from_cubecl(client(kind));
    let mut device = Device::from_context(&ctx).unwrap();
    let indices = reverse(&mut device, LEN);
    let one_launch = Counters {
        launches: 1,
        ..Counters::default()
    };
    let end = OFFSET + LEN;
    // Input element i holds i + 1.
    let reversed: Vec<T> = (0..LEN).map(|i| T::from_int((end - i) as i64)).collect();

    for (len, capacity) in [(end, end), (end, 32), (end + OFFSET, 32)] {
        let mut x = Allocation::new(&ctx, &counting::<T>(capacity));
        let mut y = Allocation::new(&ctx, &sentinels::<T>(capacity));
        (x.len, y.len) = (len, len);
        device.reset_counters();
        let (input, output) = ((&x, OFFSET..end), (&mut y, OFFSET..end));
        gather(&mut device, &indices, input, output).unwrap();
        assert_eq!(device.counters(), one_launch);
        ctx.sync().unwrap();
        let mut want = sentinels::<T>(capacity);
        want[OFFSET..end].copy_from_slice(&reversed);
        let what = format!("length {len}, capacity {capacity}");
        assert_bits(&what, &y.read(), &want);
        assert_bits("input", &x.read(), &counting::<T>(capacity));
    }

    // Adjacent ranges of one allocation, in both orders.
    let (low, high) = (OFFSET..end, end..end + LEN);
    for (from, to) in [(low.clone(), high.clone()), (high, low)] {
        let mut want = sentinels::<T>(end + LEN + OFFSET);
        want[from.clone()].copy_from_slice(&counting::<T>(LEN));
        let x = Allocation::new(&ctx, &want);
        let mut y = x.alias();
        device.reset_counters();
        let (input, output) = ((&x, from), (&mut y, to.clone()));
        gather(&mut device, &indices, input, output).unwrap();
        assert_eq!(device.counters(), one_launch);
        ctx.sync().unwrap();
        let reversed = counting::<T>(LEN).into_iter().rev();
        want.splice(to.clone(), reversed);
        assert_bits(&format!("adjacent, to {to:?}"), &x.read(), &want);
    }
}

/// Columns of several values, one of them repeated and one left out, over several cubes.
#[test]
#[ignore = "Metal or CUDA: run by hand, outside the sandbox"]
fn borrowed_columns_keep_their_order() {
    on_every_backend!(columns_keep_their_order);
}

fn columns_keep_their_order<T: Element>(kind: BackendKind) {
    let ctx = Context::from_cubecl(client(kind));
    let mut device = Device::from_context(&ctx).unwrap();
    let (n, columns) = (441, [2, 0, 4, 2, 1]);
    // The first index is not part of the launch.
    let indices = device.upload_indices(&[&[3], &columns[..]].concat());
    let indices = indices.unwrap();
    let x = Allocation::new(&ctx, &counting::<T>(OFFSET + 5 * n));
    let mut want = sentinels::<T>(2 * OFFSET + columns.len() * n);
    let mut y = Allocation::new(&ctx, &want);
    let to = OFFSET..OFFSET + columns.len() * n;
    let input = x.view().slice(OFFSET..OFFSET + 5 * n).unwrap();
    let mut output = y.view_mut();
    let output = output.slice_mut(to.clone()).unwrap();
    gather_columns_borrowed(&mut device, n, input, indices.slice(1..), output).unwrap();
    ctx.sync().unwrap();
    let value = |c: u32, r: usize| T::from_int((OFFSET + c as usize * n + r + 1) as i64);
    let gathered = columns
        .iter()
        .flat_map(|&c| (0..n).map(move |r| value(c, r)));
    want.splice(to, gathered);
    assert_bits("columns", &y.read(), &want);
}

/// A8: produce, gather in reverse and double on the device, without a transfer by tetraleaf.
/// The producer of Tetrabridge owns both allocations, lends them and waits for the gather.
#[test]
#[ignore = "Metal or CUDA: run by hand, outside the sandbox"]
fn m2_fixture_zero_transfers() {
    on_every_backend!(fixture_zero_transfers);
}

fn fixture_zero_transfers<T: Element>(kind: BackendKind) {
    let ctx = Context::from_cubecl(client(kind));
    let mut device = Device::from_context(&ctx).unwrap();
    let without_offset = [0, 1, 15, 16, 17, 101].map(|n| (0, 0, n));
    for (from, to, n) in without_offset
        .into_iter()
        .chain([(OFFSET + 2, OFFSET, LEN)])
    {
        let what = format!("n = {n}, offsets {from} and {to}");
        let (input, output) = (from..from + n, to..to + n);
        // Guards before the output, if it has an offset, and behind it. Element i of the input
        // holds 2 (i + 1) before the exchange: neither a guard, so that a gather that reads or
        // copies the surroundings is found, nor what the producer writes.
        let (x_len, y_len) = (input.end + OFFSET, output.end + OFFSET);
        let mut x = producer::Buffer::<T>::guarded(&ctx, x_len, x_len).unwrap();
        let mut y = producer::Buffer::<T>::guarded(&ctx, y_len, y_len).unwrap();
        x.write_sequence(0..x_len).unwrap();
        x.double(0..x_len).unwrap();
        let indices = reverse(&mut device, n);
        device.reset_counters();

        x.write_sequence(input.clone()).unwrap();
        let gather = |x: BufferView<'_, T>, mut y: BufferViewMut<'_, T>| {
            let (x, y) = (x.slice(input.clone())?, y.slice_mut(output.clone())?);
            let gathered = gather_columns_borrowed(&mut device, 1, x, indices.as_slice(), y);
            gathered.map_err(|error| Error::RuntimeFailure(error.to_string()))
        };
        // SAFETY: the gather is the only access. It launches before it returns, or refuses or
        // panics before it launches, on this thread and through a clone of the client of `ctx`,
        // the context of both views. It reads `x` and writes `y` within the two ranges, and the
        // launch consumes the handles it takes from the bindings.
        unsafe { producer::lend(&x, &mut y, gather) }.unwrap();
        y.double(output).unwrap();

        let counters = device.counters();
        assert_eq!((counters.uploads, counters.downloads), (0, 0), "{what}");
        let want = Counters {
            launches: u64::from(n > 0),
            ..Counters::default()
        };
        assert_eq!(counters, want, "{what}");

        let before = (1..=x_len as i64).map(|i| T::from_int(2 * i));
        let (mut produced, mut doubled) = (before.collect::<Vec<T>>(), sentinels::<T>(y_len));
        for i in 0..n {
            produced[from + i] = T::from_int((i + 1) as i64);
            doubled[to + i] = T::from_int(2 * (n - i) as i64);
        }
        assert_eq!(x.read_bits().unwrap(), T::as_bytes(&produced), "x, {what}");
        assert_eq!(y.read_bits().unwrap(), T::as_bytes(&doubled), "y, {what}");
    }
}
