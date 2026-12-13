//! The device paths, their buffers and launches, the accuracy readback and the timing.

use std::panic::{AssertUnwindSafe, catch_unwind};
use std::time::{Duration, Instant};

use cubecl::prelude::*;
use cubecl::server::Handle;
use cubecl::zspace::{Shape, Strides};
use cubek_fft::{CfftBindings, FftMode, cfft_launch_any_size};
use cubek_matmul::definition::MatmulElems;
use cubek_matmul::launch::launch_ref;
use cubek_matmul::multi_level;
use cubek_matmul::strategy::Strategy;
use cubek_std::InputBinding;

use crate::host::{Direction, twiddles_f64};
use crate::kernels::{
    GEMM_BM, GEMM_BN, GEMM_UNITS, elementwise_grid, fft_shared_kernel, gather_kernel,
    gemm_tiled_kernel, scatter_kernel, tile_kernel,
};

/// Rings read back, each as (re, im).
pub type Rings = Vec<(Vec<f64>, Vec<f64>)>;

/// One way of computing the φ step on the device.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Path {
    /// cubek-matmul's `SimpleUnit`, named explicitly.
    GemmSimpleUnit,
    /// cubek-matmul's `DoubleUnit`, named explicitly.
    GemmDoubleUnit,
    /// The spike's shared-memory tiled GEMM.
    GemmTiled,
    /// cubek-fft 0.3.1's `cfft_launch_any_size`, with the spike's scatter or gather.
    FftShipped,
    /// The shared-memory variant, per-butterfly twiddles with 2π in f64.
    FftPerButterfly,
    /// The shared-memory variant, twiddles from a table.
    FftTable,
}

impl Path {
    /// Every path, in report order.
    pub const ALL: [Path; 6] = [
        Path::GemmSimpleUnit,
        Path::GemmDoubleUnit,
        Path::GemmTiled,
        Path::FftShipped,
        Path::FftPerButterfly,
        Path::FftTable,
    ];

    /// The path's name in the tables.
    pub fn name(self) -> &'static str {
        match self {
            Path::GemmSimpleUnit => "gemm:simple_unit",
            Path::GemmDoubleUnit => "gemm:double_unit",
            Path::GemmTiled => "gemm:tiled",
            Path::FftShipped => "fft:cubek",
            Path::FftPerButterfly => "fft:f64-pi",
            Path::FftTable => "fft:table",
        }
    }

    /// The path of a table name.
    pub fn from_name(name: &str) -> Option<Path> {
        Path::ALL.into_iter().find(|p| p.name() == name)
    }

    /// Whether the path is one of the GEMMs.
    pub fn is_gemm(self) -> bool {
        matches!(
            self,
            Path::GemmSimpleUnit | Path::GemmDoubleUnit | Path::GemmTiled
        )
    }
}

fn f64_bytes(v: &[f64]) -> &[u8] {
    f64::as_bytes(v)
}

fn upload(client: &Client, v: &[f64]) -> Handle {
    client.create_from_slice(f64_bytes(v))
}

fn empty(client: &Client, len: usize) -> Handle {
    client.empty(len.max(1) * size_of::<f64>())
}

/// Reads a whole buffer of f64 values.
pub fn read(client: &Client, h: &Handle) -> Result<Vec<f64>, String> {
    let bytes = client.read_one(h.clone()).map_err(|e| format!("{e:?}"))?;
    Ok(f64::from_bytes(&bytes).to_vec())
}

/// Waits for the queued work.
pub fn sync(client: &Client) -> Result<(), String> {
    cubecl::future::block_on(client.sync()).map_err(|e| format!("{e:?}"))
}

fn max_units(client: &Client) -> u32 {
    client.properties().hardware.max_units_per_cube
}

/// The largest power of two n whose two f64 planes fit one cube's shared memory (cubek-fft's
/// `max_shared_fft_n`).
pub fn max_shared_n(client: &Client) -> usize {
    let elems = client.properties().hardware.max_shared_memory_size / (2 * size_of::<f64>());
    if elems.is_power_of_two() {
        elems
    } else {
        elems.next_power_of_two() >> 1
    }
}

/// Repeats `base` (n values) over `len` values of `out`.
fn tile(client: &Client, base: &Handle, base_len: usize, out: &Handle, len: usize) {
    let (cubes, units, threads) = elementwise_grid(len, max_units(client));
    // SAFETY: `base` holds `base_len` values and `out` `len`; the kernel reads base[i mod
    // base_len] and writes out[i] for i < len.
    unsafe {
        tile_kernel::launch_unchecked::<f64>(
            client,
            CubeCount::Static(cubes, 1, 1),
            CubeDim::new_1d(units),
            BufferArg::from_raw_parts(base.clone(), base_len),
            BufferArg::from_raw_parts(out.clone(), len),
            len as u32,
            base_len as u32,
            threads,
        );
    }
}

fn binding(h: &Handle, rows: usize, cols: usize) -> TensorBinding {
    // SAFETY: every caller passes a handle of at least rows × cols values, contiguous
    // row-major, so the library addresses it within its bytes.
    unsafe {
        TensorBinding::from_raw_parts(
            h.clone(),
            Strides::from([cols, 1]),
            Shape::from([rows, cols]),
        )
    }
}

/// One path's buffers for one (direction, p, n, rings), the input filled.
pub struct Prepared {
    /// The path, direction, degree, grid and batch the buffers are for.
    pub path: Path,
    /// See `path`.
    pub direction: Direction,
    /// See `path`.
    pub p: usize,
    /// See `path`.
    pub n: usize,
    /// See `path`.
    pub rings: usize,
    /// GEMM: the input rows [rings × 2 in] and the matrix; FFT: the input planes.
    input: (Handle, Handle),
    /// GEMM: the matrix (second handle unused). FFT: the intermediate planes (rings × n).
    middle: (Handle, Handle),
    /// GEMM: the output rows [rings × 2 out]; FFT: the output planes.
    output: (Handle, Handle),
    /// The twiddle table (cos, sin) of the table variant and the constants.
    table: (Handle, Handle),
    consts: Handle,
}

impl Prepared {
    /// Allocates the buffers and fills the input with `base` (base rings in split planes, of
    /// the direction's input length) repeated over `rings` rings.
    pub fn new(
        client: &Client,
        path: Path,
        direction: Direction,
        (p, n, rings): (usize, usize, usize),
        (base_re, base_im): (&[f64], &[f64]),
    ) -> Result<Prepared, String> {
        let (in_len, out_len) = direction.lengths(p, n);
        assert_eq!(base_re.len() % in_len, 0);
        let base_rings = base_re.len() / in_len;
        let (table, consts) = {
            let (c, s) = twiddles_f64(n);
            (
                (upload(client, &c[..n / 2]), upload(client, &s[..n / 2])),
                upload(client, &[2.0 * std::f64::consts::PI]),
            )
        };
        if path.is_gemm() {
            // Rows [re | im] per ring.
            let mut rows = Vec::with_capacity(2 * base_re.len());
            for r in 0..base_rings {
                rows.extend_from_slice(&base_re[r * in_len..(r + 1) * in_len]);
                rows.extend_from_slice(&base_im[r * in_len..(r + 1) * in_len]);
            }
            let base = upload(client, &rows);
            let input = empty(client, rings * 2 * in_len);
            tile(client, &base, rows.len(), &input, rings * 2 * in_len);
            let (w, _, _) = crate::host::gemm_matrix(direction, p, n);
            let matrix = upload(client, &w);
            let output = empty(client, rings * 2 * out_len);
            Ok(Prepared {
                path,
                direction,
                p,
                n,
                rings,
                input: (input, matrix.clone()),
                middle: (matrix.clone(), matrix),
                output: (output.clone(), output),
                table,
                consts,
            })
        } else {
            if !n.is_power_of_two() {
                return Err(format!("the FFT paths need a power of two, not {n}"));
            }
            if path != Path::FftShipped && n > max_shared_n(client) {
                return Err(format!(
                    "n = {n} above the shared-memory limit {}",
                    max_shared_n(client)
                ));
            }
            let fill = |b: &[f64]| {
                let base = upload(client, b);
                let h = empty(client, rings * in_len);
                tile(client, &base, b.len(), &h, rings * in_len);
                h
            };
            let input = (fill(base_re), fill(base_im));
            let middle = (empty(client, rings * n), empty(client, rings * n));
            let output = (
                empty(client, rings * out_len),
                empty(client, rings * out_len),
            );
            Ok(Prepared {
                path,
                direction,
                p,
                n,
                rings,
                input,
                middle,
                output,
                table,
                consts,
            })
        }
    }

    /// Queues the path's launches once.
    pub fn launch(&self, client: &Client) -> Result<(), String> {
        catch_unwind(AssertUnwindSafe(|| self.launch_inner(client)))
            .map_err(message)
            .and_then(|r| r)
    }

    fn launch_inner(&self, client: &Client) -> Result<(), String> {
        let (in_len, out_len) = self.direction.lengths(self.p, self.n);
        let rings = self.rings;
        match self.path {
            Path::GemmSimpleUnit | Path::GemmDoubleUnit => {
                let strategy: Strategy = match self.path {
                    Path::GemmSimpleUnit => {
                        multi_level::Strategy::SimpleUnit(Default::default()).into()
                    }
                    _ => multi_level::Strategy::DoubleUnit(Default::default()).into(),
                };
                let elem = f64::elem_type_native();
                let mut dtypes = MatmulElems::from_single_dtype(elem);
                launch_ref(
                    &strategy,
                    client,
                    InputBinding::Normal(binding(&self.input.0, rings, 2 * in_len), elem),
                    InputBinding::Normal(binding(&self.input.1, 2 * in_len, 2 * out_len), elem),
                    binding(&self.output.0, rings, 2 * out_len),
                    &mut dtypes,
                )
                .map_err(|e| format!("{e:?}"))?;
                let types = [
                    dtypes.lhs_stage,
                    dtypes.rhs_stage,
                    dtypes.acc_stage,
                    dtypes.lhs_register,
                    dtypes.rhs_register,
                    dtypes.acc_register,
                ];
                if types.iter().any(|t| *t != elem) {
                    return Err(format!("not f64 throughout: {dtypes:?}"));
                }
                Ok(())
            }
            Path::GemmTiled => {
                let (m, k, nc) = (rings, 2 * in_len, 2 * out_len);
                // SAFETY: A holds m k values, B k nc and C m nc (allocated in `new`); every
                // access in the kernel is guarded by m, k and nc.
                unsafe {
                    gemm_tiled_kernel::launch_unchecked::<f64>(
                        client,
                        CubeCount::Static(
                            m.div_ceil(GEMM_BM) as u32,
                            nc.div_ceil(GEMM_BN) as u32,
                            1,
                        ),
                        CubeDim::new_2d(GEMM_UNITS as u32, GEMM_UNITS as u32),
                        BufferArg::from_raw_parts(self.input.0.clone(), m * k),
                        BufferArg::from_raw_parts(self.input.1.clone(), k * nc),
                        BufferArg::from_raw_parts(self.output.0.clone(), m * nc),
                        m as u32,
                        k as u32,
                        nc as u32,
                    );
                }
                Ok(())
            }
            Path::FftShipped | Path::FftPerButterfly | Path::FftTable => match self.direction {
                Direction::Synthesis => {
                    self.scatter(client, &self.input, &self.middle);
                    self.fft(client, &self.middle, &self.output, FftMode::Inverse)
                }
                Direction::Analysis => {
                    self.fft(client, &self.input, &self.middle, FftMode::Forward)?;
                    self.gather(client, &self.middle, &self.output);
                    Ok(())
                }
            },
        }
    }

    fn scatter(&self, client: &Client, from: &(Handle, Handle), to: &(Handle, Handle)) {
        let k_count = 2 * self.p + 1;
        let total = self.rings * self.n;
        let (cubes, units, threads) = elementwise_grid(total, max_units(client));
        // SAFETY: `from` holds rings K values per plane and `to` rings n; the kernel reads
        // modes[ring K + k], k < K, and writes out[i], i < rings n.
        unsafe {
            scatter_kernel::launch_unchecked::<f64>(
                client,
                CubeCount::Static(cubes, 1, 1),
                CubeDim::new_1d(units),
                BufferArg::from_raw_parts(from.0.clone(), self.rings * k_count),
                BufferArg::from_raw_parts(from.1.clone(), self.rings * k_count),
                BufferArg::from_raw_parts(to.0.clone(), total),
                BufferArg::from_raw_parts(to.1.clone(), total),
                total as u32,
                self.p as u32,
                self.n as u32,
                threads,
            );
        }
    }

    fn gather(&self, client: &Client, from: &(Handle, Handle), to: &(Handle, Handle)) {
        let k_count = 2 * self.p + 1;
        let total = self.rings * k_count;
        let (cubes, units, threads) = elementwise_grid(total, max_units(client));
        // SAFETY: `from` holds rings n values per plane and `to` rings K; the kernel reads
        // samples[ring n + s], s < n, and writes modes[i], i < rings K.
        unsafe {
            gather_kernel::launch_unchecked::<f64>(
                client,
                CubeCount::Static(cubes, 1, 1),
                CubeDim::new_1d(units),
                BufferArg::from_raw_parts(from.0.clone(), self.rings * self.n),
                BufferArg::from_raw_parts(from.1.clone(), self.rings * self.n),
                BufferArg::from_raw_parts(to.0.clone(), total),
                BufferArg::from_raw_parts(to.1.clone(), total),
                total as u32,
                self.p as u32,
                self.n as u32,
                threads,
            );
        }
    }

    fn fft(
        &self,
        client: &Client,
        from: &(Handle, Handle),
        to: &(Handle, Handle),
        mode: FftMode,
    ) -> Result<(), String> {
        let (rings, n) = (self.rings, self.n);
        match self.path {
            Path::FftShipped => cfft_launch_any_size(
                client,
                CfftBindings {
                    input_re: binding(&from.0, rings, n),
                    input_im: binding(&from.1, rings, n),
                    output_re: binding(&to.0, rings, n),
                    output_im: binding(&to.1, rings, n),
                },
                1,
                f64::elem_type_native(),
                mode,
            )
            .map_err(|e| format!("{e:?}")),
            Path::FftPerButterfly | Path::FftTable => {
                let threads = (n / 2).clamp(1, max_units(client) as usize);
                let table = self.path == Path::FftTable;
                // SAFETY: every plane holds rings n values, the table n / 2 per plane and the
                // constants one; cube w < rings reads and writes values w n … w n + n − 1,
                // and the table at t = j n / m < n / 2.
                unsafe {
                    fft_shared_kernel::launch_unchecked::<f64>(
                        client,
                        CubeCount::Static(rings as u32, 1, 1),
                        CubeDim::new_1d(threads as u32),
                        BufferArg::from_raw_parts(from.0.clone(), rings * n),
                        BufferArg::from_raw_parts(from.1.clone(), rings * n),
                        BufferArg::from_raw_parts(to.0.clone(), rings * n),
                        BufferArg::from_raw_parts(to.1.clone(), rings * n),
                        BufferArg::from_raw_parts(self.table.0.clone(), n / 2),
                        BufferArg::from_raw_parts(self.table.1.clone(), n / 2),
                        BufferArg::from_raw_parts(self.consts.clone(), 1),
                        rings as u32,
                        n,
                        n.trailing_zeros() as usize,
                        threads,
                        mode == FftMode::Inverse,
                        table,
                    );
                }
                Ok(())
            }
            _ => unreachable!(),
        }
    }

    /// The outputs of the given rings, as (re, im) of the direction's output length.
    pub fn read_rings(&self, client: &Client, rings: &[usize]) -> Result<Rings, String> {
        let (_, out_len) = self.direction.lengths(self.p, self.n);
        if self.path.is_gemm() {
            let all = read(client, &self.output.0)?;
            Ok(rings
                .iter()
                .map(|&r| {
                    let row = &all[r * 2 * out_len..(r + 1) * 2 * out_len];
                    (row[..out_len].to_vec(), row[out_len..].to_vec())
                })
                .collect())
        } else {
            let re = read(client, &self.output.0)?;
            let im = read(client, &self.output.1)?;
            Ok(rings
                .iter()
                .map(|&r| {
                    (
                        re[r * out_len..(r + 1) * out_len].to_vec(),
                        im[r * out_len..(r + 1) * out_len].to_vec(),
                    )
                })
                .collect())
        }
    }

    /// The intermediate planes of an FFT path (synthesis: the scattered modes; analysis: the
    /// spectrum before the gather), for the tests.
    pub fn read_middle(&self, client: &Client) -> Result<(Vec<f64>, Vec<f64>), String> {
        assert!(!self.path.is_gemm());
        Ok((read(client, &self.middle.0)?, read(client, &self.middle.1)?))
    }

    /// Bytes of the path's device buffers.
    pub fn bytes(&self) -> usize {
        let (in_len, out_len) = self.direction.lengths(self.p, self.n);
        let values = if self.path.is_gemm() {
            self.rings * 2 * (in_len + out_len) + 4 * in_len * out_len
        } else {
            self.rings * 2 * (in_len + self.n + out_len)
        };
        values * size_of::<f64>()
    }
}

/// The text of a panic payload.
pub fn message(panic: Box<dyn std::any::Any + Send>) -> String {
    panic
        .downcast_ref::<String>()
        .cloned()
        .or_else(|| panic.downcast_ref::<&str>().map(|s| s.to_string()))
        .unwrap_or_else(|| "panic".into())
}

/// Timing settings.
#[derive(Clone, Copy, Debug)]
pub struct Settings {
    /// Samples per time (the median is reported).
    pub samples: usize,
    /// Launches per sample are doubled until a sample takes at least this long.
    pub sample: Duration,
    /// At most this many launches per sample.
    pub max_launches: usize,
    /// A single launch longer than this is timed once and reported as it is.
    pub slow: Duration,
}

impl Default for Settings {
    fn default() -> Settings {
        Settings {
            samples: 7,
            sample: Duration::from_millis(50),
            max_launches: 1 << 12,
            slow: Duration::from_secs(2),
        }
    }
}

/// A measured time.
#[derive(Clone, Copy, Debug)]
pub struct Timed {
    /// Median time per launch sequence.
    pub median: Duration,
    /// Launch sequences per sample and samples.
    pub launches: usize,
    /// See `launches`.
    pub samples: usize,
    /// The first launch, compilation included.
    pub first: Duration,
}

fn batch(client: &Client, count: usize, prepared: &Prepared) -> Result<Duration, String> {
    let t = Instant::now();
    for _ in 0..count {
        prepared.launch(client)?;
    }
    sync(client)?;
    Ok(t.elapsed())
}

/// Times a prepared path: the median of `samples` samples, each of enough launches to take
/// at least `settings.sample`, between two syncs.
pub fn time(client: &Client, prepared: &Prepared, settings: Settings) -> Result<Timed, String> {
    sync(client)?;
    let first = batch(client, 1, prepared)?;
    let second = batch(client, 1, prepared)?;
    if second > settings.slow {
        return Ok(Timed {
            median: second,
            launches: 1,
            samples: 1,
            first,
        });
    }
    let mut count = 1;
    while count < settings.max_launches && batch(client, count, prepared)? < settings.sample {
        count *= 2;
    }
    let mut times = Vec::with_capacity(settings.samples);
    for _ in 0..settings.samples {
        times.push(batch(client, count, prepared)? / count as u32);
    }
    times.sort();
    Ok(Timed {
        median: times[times.len() / 2],
        launches: count,
        samples: times.len(),
        first,
    })
}

/// Whether `path` applies to a grid of `n` on this device (the FFT paths need a power of two;
/// the variants one cube's shared memory).
pub fn applies(client: &Client, path: Path, n: usize) -> bool {
    match path {
        Path::FftShipped => n.is_power_of_two(),
        Path::FftPerButterfly | Path::FftTable => n.is_power_of_two() && n <= max_shared_n(client),
        _ => true,
    }
}
