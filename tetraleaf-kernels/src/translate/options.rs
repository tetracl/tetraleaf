//! The choices of a grouped translation (Helmholtz CHA.8, moved from `translate.rs` unchanged): the
//! hand-written GEMM's [`GemmLayout`], the [`Orientation`], [`Gather`], [`Reduction`], [`GemmPolicy`],
//! [`Gemm`] and [`Accumulate`].

use super::*;

/// The layout of the hand-written GEMM (module documentation, "The hand-written GEMM").
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum GemmLayout {
    /// One cube per tile of `columns · per_unit` columns, `rows × columns` units: unit
    /// (u, v) owns rows u, u + `rows`, … of the tile's columns v · `per_unit` onwards.
    Cube {
        /// Units along the rows, at least 1.
        rows: u32,
        /// Units along the columns, at least 1.
        columns: u32,
        /// Columns per unit, at least 1.
        per_unit: u32,
    },
    /// One cube of one unit per core, each a contiguous range of tiles of `per_unit`
    /// columns, the rows in blocks of `block`.
    Cpu {
        /// Rows per block, at least 1.
        block: u32,
        /// Columns per tile, at least 1.
        per_unit: u32,
    },
    /// The shared-memory-tiled kernel (Phase 6 T7; module documentation, "The
    /// shared-memory GEMM"): one cube per tile of `columns · per_unit` columns, `rows ×
    /// columns` units; per step of `depth` k the cube stages the table's `depth` columns
    /// and the tile's `depth` rows of X in shared memory, and unit (u, v) accumulates the
    /// rows u, u + `rows`, … of the columns v, v + `columns`, … of the tile. Box-major.
    Shared {
        /// Units along the rows, at least 1.
        rows: u32,
        /// Units along the columns, at least 1.
        columns: u32,
        /// Columns per unit, at least 1.
        per_unit: u32,
        /// The k of one staged step, at least 1.
        depth: u32,
    },
}

impl GemmLayout {
    /// The default layout of a device for tables of order n: [`Cpu`](Self::Cpu) on the
    /// CPU runtime with blocks of [`CPU_GEMM_BLOCK`] rows (at most n) and
    /// [`GEMM_COLUMNS_PER_UNIT`] columns; on Metal [`Cube`](Self::Cube) with up to
    /// [`GPU_GEMM_ROWS`] units along the rows (the next power of two at or above n, if
    /// smaller), [`GPU_GEMM_UNITS`] units in all and [`GEMM_COLUMNS_PER_UNIT`] columns per
    /// unit (design §6.5); on CUDA [`Cube`](Self::Cube) with the power of two at or above
    /// n / [`CUDA_GEMM_ROWS_PER_UNIT`] units along the rows (from [`CUDA_GEMM_MIN_ROWS`] to
    /// [`CUDA_GEMM_MAX_ROWS`]), [`CUDA_GEMM_UNITS`] units in all (more if the rows need
    /// them) and [`CUDA_GEMM_COLUMNS_PER_UNIT`] columns per unit (Phase 4S T7). Every
    /// layout gives the same bits (one accumulator per output, k ascending).
    pub fn default_for(info: &DeviceInfo, n: usize) -> Self {
        let max_units = info.max_units_per_cube.max(1);
        match info.backend {
            BackendKind::Cpu => Self::Cpu {
                block: CPU_GEMM_BLOCK.min(n.max(1) as u32),
                per_unit: GEMM_COLUMNS_PER_UNIT,
            },
            BackendKind::Metal => {
                let units = GPU_GEMM_UNITS.min(max_units);
                let rows = GPU_GEMM_ROWS
                    .min(n.max(1).next_power_of_two() as u32)
                    .min(units);
                Self::Cube {
                    rows,
                    columns: (units / rows).max(1),
                    per_unit: GEMM_COLUMNS_PER_UNIT,
                }
            }
            // Measured on the H100 (CUDA_GEMM_COLUMNS_PER_UNIT).
            BackendKind::Cuda => {
                let rows = (n
                    .max(1)
                    .div_ceil(CUDA_GEMM_ROWS_PER_UNIT)
                    .next_power_of_two() as u32)
                    .clamp(CUDA_GEMM_MIN_ROWS, CUDA_GEMM_MAX_ROWS)
                    .min(max_units);
                Self::Cube {
                    rows,
                    columns: (CUDA_GEMM_UNITS.min(max_units) / rows).max(1),
                    per_unit: CUDA_GEMM_COLUMNS_PER_UNIT,
                }
            }
        }
    }

    /// The columns of one tile: `columns · per_unit` for the cube layout, `per_unit` for
    /// the CPU layout.
    pub fn tile(self) -> usize {
        match self {
            Self::Cube {
                columns, per_unit, ..
            }
            | Self::Shared {
                columns, per_unit, ..
            } => columns as usize * per_unit as usize,
            Self::Cpu { per_unit, .. } => per_unit as usize,
        }
    }

    /// The default shared-memory layout of a device for tables of order n (Phase 6 T7): on
    /// a GPU [`SHARED_GEMM_UNITS`] units, the rows the power of two at or above n /
    /// [`SHARED_GEMM_ROWS_PER_UNIT`] (16 to [`SHARED_GEMM_MAX_ROWS`], at most the units),
    /// [`SHARED_GEMM_COLUMNS_PER_UNIT`] columns per unit; on the CPU runtime, where it runs
    /// for correctness only, one unit of [`SHARED_GEMM_COLUMNS_PER_UNIT`] columns: the CPU
    /// runtime's `sync_cube` is a yielding spin barrier, and with several ranks on a node a
    /// cube of several units waits on descheduled threads (Phase 6 T7: `tests/mpi_exec.rs`
    /// with the CPU runtime at 4 ranks on the M3 Max took 6,420 s with 4 × 2 units, against
    /// 46 s without the shared layout; the kernel tests name multi-unit layouts themselves);
    /// each with the deepest step of [`SHARED_GEMM_DEPTH`] or less that fits the device's
    /// shared memory in `precision`. `None` if no step fits.
    pub fn shared_for(info: &DeviceInfo, n: usize, precision: Precision) -> Option<Self> {
        let max_units = info.max_units_per_cube.max(1);
        let (rows, units) = if info.backend.is_gpu() {
            let units = SHARED_GEMM_UNITS.min(max_units);
            let rows = (n
                .max(1)
                .div_ceil(SHARED_GEMM_ROWS_PER_UNIT)
                .next_power_of_two() as u32)
                .clamp(16, SHARED_GEMM_MAX_ROWS)
                .min(units);
            (rows, units)
        } else {
            (1, 1)
        };
        let mut depth = SHARED_GEMM_DEPTH;
        loop {
            let layout = Self::Shared {
                rows,
                columns: (units / rows).max(1),
                per_unit: SHARED_GEMM_COLUMNS_PER_UNIT,
                depth,
            };
            if layout.check_for(info, n, precision).is_ok() {
                return Some(layout);
            }
            if depth == 1 {
                return None;
            }
            depth /= 2;
        }
    }

    /// The bytes of shared memory a cube of this layout uses at order n in `precision`: 0
    /// but for [`Shared`](Self::Shared), whose step of `depth` holds the table's rows,
    /// padded to `rows` times the rows per unit, and the tile's columns.
    pub fn shared_bytes(self, n: usize, precision: Precision) -> usize {
        match self {
            Self::Shared { rows, depth, .. } => {
                let padded = n.max(1).div_ceil(rows.max(1) as usize) * rows as usize;
                depth as usize * (padded + self.tile()) * value_bytes(precision)
            }
            _ => 0,
        }
    }

    /// [`check`](Self::check), and that the shared memory of a cube at order n in
    /// `precision` ([`shared_bytes`](Self::shared_bytes)) fits the device.
    ///
    /// # Errors
    ///
    /// [`KernelError::UnsupportedLayout`] as [`check`](Self::check), or for more shared
    /// memory than the device has per cube.
    pub fn check_for(
        self,
        info: &DeviceInfo,
        n: usize,
        precision: Precision,
    ) -> Result<(), KernelError> {
        self.check(info)?;
        let bytes = self.shared_bytes(n, precision);
        if bytes > info.max_shared_memory {
            return Err(KernelError::UnsupportedLayout {
                layout: self.to_string(),
                reason: format!(
                    "{bytes} bytes of shared memory per cube at order {n} in {precision:?}, \
                     the device has {}",
                    info.max_shared_memory
                ),
            });
        }
        Ok(())
    }

    /// Checks that the device can run the layout.
    ///
    /// # Errors
    ///
    /// [`KernelError::UnsupportedLayout`] for a zero parameter, or a cube of more units
    /// than the device allows per cube.
    pub fn check(self, info: &DeviceInfo) -> Result<(), KernelError> {
        let refuse = |reason: String| {
            Err(KernelError::UnsupportedLayout {
                layout: self.to_string(),
                reason,
            })
        };
        match self {
            Self::Cube {
                rows,
                columns,
                per_unit,
            }
            | Self::Shared {
                rows,
                columns,
                per_unit,
                depth: 1..,
            } => {
                if rows == 0 || columns == 0 || per_unit == 0 {
                    return refuse("a zero parameter".into());
                }
                let units = u64::from(rows) * u64::from(columns);
                if units > u64::from(info.max_units_per_cube) {
                    return refuse(format!(
                        "{units} units per cube, the device allows {}",
                        info.max_units_per_cube
                    ));
                }
                Ok(())
            }
            Self::Shared { depth: 0, .. } => refuse("a zero parameter".into()),
            Self::Cpu { block, per_unit } => {
                if block == 0 || per_unit == 0 {
                    refuse("a zero parameter".into())
                } else {
                    Ok(())
                }
            }
        }
    }
}

impl fmt::Display for GemmLayout {
    /// `cube(32 x 2 units, 4 columns per unit)` or `cpu(blocks of 8 rows, 4 columns)`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Cube {
                rows,
                columns,
                per_unit,
            } => write!(
                f,
                "cube({rows} x {columns} units, {per_unit} columns per unit)"
            ),
            Self::Cpu { block, per_unit } => {
                write!(f, "cpu(blocks of {block} rows, {per_unit} columns)")
            }
            Self::Shared {
                rows,
                columns,
                per_unit,
                depth,
            } => write!(
                f,
                "shared({rows} x {columns} units, {per_unit} columns per unit, depth {depth})"
            ),
        }
    }
}

/// The layout of a chunk's gathered inputs X and products Y (module documentation,
/// "Orientation"; Phase 4 T12).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Orientation {
    /// Each column's n coefficients contiguous, as in a level buffer: read row-major, X is
    /// k × n and the GEMM has M = columns, N = n (device-path.md §6.4). The default.
    #[default]
    BoxMajor,
    /// Each coefficient's values across the columns of a block contiguous: X is n × w per
    /// block of w columns (the whole chunk for the hand-written kernel, one group's padded
    /// batch for the library), the spike's orientation with M = n, N = columns.
    CoefficientMajor,
}

impl fmt::Display for Orientation {
    /// `box-major` or `coefficient-major`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::BoxMajor => "box-major",
            Self::CoefficientMajor => "coefficient-major",
        })
    }
}

/// How the hand-written GEMM of a [`GroupedPlan`] gets its input columns (module
/// documentation, "The fused gather"; Phase 6 T7, C6.1).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Gather {
    /// A gather launch copies the chunk's input columns into X, which the GEMM reads
    /// (structure (B) of device-path.md §6.4). The default.
    #[default]
    Separate,
    /// The GEMM reads each column straight from the input through the batch's source
    /// index: no gather launch and no X. The same values in the same order, so the same
    /// bits. Box-major and the hand-written kernel only: the library GEMM reads strided
    /// tensors and keeps the separate gather.
    Fused,
}

impl fmt::Display for Gather {
    /// `separate gather` or `fused gather`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Separate => "separate gather",
            Self::Fused => "fused gather",
        })
    }
}

/// How the reduction of [`Accumulate::Rows`] finds a chunk's entries (module
/// documentation, "The reduction by chunk"; Phase 6 T7).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Reduction {
    /// Over the rows the chunk touches, each from its first entry in the chunk (listed at
    /// build): every entry is visited once per level call whatever the chunks. The
    /// default.
    #[default]
    ByChunk,
    /// Over every row, each walking all its entries and adding those in the chunk: every
    /// entry is visited once per chunk (Phase 4's reduction, kept as the trusted
    /// counterpart and for measurement). The same additions in the same order, so the
    /// same bits.
    Walk,
}

impl fmt::Display for Reduction {
    /// `reduction by chunk` or `reduction walking every row`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::ByChunk => "reduction by chunk",
            Self::Walk => "reduction walking every row",
        })
    }
}

/// Which GEMMs a [`GroupedPlan`] may use.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum GemmPolicy {
    /// The rule of design §6.5: the library in f32 at p ≥ 8 on a GPU backend where it
    /// passes the checks of the module documentation ("The library GEMM"), the
    /// hand-written kernel otherwise.
    #[default]
    Auto,
    /// Always the hand-written kernel.
    HandWritten,
}

/// The GEMM a [`GroupedPlan`] runs, fixed at build.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Gemm {
    /// The hand-written kernel in this layout.
    HandWritten(GemmLayout),
    /// `cubek-matmul` with `Strategy::MultiLevel(SimpleCyclicCmma)`, one batched launch of
    /// the padded batches.
    Library,
}

impl fmt::Display for Gemm {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::HandWritten(layout) => write!(f, "hand-written {layout}"),
            Self::Library => f.write_str("library (matmul_simple_cyclic_cmma)"),
        }
    }
}

/// How a level call adds its products into the output (module documentation).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Accumulate {
    /// A reduction per target in row order: M2M (up to eight children per parent) and
    /// M2L.
    Rows,
    /// A scatter-add of each product into its target, for views whose targets are
    /// distinct over the level (L2L). With the library's padded layout the reduction
    /// runs instead, which adds the single product the same way.
    Scatter,
}
