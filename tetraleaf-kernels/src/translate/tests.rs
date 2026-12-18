use super::call::{keeps_precision, registers_cmma};
use super::plan::{chunk_rows, chunk_rows_bound, compact_layout, library_layout, tiles_of};
use super::*;

fn info(backend: BackendKind) -> DeviceInfo {
    DeviceInfo {
        backend,
        name: "test".into(),
        compiler: "test".into(),
        cubecl_version: crate::CUBECL_VERSION,
        f32: true,
        f64: !backend.is_gpu(),
        plane_size: (32, 32),
        max_shared_memory: 32_768,
        max_units_per_cube: 1024,
        max_cube_count: (65_535, 65_535, 65_535),
        max_memory: None,
    }
}

#[test]
fn default_layouts_fit_the_order() {
    for n in [1, 4, 16, 81, 169, 441] {
        let cpu = GemmLayout::default_for(&info(BackendKind::Cpu), n);
        assert_eq!(
            cpu,
            GemmLayout::Cpu {
                block: 8.min(n as u32),
                per_unit: 4
            }
        );
        let gpu = GemmLayout::default_for(&info(BackendKind::Metal), n);
        let GemmLayout::Cube {
            rows,
            columns,
            per_unit,
        } = gpu
        else {
            panic!("{gpu}")
        };
        assert!(rows as usize >= n.min(32) && rows * columns == 64 && per_unit == 4);
        gpu.check(&info(BackendKind::Metal)).unwrap();
        let cuda = GemmLayout::default_for(&info(BackendKind::Cuda), n);
        let GemmLayout::Cube {
            rows,
            columns,
            per_unit,
        } = cuda
        else {
            panic!("{cuda}")
        };
        assert!(
            (16..=128).contains(&rows) && rows.is_power_of_two(),
            "{cuda}"
        );
        assert!(
            n.div_ceil(rows as usize) <= 4 || rows == 128,
            "{cuda} for n = {n}"
        );
        assert_eq!((rows * columns).max(rows), 64.max(rows), "{cuda}");
        assert_eq!(per_unit, 8);
        cuda.check(&info(BackendKind::Cuda)).unwrap();
    }
}

#[test]
fn scratch_budgets_follow_the_backend() {
    assert_eq!(
        default_scratch_bytes(&info(BackendKind::Cpu)),
        DEFAULT_SCRATCH_BYTES
    );
    assert_eq!(
        default_scratch_bytes(&info(BackendKind::Metal)),
        DEFAULT_SCRATCH_BYTES
    );
    let mut cuda = info(BackendKind::Cuda);
    assert_eq!(default_scratch_bytes(&cuda), CUDA_SCRATCH_BYTES);
    cuda.max_memory = Some(102_005_473_280);
    assert_eq!(default_scratch_bytes(&cuda), CUDA_SCRATCH_BYTES);
    cuda.max_memory = Some(8 << 30);
    assert_eq!(default_scratch_bytes(&cuda), 1 << 30);
    cuda.max_memory = Some(256 << 20);
    assert_eq!(default_scratch_bytes(&cuda), DEFAULT_SCRATCH_BYTES);
}

#[test]
fn tiles_cover_each_group_in_order() {
    // Groups of 0, 5, 1 and 9 columns at offsets 0, 0, 5, 6; tiles of 4.
    let runs = vec![vec![(0, 0, 0), (1, 0, 5), (2, 5, 1), (3, 6, 9)]];
    let (tiles, segments) = tiles_of(4, &runs);
    assert_eq!(segments, vec![0..6]);
    assert_eq!(
        tiles,
        vec![
            1, 0, 4, 1, 4, 1, 2, 5, 1, 3, 6, 4, 3, 10, 4, 3, 14, 1 //
        ]
    );
}

/// The rows each chunk touches: per chunk, each row with an entry in it once, from its
/// first entry in it, rows ascending; within the bound of each chunk's entries and the
/// rows.
#[test]
fn chunk_rows_list_each_row_from_its_first_entry() {
    // Three groups of 3, 2 and 3 pairs; rows 0 (groups 0, 1, 2), 1 (none), 2 (0, 2),
    // 3 (0, 1, 2). Batch positions: group 0 rows 0, 2, 3 at 0, 1, 2; group 1 rows 0, 3
    // at 3, 4; group 2 rows 0, 2, 3 at 5, 6, 7.
    let row_offsets = [0u32, 3, 3, 5, 8];
    let map = [0u32, 3, 5, 1, 6, 2, 4, 7];
    let offsets = [0u32, 3, 5, 8];
    for (max, want) in [
        // One chunk: every row with an entry, from its first.
        (8, vec![vec![(0, 0), (2, 3), (3, 5)]]),
        // Chunks 0..3, 3..6, 6..8.
        (
            3,
            vec![
                vec![(0, 0), (2, 3), (3, 5)],
                vec![(0, 1), (3, 6)],
                vec![(2, 4), (3, 7)],
            ],
        ),
        // One entry per chunk.
        (
            1,
            vec![
                vec![(0, 0)],
                vec![(2, 3)],
                vec![(3, 5)],
                vec![(0, 1)],
                vec![(3, 6)],
                vec![(0, 2)],
                vec![(2, 4)],
                vec![(3, 7)],
            ],
        ),
    ] {
        let layout = compact_layout(&offsets, max);
        let (pairs, segments) = chunk_rows(&row_offsets, &map, &layout.chunks);
        let got: Vec<Vec<(u32, u32)>> = segments
            .iter()
            .map(|r| {
                r.clone()
                    .map(|j| (pairs[2 * j], pairs[2 * j + 1]))
                    .collect()
            })
            .collect();
        assert_eq!(got, want, "chunks of {max}");
        assert!(pairs.len() / 2 <= chunk_rows_bound(&layout.chunks, 4));
    }
}

/// The shared-memory layout's cube must fit the device's shared memory: the default
/// halves its step until it does, and the check refuses one that does not.
#[test]
fn shared_layouts_fit_the_shared_memory() {
    let mut metal = info(BackendKind::Metal);
    // One unit on the CPU runtime: no barrier to spin on.
    let cpu = GemmLayout::shared_for(&info(BackendKind::Cpu), 81, Precision::F64).unwrap();
    assert!(
        matches!(
            cpu,
            GemmLayout::Shared {
                rows: 1,
                columns: 1,
                ..
            }
        ),
        "{cpu}"
    );
    for n in [1, 16, 81, 169, 361, 441] {
        for precision in [Precision::F32, Precision::F64] {
            let layout = GemmLayout::shared_for(&metal, n, precision).unwrap();
            layout.check_for(&metal, n, precision).unwrap();
            assert!(layout.shared_bytes(n, precision) <= 32_768, "{layout}");
            let GemmLayout::Shared { rows, columns, .. } = layout else {
                panic!("{layout}")
            };
            assert!(rows * columns <= SHARED_GEMM_UNITS);
        }
    }
    let big = GemmLayout::Shared {
        rows: 32,
        columns: 8,
        per_unit: 4,
        depth: 16,
    };
    // 441 rows padded to 448, 32 columns, 16 deep, 8 bytes: 61,440 bytes.
    assert_eq!(big.shared_bytes(441, Precision::F64), 61_440);
    assert!(big.check_for(&metal, 441, Precision::F64).is_err());
    metal.max_shared_memory = 232_448;
    big.check_for(&metal, 441, Precision::F64).unwrap();
    let zero = GemmLayout::Shared {
        rows: 32,
        columns: 8,
        per_unit: 4,
        depth: 0,
    };
    assert!(zero.check(&metal).is_err());
    // The fused gather and the shared-memory layout are box-major only.
    let mut settings = PlanSettings::new(81, big, GemmPolicy::HandWritten, 1 << 20);
    settings.check(&metal, Precision::F32).unwrap();
    settings.orientation = Orientation::CoefficientMajor;
    assert!(settings.check(&metal, Precision::F32).is_err());
    settings.layout = GemmLayout::default_for(&metal, 81);
    settings.check(&metal, Precision::F32).unwrap();
    settings.gather = Gather::Fused;
    assert!(settings.check(&metal, Precision::F32).is_err());
}

#[test]
fn compact_chunks_cut_batches_at_the_budget() {
    // 3 groups of 4, 0 and 7 columns; chunks of at most 5 columns.
    let layout = compact_layout(&[0, 4, 4, 11], 5);
    let entries: Vec<_> = layout.chunks.iter().map(|c| c.entries.clone()).collect();
    assert_eq!(entries, vec![0..5, 5..10, 10..11]);
    assert_eq!(layout.runs[0], vec![(0, 0, 4), (2, 4, 1)]);
    assert_eq!(layout.runs[1], vec![(2, 0, 5)]);
    assert_eq!(layout.runs[2], vec![(2, 0, 1)]);
    assert_eq!(layout.columns, 5);
    assert!(compact_layout(&[0, 0, 0], 5).chunks.is_empty());
}

#[test]
fn library_candidates_follow_the_rule() {
    let settings = |n, policy| {
        PlanSettings::new(
            n,
            GemmLayout::Cpu {
                block: 8,
                per_unit: 4,
            },
            policy,
            DEFAULT_SCRATCH_BYTES,
        )
    };
    let offsets = [0, 3, 3, 10];
    let s = settings(81, GemmPolicy::Auto);
    assert!(s.library_candidate(BackendKind::Metal, Precision::F32));
    assert!(!s.library_candidate(BackendKind::Metal, Precision::F64));
    assert!(!s.library_candidate(BackendKind::Cpu, Precision::F32));
    assert!(!settings(64, GemmPolicy::Auto).library_candidate(BackendKind::Metal, Precision::F32));
    assert!(
        !settings(81, GemmPolicy::HandWritten)
            .library_candidate(BackendKind::Metal, Precision::F32)
    );
    // One chunk of the three groups padded to 7 columns each.
    let layout = s
        .library_layout(BackendKind::Metal, Precision::F32, &offsets)
        .unwrap();
    assert_eq!(layout.chunks.len(), 1);
    assert_eq!(layout.columns, 21);
    assert!(
        s.library_layout(BackendKind::Metal, Precision::F32, &[0, 0, 0])
            .is_none()
    );
    // Three tiles, 21 padded sources, and with the reduction by chunk at most 5 of the
    // 5 rows in the one chunk, two indices each; without, no rows.
    let size = s.size(BackendKind::Metal, Precision::F32, &offsets, 5);
    assert_eq!(size.columns, 21);
    assert_eq!(size.bytes, 4 * (3 * 3 + 21 + 2 * 5));
    let walk = PlanSettings {
        reduction: Reduction::Walk,
        ..s
    };
    assert_eq!(
        walk.size(BackendKind::Metal, Precision::F32, &offsets, 5)
            .bytes,
        4 * (3 * 3 + 21)
    );
}

/// The library's chunks: contiguous runs of groups from a group with a column to the
/// last with one, padded to the run's widest batch within the budget; a group wider
/// than the budget alone, in pieces.
#[test]
fn library_chunks_pad_runs_of_groups() {
    // Groups of 0, 4, 2, 0, 3, 0, 9 and 0 columns.
    let offsets = [0, 0, 4, 6, 6, 9, 9, 18, 18];
    // (entries, first group, groups, columns per group, padded sources) per chunk.
    type Summary = (Range<usize>, usize, usize, usize, Range<usize>);
    let summary = |max: usize| -> Vec<Summary> {
        library_layout(&offsets, max)
            .chunks
            .into_iter()
            .map(|c| (c.entries, c.first_group, c.groups, c.padded, c.sources))
            .collect()
    };
    // Everything fits: groups 1 to 6, six groups of 9 columns.
    assert_eq!(summary(100), vec![(0..18, 1, 6, 9, 0..54)]);
    // At most 16 columns: groups 1 to 4 (4 groups of 4); group 6 alone (9).
    assert_eq!(
        summary(16),
        vec![(0..9, 1, 4, 4, 0..16), (9..18, 6, 1, 9, 16..25)]
    );
    // At most 4 columns: group 1 alone; group 2 alone (groups 2 to 4 would be three
    // groups of 3); group 4 alone; group 6, wider than 4, in pieces of 4, 4 and 1.
    assert_eq!(
        summary(4),
        vec![
            (0..4, 1, 1, 4, 0..4),
            (4..6, 2, 1, 2, 4..6),
            (6..9, 4, 1, 3, 6..9),
            (9..13, 6, 1, 4, 9..13),
            (13..17, 6, 1, 4, 13..17),
            (17..18, 6, 1, 1, 17..18),
        ]
    );
    let layout = library_layout(&offsets, 4);
    assert_eq!(layout.columns, 4);
    assert!(layout.runs.iter().all(Vec::is_empty));
    assert!(library_layout(&[0, 0, 0], 4).chunks.is_empty());
}

#[test]
fn library_strides_align_every_matrix() {
    assert_eq!(library_stride(81, Precision::F32), 6592);
    assert_eq!(library_stride(81, Precision::F64), 6592);
    assert_eq!(library_stride(16, Precision::F32), 256);
    assert_eq!(library_stride(1, Precision::F64), 32);
    for n in [1, 4, 81, 169, 441] {
        for precision in [Precision::F32, Precision::F64] {
            let bytes = library_stride(n, precision) * value_bytes(precision);
            assert_eq!(bytes % LIBRARY_TABLE_ALIGNMENT, 0);
            assert!(library_stride(n, precision) >= n * n);
        }
    }
}

/// The guard rejects a strategy whose resolved inputs or accumulator lose precision:
/// TF32 or F16 stage or register types for f32 data.
#[test]
fn the_input_precision_guard_rejects_lower_precisions() {
    let f32_elem = f32::elem_type_native();
    let all = MatmulElems::from_single_dtype(f32_elem);
    assert_eq!(keeps_precision(&all, f32_elem), Ok(()));
    let tf32 = ElemType::Float(cubecl::ir::FloatKind::TF32);
    let f16 = ElemType::Float(cubecl::ir::FloatKind::F16);
    for lowered in [
        MatmulElems {
            lhs_stage: tf32,
            rhs_stage: tf32,
            ..all.clone()
        },
        MatmulElems {
            lhs_register: tf32,
            ..all.clone()
        },
        MatmulElems {
            rhs_register: f16,
            ..all.clone()
        },
        MatmulElems {
            acc_register: f16,
            ..all.clone()
        },
    ] {
        assert!(keeps_precision(&lowered, f32_elem).is_err(), "{lowered:?}");
    }
}

/// The guard's second part: a device whose CMMA forms take f32 only as TF32 (CUDA
/// with CubeCL 0.11.0) is rejected for f32, one with an f32 form is accepted, and f64
/// needs an f64 form.
#[test]
fn the_input_precision_guard_needs_a_cmma_form_of_the_precision() {
    let float = |kind| ElemType::Float(kind);
    let form = |a, cd, (m, n, k)| MmaConfig {
        a_type: a,
        b_type: a,
        cd_type: cd,
        m,
        n,
        k,
    };
    let (f16, tf32, f32_elem, f64_elem) = (
        float(cubecl::ir::FloatKind::F16),
        float(cubecl::ir::FloatKind::TF32),
        f32::elem_type_native(),
        f64::elem_type_native(),
    );
    let mut cuda = BTreeSet::from([
        form(f16, f32_elem, (16, 16, 16)),
        form(tf32, f32_elem, (16, 16, 8)),
    ]);
    assert!(registers_cmma(&cuda, f32_elem).is_err());
    assert!(registers_cmma(&cuda, f64_elem).is_err());
    assert!(registers_cmma(&BTreeSet::new(), f32_elem).is_err());
    cuda.insert(form(f32_elem, f32_elem, (8, 8, 8)));
    assert_eq!(registers_cmma(&cuda, f32_elem), Ok(()));
    assert!(registers_cmma(&cuda, f64_elem).is_err());
}
