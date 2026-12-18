//! The row slices of Batched's level call (Helmholtz CH4.0f, `batched_row_slices` and
//! `batched_row_cuts`): no split on one thread or where a level has as many full blocks as
//! threads, else ⌈threads / blocks⌉ within 1 to ⌊n / `M2L_ROW_GROUP`⌋; the cuts from 0 to n,
//! strictly ascending, at whole groups where n holds one per slice. The level call's bits are
//! `tests/helmholtz_m2l.rs`' and `tests/helmholtz_yukawa.rs`' (`check_batched_term`): a level
//! call needs a plan, so MPI.

use tetraleaf_exec::helmholtz::rules::{M2L_ROW_GROUP, batched_row_cuts, batched_row_slices};
use tetraleaf_exec::operator::M2L_BLOCK_TARGETS;

#[test]
fn the_rule_of_the_row_slices() {
    for n in [1_usize, 31, 32, 64, 100, 121, 441, 1024, 4096] {
        for threads in [1_usize, 2, 8, 40, 72] {
            for boxes in [0_usize, 1, 8, 63, 64, 65, 512, 2560, 4096, 32768] {
                let blocks = boxes.div_ceil(M2L_BLOCK_TARGETS).max(1);
                let expected = if threads <= 1 || blocks >= threads {
                    1
                } else {
                    threads.div_ceil(blocks).min(n / M2L_ROW_GROUP).max(1)
                };
                assert_eq!(
                    batched_row_slices(boxes, threads, n),
                    expected,
                    "{boxes} boxes, {threads} threads, n = {n}"
                );
            }
        }
    }
    // W1's batched levels at 40 threads: 64 boxes and n = 121 (p = 10): 3 slices; 512 boxes
    // (8 blocks) and n = 441 (p = 20): 5; 4,096 boxes: none.
    assert_eq!(batched_row_slices(64, 40, 121), 3);
    assert_eq!(batched_row_slices(512, 40, 441), 5);
    assert_eq!(batched_row_slices(4096, 40, 441), 1);
}

#[test]
fn the_cuts_cover_the_rows() {
    for n in [1, 2, 31, 32, 33, 121, 441, 1024] {
        for slices in [1_usize, 2, 3, 5, 7, 40, 2000] {
            let cuts = batched_row_cuts(n, slices);
            assert_eq!(cuts.first(), Some(&0), "n = {n}, {slices} slices");
            assert_eq!(cuts.last(), Some(&n), "n = {n}, {slices} slices");
            assert!(cuts.windows(2).all(|w| w[0] < w[1]), "n = {n}: {cuts:?}");
            assert!(cuts.len() - 1 <= slices.max(1), "n = {n}: {cuts:?}");
            if n / M2L_ROW_GROUP >= slices {
                assert_eq!(cuts.len() - 1, slices, "n = {n}: {cuts:?}");
                assert!(
                    cuts[..slices].iter().all(|c| c % M2L_ROW_GROUP == 0),
                    "n = {n}: {cuts:?} not at whole groups"
                );
            }
        }
    }
    assert_eq!(batched_row_cuts(121, 3), [0, 32, 64, 121]);
}
