//! The node window against private copies (Helmholtz CH8.0a): every check on every rank, the
//! failures agreed in one all-reduce at the end so that the test fails on every rank or on none
//! (root `CLAUDE.md`, "MPI"). The crate's one MPI-initialising test.
//!
//! Run by CI at 1 rank (`cargo test`) and at 2 and 4 (`run-tests-mpi`); by hand at any count:
//!
//! ```sh
//! MPI_TESTS_ONLY=node_window .github/scripts/run-mpi-tests.sh build <list>
//! .github/scripts/run-mpi-tests.sh run <list> 2 4 6
//! ```

use mpi::collective::SystemOperation;
use mpi::environment::Threading;
use mpi::topology::SimpleCommunicator;
use mpi::traits::{Communicator, CommunicatorCollectives};
use num_complex::Complex;
use tetraleaf_node::{Node, NodeWindow, Plain, WindowError};

/// SplitMix64: a value of every bit pattern, from an index and a salt.
fn mix(i: usize, salt: u64) -> u64 {
    let mut z = (i as u64)
        .wrapping_add(salt.wrapping_mul(0x9e37_79b9_7f4a_7c15))
        .wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// The test's values: any bit pattern of the type (NaNs, signed zeros and infinities among the
/// floats), compared by bits.
trait Pattern: Plain {
    fn of(i: usize, salt: u64) -> Self;
    fn bits(self) -> u64;
}

impl Pattern for f64 {
    fn of(i: usize, salt: u64) -> Self {
        match i % 7 {
            0 => -0.0,
            1 => f64::NAN,
            _ => f64::from_bits(mix(i, salt)),
        }
    }
    fn bits(self) -> u64 {
        self.to_bits()
    }
}

impl Pattern for f32 {
    fn of(i: usize, salt: u64) -> Self {
        match i % 7 {
            0 => -0.0,
            1 => f32::from_bits(0x7fc0_1234),
            _ => f32::from_bits(mix(i, salt) as u32),
        }
    }
    fn bits(self) -> u64 {
        self.to_bits() as u64
    }
}

impl Pattern for u32 {
    fn of(i: usize, salt: u64) -> Self {
        mix(i, salt) as u32
    }
    fn bits(self) -> u64 {
        self as u64
    }
}

impl Pattern for u64 {
    fn of(i: usize, salt: u64) -> Self {
        mix(i, salt)
    }
    fn bits(self) -> u64 {
        self
    }
}

/// The other `Plain` types, by the low bits of the mix.
macro_rules! pattern {
    ($($t:ty),*) => {
        $(
            impl Pattern for $t {
                fn of(i: usize, salt: u64) -> Self {
                    mix(i, salt) as $t
                }
                fn bits(self) -> u64 {
                    self as u64
                }
            }
        )*
    };
}

pattern!(u8, i32, i64, usize);

/// The complex types (Helmholtz CH8.0c1): each part a float's pattern, the bits of both parts.
impl Pattern for Complex<f64> {
    fn of(i: usize, salt: u64) -> Self {
        Complex::new(f64::of(i, salt), f64::of(i + 3, salt ^ 0x5a5a))
    }
    fn bits(self) -> u64 {
        self.re.to_bits() ^ self.im.to_bits().rotate_left(17)
    }
}

impl Pattern for Complex<f32> {
    fn of(i: usize, salt: u64) -> Self {
        Complex::new(f32::of(i, salt), f32::of(i + 3, salt ^ 0x5a5a))
    }
    fn bits(self) -> u64 {
        u64::from(self.re.to_bits()) | (u64::from(self.im.to_bits()) << 32)
    }
}

/// Collects the failures of this rank.
struct Checks {
    rank: i32,
    failures: Vec<String>,
}

impl Checks {
    fn check(&mut self, ok: bool, what: impl FnOnce() -> String) {
        if !ok {
            let message = format!("rank {}: {}", self.rank, what());
            eprintln!("{message}");
            self.failures.push(message);
        }
    }
}

/// Sums `value` over `comm`.
fn sum(comm: &SimpleCommunicator, value: u64) -> u64 {
    let mut total = 0u64;
    comm.all_reduce_into(&value, &mut total, SystemOperation::sum());
    total
}

/// A window of `len` patterned values against a private copy, bit for bit; `fill` runs once per
/// node, on the leader.
fn window_of<T: Pattern>(
    world: &SimpleCommunicator,
    node: &Node,
    nodes: u64,
    len: usize,
    salt: u64,
    checks: &mut Checks,
) -> NodeWindow<T> {
    let mut calls = 0u64;
    let window = node
        .window::<T>(len, |values| {
            calls += 1;
            for (i, value) in values.iter_mut().enumerate() {
                *value = T::of(i, salt);
            }
        })
        .expect("a window of agreed length");
    let name = std::any::type_name::<T>();
    checks.check(calls == u64::from(node.is_leader()), || {
        format!("{name} len {len}: fill ran {calls} times on this rank")
    });
    let all_calls = sum(world, calls);
    checks.check(all_calls == nodes, || {
        format!("{name} len {len}: fill ran {all_calls} times over {nodes} nodes")
    });
    check_window(&window, node, len, salt, checks);
    window
}

/// The window's values and sizes against a private copy.
fn check_window<T: Pattern>(
    window: &NodeWindow<T>,
    node: &Node,
    len: usize,
    salt: u64,
    checks: &mut Checks,
) {
    let name = std::any::type_name::<T>();
    let private: Vec<T> = (0..len).map(|i| T::of(i, salt)).collect();
    checks.check(window.len() == len, || {
        format!("{name}: len {} for {len}", window.len())
    });
    let first = window
        .read()
        .iter()
        .zip(&private)
        .position(|(a, b)| a.bits() != b.bits());
    checks.check(first.is_none() && window.len() == private.len(), || {
        format!("{name} len {len}: value {first:?} differs from the private copy")
    });
    let bytes = len * std::mem::size_of::<T>();
    checks.check(window.bytes() == bytes, || {
        format!("{name} len {len}: bytes {} for {bytes}", window.bytes())
    });
    let own = if node.is_leader() { bytes } else { 0 };
    checks.check(window.bytes_on_rank() == own, || {
        format!(
            "{name} len {len}: bytes on rank {} for {own}",
            window.bytes_on_rank()
        )
    });
}

#[test]
fn node_window() {
    let (universe, _provided) = mpi::initialize_with_threading(Threading::Funneled)
        .expect("MPI initialises once per test executable");
    let world = universe.world();
    let mut checks = Checks {
        rank: world.rank(),
        failures: Vec::new(),
    };

    // The node: the leaders count the nodes, and the node sizes add up to the world.
    let node = Node::split(&world);
    let nodes = sum(&world, u64::from(node.is_leader()));
    let ranks = sum(
        &world,
        if node.is_leader() {
            node.size() as u64
        } else {
            0
        },
    );
    checks.check(ranks == world.size() as u64, || {
        format!("the node sizes add up to {ranks} of {} ranks", world.size())
    });
    checks.check(node.is_leader() == (node.rank() == 0), || {
        "the leader is not the node's rank 0".to_string()
    });
    if world.rank() == 0 {
        println!(
            "node_window: {} ranks on {nodes} node(s), {} on rank 0's",
            world.size(),
            node.size()
        );
    }

    // Every type and length, bit for bit; each window dropped before the next.
    for (salt, &len) in [0usize, 1, 1000, (1 << 20) + 3].iter().enumerate() {
        let salt = salt as u64;
        drop(window_of::<f64>(
            &world,
            &node,
            nodes,
            len,
            salt,
            &mut checks,
        ));
        drop(window_of::<f32>(
            &world,
            &node,
            nodes,
            len,
            salt,
            &mut checks,
        ));
        drop(window_of::<u32>(
            &world,
            &node,
            nodes,
            len,
            salt,
            &mut checks,
        ));
        drop(window_of::<u64>(
            &world,
            &node,
            nodes,
            len,
            salt,
            &mut checks,
        ));
    }

    // The other `Plain` types.
    drop(window_of::<u8>(&world, &node, nodes, 1001, 5, &mut checks));
    drop(window_of::<i32>(&world, &node, nodes, 1001, 6, &mut checks));
    drop(window_of::<i64>(&world, &node, nodes, 1001, 7, &mut checks));
    drop(window_of::<usize>(
        &world,
        &node,
        nodes,
        1001,
        8,
        &mut checks,
    ));
    drop(window_of::<Complex<f64>>(
        &world,
        &node,
        nodes,
        1001,
        9,
        &mut checks,
    ));
    drop(window_of::<Complex<f32>>(
        &world,
        &node,
        nodes,
        1001,
        10,
        &mut checks,
    ));

    // Several windows alive at once, read interleaved, dropped in creation order and in reverse.
    {
        let a = window_of::<f64>(&world, &node, nodes, 5000, 11, &mut checks);
        let b = window_of::<u32>(&world, &node, nodes, 7, 12, &mut checks);
        let c = window_of::<f32>(&world, &node, nodes, 4096, 13, &mut checks);
        check_window(&a, &node, 5000, 11, &mut checks);
        check_window(&c, &node, 4096, 13, &mut checks);
        check_window(&b, &node, 7, 12, &mut checks);
        drop(a);
        drop(b);
        drop(c);
        let d = window_of::<u64>(&world, &node, nodes, 300, 14, &mut checks);
        let e = window_of::<f64>(&world, &node, nodes, 0, 15, &mut checks);
        let f = window_of::<f64>(&world, &node, nodes, 9, 16, &mut checks);
        check_window(&d, &node, 300, 14, &mut checks);
        drop(f);
        drop(e);
        drop(d);
    }

    // Lengths that differ on the node: the error on every rank of the node, nothing allocated, and
    // a good window after it.
    let asked = if node.rank() == 1 { 101 } else { 100 };
    let result = node.window::<f64>(asked, |values| values.fill(1.0));
    if node.size() > 1 {
        checks.check(
            result.as_ref().err() == Some(&WindowError::Lengths { min: 100, max: 101 }),
            || format!("lengths 100 and 101 gave {result:?}"),
        );
    } else {
        checks.check(result.is_ok(), || {
            format!("one rank's length gave {result:?}")
        });
    }
    drop(result);
    drop(window_of::<f64>(&world, &node, nodes, 100, 21, &mut checks));

    // Too large for MPI's address range, on every rank alike, before anything is allocated.
    let result = node.window::<f64>(usize::MAX / 4, |_| {});
    checks.check(
        result.as_ref().err()
            == Some(&WindowError::TooLarge {
                len: usize::MAX / 4,
                size: 8,
            }),
        || format!("a window beyond the address range gave {result:?}"),
    );

    // Shared by reference with threads that only read (no MPI call off the main thread).
    let window = window_of::<u64>(&world, &node, nodes, 1 << 16, 31, &mut checks);
    let serial = window.read().iter().fold(0u64, |s, &v| s.wrapping_add(v));
    let sums: Vec<u64> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..4)
            .map(|_| scope.spawn(|| window.read().iter().fold(0u64, |s, &v| s.wrapping_add(v))))
            .collect();
        handles
            .into_iter()
            .map(|handle| handle.join().expect("a reading thread"))
            .collect()
    });
    checks.check(sums.iter().all(|&s| s == serial), || {
        format!("threads' sums {sums:?} for {serial}")
    });
    drop(window);

    // The owned guard (Helmholtz CH8.0b): the same values bit for bit, read on threads, and the
    // window alive while the guard holds it after its `Arc` is dropped; the guard's drop then frees
    // it, on every rank at the same point.
    let window = std::sync::Arc::new(window_of::<f64>(
        &world,
        &node,
        nodes,
        4099,
        51,
        &mut checks,
    ));
    let owned = window.read_arc();
    let same = owned
        .iter()
        .zip(window.read().iter())
        .all(|(a, b)| a.to_bits() == b.to_bits());
    checks.check(same && owned.len() == 4099, || {
        format!(
            "the owned guard's {} values differ from the guard's",
            owned.len()
        )
    });
    drop(window);
    let serial = owned.iter().fold(0u64, |s, v| s.wrapping_add(v.to_bits()));
    let sums: Vec<u64> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..4)
            .map(|_| scope.spawn(|| owned.iter().fold(0u64, |s, v| s.wrapping_add(v.to_bits()))))
            .collect();
        handles
            .into_iter()
            .map(|handle| handle.join().expect("a reading thread"))
            .collect()
    });
    checks.check(sums.iter().all(|&s| s == serial), || {
        format!("threads' sums through the owned guard {sums:?} for {serial}")
    });
    checks.check(owned.window().bytes() == 4099 * 8, || {
        format!(
            "the owned guard's window has {} bytes",
            owned.window().bytes()
        )
    });
    drop(owned);

    // A window kept past the universe: MPI_Finalize frees it, so reading it panics, and its drop
    // frees nothing. The same on every rank (no communication after the finalisation).
    let kept = window_of::<f64>(&world, &node, nodes, 10, 41, &mut checks);

    // Every rank fails or none does.
    let failures = sum(&world, checks.failures.len() as u64);
    drop(node);
    drop(world);
    drop(universe);
    let read = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| kept.read()[0]));
    drop(kept);
    assert_eq!(
        failures, 0,
        "{failures} failed checks over the ranks; this rank's: {:?}",
        checks.failures
    );
    assert!(
        read.is_err(),
        "reading a window after MPI_Finalize returned {read:?}, not a panic"
    );
}
