//! A finalisation with a read guard alive aborts the process (Helmholtz CH8.0a, question 1 of its PR;
//! `tetraleaf-node/src/window.rs`, "Finalisation").
//!
//! The test runs itself again as a child process, which initialises MPI on its own (a singleton),
//! makes a window, takes a read guard and drops the universe while the guard lives: the child must die
//! of `SIGABRT` with the guard's message, never return. A second child drops its guard first and must
//! exit cleanly. A third and fourth take the owned guard (Helmholtz CH8.0b) and a `NodeBuffer`'s guard
//! (Helmholtz CH8.0c2a). The parent never initialises MPI, so it runs under `cargo test` alone; under `mpirun`
//! it skips (a child of a launched rank would join the launch's job).

use std::io::Read;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

use mpi::traits::Communicator;
use tetraleaf_node::Node;

/// The environment variable that makes the test a child, and which scenario it runs.
const CHILD: &str = "TETRALEAF_NODE_FINALIZE_CHILD";
/// The message `on_finalize` prints before it aborts.
const MESSAGE: &str = "aborting before MPI frees the windows they read";

/// The child: a window, a guard, and the universe dropped with the guard alive (`live`) or after it;
/// with `owned`, the guard is the owned one (`read_arc`, Helmholtz CH8.0b) and the window's `Arc` is
/// dropped first, so the guard alone holds the window.
fn child(live: bool, owned: bool) {
    let universe = mpi::initialize().expect("the child initialises MPI once");
    let world = universe.world();
    let node = Node::split(&world);
    let window = node
        .window::<f64>(16, |values| values.fill(2.0))
        .expect("a window of one rank");
    if owned {
        let guard = std::sync::Arc::new(window).read_arc();
        assert_eq!(guard[15], 2.0);
        eprintln!("child: rank {}, owned guard taken", world.rank());
        drop(node);
        // MPI_Finalize with the owned guard alive: on_finalize aborts here.
        drop(universe);
        eprintln!("child: finalised with a guard alive, {}", guard[0]);
        return;
    }
    let guard = window.read();
    assert_eq!(guard[15], 2.0);
    eprintln!(
        "child: rank {} of {}, guard taken",
        world.rank(),
        world.size()
    );
    if !live {
        drop(guard);
        drop(node);
        drop(universe);
        drop(window);
        eprintln!("child: finalised with no guard alive");
        return;
    }
    drop(node);
    // MPI_Finalize with the guard alive: on_finalize aborts here.
    drop(universe);
    // Not reached; if it were, the slice below would read freed memory.
    eprintln!("child: finalised with a guard alive, {}", guard[0]);
}

/// The child with a `NodeBuffer`'s guard alive at `MPI_Finalize` (Helmholtz CH8.0c2a): it aborts as
/// with a window's.
fn buffer_child() {
    let universe = mpi::initialize().expect("the child initialises MPI once");
    let world = universe.world();
    let node = Node::split(&world);
    let mut buffer = node.buffer::<f64>(16).expect("a buffer of one rank");
    buffer.write(|own| own.fill(3.0));
    let guard = buffer.read();
    assert_eq!(guard[15], 3.0);
    eprintln!("child: rank {}, buffer guard taken", world.rank());
    drop(node);
    // MPI_Finalize with the buffer's guard alive: on_finalize aborts here.
    drop(universe);
    eprintln!("child: finalised with a guard alive, {}", guard[0]);
}

/// The child that panics with a window alive (Helmholtz CH8.0b): the window's drop, during the
/// unwinding, aborts the process rather than wait in `MPI_Win_free`.
fn panicking_child() {
    let universe = mpi::initialize().expect("the child initialises MPI once");
    let node = Node::split(&universe.world());
    let window = node
        .window::<f64>(16, |values| values.fill(2.0))
        .expect("a window of one rank");
    eprintln!("child: window made, panicking");
    let _kept = (&universe, &node, &window);
    panic!("child: a panic with a window alive");
}

/// Runs this executable as a child of the scenario, at most two minutes; its exit status and stderr.
fn run_child(scenario: &str) -> (std::process::ExitStatus, String) {
    let exe = std::env::current_exe().expect("the test executable");
    let mut child = Command::new(exe)
        .args([
            "--exact",
            "finalize_guard",
            "--nocapture",
            "--test-threads=1",
        ])
        .env(CHILD, scenario)
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .expect("the child starts");
    let start = Instant::now();
    let status = loop {
        if let Some(status) = child.try_wait().expect("the child's status") {
            break status;
        }
        if start.elapsed() > Duration::from_secs(120) {
            child.kill().ok();
            panic!("the {scenario} child ran longer than 120 s");
        }
        std::thread::sleep(Duration::from_millis(50));
    };
    let mut stderr = String::new();
    child
        .stderr
        .take()
        .expect("the child's stderr")
        .read_to_string(&mut stderr)
        .expect("the child's stderr as text");
    (status, stderr)
}

#[test]
fn finalize_guard() {
    match std::env::var(CHILD).as_deref() {
        Ok("live") => return child(true, false),
        Ok("dropped") => return child(false, false),
        Ok("owned") => return child(true, true),
        Ok("panicking") => return panicking_child(),
        Ok("buffer") => return buffer_child(),
        _ => {}
    }
    if std::env::var_os("OMPI_COMM_WORLD_SIZE").is_some() || std::env::var_os("PMIX_RANK").is_some()
    {
        println!("finalize_guard: skipped under mpirun (the parent must not be a launched rank)");
        return;
    }

    let (status, stderr) = run_child("dropped");
    assert!(
        status.success() && stderr.contains("finalised with no guard alive"),
        "the child that dropped its guard before MPI_Finalize: {status}\n{stderr}"
    );

    for (scenario, taken) in [
        ("live", "guard taken"),
        ("owned", "owned guard taken"),
        ("buffer", "buffer guard taken"),
    ] {
        let (status, stderr) = run_child(scenario);
        assert!(
            !status.success() && stderr.contains(taken),
            "the {scenario} child with a guard alive at MPI_Finalize did not fail after taking it: \
             {status}\n{stderr}"
        );
        assert!(
            stderr.contains(MESSAGE) && !stderr.contains("finalised with a guard alive"),
            "the {scenario} child with a guard alive at MPI_Finalize did not abort in the guard: \
             {status}\n{stderr}"
        );
        #[cfg(unix)]
        {
            use std::os::unix::process::ExitStatusExt;
            assert_eq!(
                status.signal(),
                Some(6),
                "the {scenario} child with a guard alive died of {status}, not SIGABRT\n{stderr}"
            );
        }
    }
    let (status, stderr) = run_child("panicking");
    assert!(
        !status.success()
            && stderr.contains("window made, panicking")
            && stderr.contains("dropped while its thread panics"),
        "the child that panics with a window alive did not abort in the window's drop: \
         {status}\n{stderr}"
    );
    #[cfg(unix)]
    {
        use std::os::unix::process::ExitStatusExt;
        assert_eq!(
            status.signal(),
            Some(6),
            "the panicking child died of {status}, not SIGABRT\n{stderr}"
        );
    }
}
