//! Emit the MPI cases for M1 A13. Use a fresh output directory on each
//! side. Each rank appends in scenario order, including zero-length slices.

use mpi::collective::SystemOperation;
use mpi::topology::SimpleCommunicator;
use mpi::traits::{Communicator, CommunicatorCollectives};
use std::io::Write;

pub fn record(suite: &str, comm: &SimpleCommunicator, words: &[u64]) {
    let Some(dir) = std::env::var_os("M1_LAPLACE") else {
        return;
    };
    let path =
        std::path::PathBuf::from(dir).join(format!("{suite}-{}.{}", comm.size(), comm.rank()));
    let write = || -> std::io::Result<()> {
        let mut file = std::io::BufWriter::new(
            std::fs::OpenOptions::new()
                .create(true)
                .append(true)
                .open(&path)?,
        );
        file.write_all(&(words.len() as u64).to_le_bytes())?;
        for word in words {
            file.write_all(&word.to_le_bytes())?;
        }
        file.flush()
    };
    let mut ok = false;
    comm.all_reduce_into(&write().is_ok(), &mut ok, SystemOperation::logical_and());
    assert!(ok, "writing {path:?}");
}
