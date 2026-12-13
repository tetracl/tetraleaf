//! Spike S5 (Helmholtz CH0.5): cubek-fft for the φ step of the diagonal form, against the φ
//! transform written as a GEMM, in f64 on the device (proposal §6.5 "Transforms", §6.7
//! "Device: cubek-fft, after spike S5", §10 CH0.5, §12 D10).
//!
//! # The transforms
//!
//! A box's signature has R = 2P − 1 rings (P = p + 1) of N azimuthal samples; its modes are
//! K = 2p + 1 per ring, μ = −p … p, mode k at μ = k − p, which the φ step puts in slot
//! μ mod N (S9's definitions, `spikes/fft-plans`):
//!
//! - **synthesis** (S → F's φ step): F(φⱼ) = Σ_μ c_μ e^{+iμφⱼ}, φⱼ = 2πj / N;
//! - **analysis** (F → R's): c_μ = Σⱼ F(φⱼ) e^{−iμφⱼ}.
//!
//! Neither is scaled. A batch is M rings, every ring transformed alike.
//!
//! # The paths ([`device::Path`])
//!
//! - the **GEMM**: one real GEMM per batch and direction, the ring's real and imaginary parts
//!   adjacent in a row: [M × 2K] · [2K × 2N] (synthesis) or [M × 2N] · [2N × 2K] (analysis),
//!   on the host's grid N (the census's "as built"); through cubek-matmul (a named strategy)
//!   or the spike's shared-memory tiled kernel ([`kernels`]);
//! - **cubek-fft** 0.3.1 as shipped: the modes scattered into zeroed planes of the power of two
//!   N₂ ≥ N, `cfft` along the last dimension, the slots gathered for analysis;
//! - two **variants** of cubek-fft's shared-memory kernel ([`kernels::fft_shared_kernel`]): the same
//!   per-butterfly cos and sin with 2π in f64 instead of f32 (cubek-fft 0.3.1 casts
//!   `core::f32::consts::PI`), and twiddles read from a table.
//!
//! # References ([`host`])
//!
//! The DFT as a sum in f64 (the product) and in double-double (`tetraleaf-spike-truncation`'s
//! `Dd`), each with the angle's index reduced exactly (t = μ j mod N).

pub mod cases;
pub mod device;
pub mod host;
pub mod kernels;
pub mod run;
