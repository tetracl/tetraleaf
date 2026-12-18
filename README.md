# tetraleaf

Fast Multipole Methods in Rust

## Optional features

The default build uses only permissively licensed dependencies (checked in CI with
`cargo deny`). `tetraleaf-exec` offers two optional FFT back ends for the φ step of the
Helmholtz FMM's diagonal form, both off by default; without them the library uses its own
transforms, and the features change no other output:

- `rustfft` (MIT OR Apache-2.0): rustfft, pure Rust;
- `fftw`: the system's FFTW through RLST (`rlst/fftw_system`; FFTW 3.3.4 or later in both
  precisions, found by pkg-config).

> **Warning: FFTW is licensed under the GNU General Public License (version 2 or later).**
> The optional `fftw` feature links FFTW and the GPL-licensed fftw-sys bindings through
> RLST. tetraleaf itself is licensed MIT OR
> Apache-2.0, but a program built with this feature links a GPL-licensed library, and
> distributing such a program is subject to the terms of the GPL unless you hold a non-free
> FFTW licence from MIT's Technology Licensing Office. Cargo enables a feature for the whole
> build when any crate in the dependency graph requests it, so check your graph (for
> example with `cargo tree -e features`). The feature is off by default; without it the
> library uses its own transforms. This note is not legal advice; check the licences that
> apply to your use.
