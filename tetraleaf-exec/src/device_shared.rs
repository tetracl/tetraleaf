//! The device plumbing both device operators share (Helmholtz CHA.8; review 2026-12-16, C18, C19):
//! Laplace's [`crate::device`] and the Helmholtz device operator (`crate::helmholtz::device`) keep
//! their device and its first error in one [`Link`], which accounts their transfers by
//! [`DataKind`], and form their point offsets, source kinds and concrete types alike.

use std::any::Any;

use tetraleaf_kernels::{Device, KernelError, SourceKind};

use crate::device::{DataKind, Traffic, TrafficByData};
use crate::fmm::FmmError;
use crate::operator::SourceType;

/// The device with the accounting of its transfers and the first failure of an
/// evaluation.
#[derive(Debug)]
pub(crate) struct Link {
    pub(crate) device: Device,
    pub(crate) traffic: TrafficByData,
    pub(crate) error: Option<KernelError>,
}

impl Link {
    /// Runs `op` on the device unless an earlier operation failed, counts its transfers
    /// as `data`, and keeps its failure.
    pub(crate) fn run<R>(
        &mut self,
        data: DataKind,
        op: impl FnOnce(&mut Device) -> Result<R, KernelError>,
    ) -> Option<R> {
        if self.error.is_some() {
            return None;
        }
        let before = self.device.counters();
        let result = op(&mut self.device);
        self.traffic
            .add(data, Traffic::between(before, self.device.counters()));
        result.map_err(|error| self.error = Some(error)).ok()
    }

    /// [`run`](Self::run) at build, where a failure ends the build.
    pub(crate) fn build<R>(
        &mut self,
        data: DataKind,
        op: impl FnOnce(&mut Device) -> Result<R, KernelError>,
    ) -> Result<R, FmmError> {
        match self.run(data, op) {
            Some(value) => Ok(value),
            None => Err(FmmError::Device(
                self.error
                    .take()
                    .map_or_else(String::new, |error| error.to_string()),
            )),
        }
    }
}

/// CSR point offsets of `counts`, as `u32`.
pub(crate) fn point_offsets(counts: &[usize]) -> Result<Vec<u32>, KernelError> {
    let mut offsets = Vec::with_capacity(counts.len() + 1);
    let mut total = 0usize;
    offsets.push(0);
    for &n in counts {
        total += n;
        offsets.push(u32::try_from(total).map_err(|_| KernelError::TooLarge {
            what: "leaf store",
            len: total,
        })?);
    }
    Ok(offsets)
}

/// The strengths of the device's source store for the host's source type (Phase 6 T8d;
/// module documentation, "Dipoles").
pub(crate) fn source_kind(sources: SourceType) -> SourceKind {
    match sources {
        SourceType::Charges => SourceKind::Charges,
        SourceType::Dipoles => SourceKind::Dipoles,
        SourceType::ChargesAndDipoles => SourceKind::ChargesAndDipoles,
    }
}

/// `value` as a `U`, where `T` and `U` are one type: `SimdScalar` is implemented for f32
/// and f64 only, so generic code that has checked the type may convert between `T` and
/// the concrete type it names.
pub(crate) fn same_type<T: 'static, U: 'static>(value: T) -> U {
    *(Box::new(value) as Box<dyn Any>)
        .downcast::<U>()
        .unwrap_or_else(|_| panic!("the two types are one"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn same_type_converts_only_between_equal_types() {
        let x: f32 = same_type::<f32, f32>(1.5);
        assert_eq!(x, 1.5);
        assert!(std::panic::catch_unwind(|| same_type::<f32, f64>(1.5)).is_err());
    }

    #[test]
    fn point_offsets_are_the_counts_prefix_sums() {
        assert_eq!(point_offsets(&[2, 0, 3]).unwrap(), vec![0, 2, 2, 5]);
        assert_eq!(point_offsets(&[]).unwrap(), vec![0]);
    }
}
