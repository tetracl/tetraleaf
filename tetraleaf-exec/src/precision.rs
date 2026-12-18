//! The scalar's precision, decided in one place (review 2026-12-14, C17; review 2026-12-06, C9).
//!
//! `T: SimdScalar` is f32 or f64 (tetraleaf-simd seals the trait), but a generic function cannot
//! name `T`'s concrete type. Where a step needs it (a table store per precision, a node window of
//! the concrete type, the φ step's FFT plans, the device's f64 check), it asks [`of`] and moves
//! values across with [`cast`] or [`cast_ref`]. No other module compares `TypeId`s or downcasts a
//! scalar-generic value (`tetraleaf-exec/CLAUDE.md`). A sealed precision trait would replace this
//! with methods on the scalar, at the cost of rebinding every Helmholtz item from `SimdScalar` to
//! it. Helmholtz CH7.7 (the f32 device path) kept this module: the device operator is generic over
//! `DeviceScalar` and needed only two two-arm dispatches here (the driver and the device's opening).

use std::any::{Any, TypeId};

/// The two precisions of `SimdScalar`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Width {
    /// f32.
    F32,
    /// f64.
    F64,
}

/// The precision of `T`, a `SimdScalar` (f32 or f64).
///
/// # Panics
/// If `T` is neither f32 nor f64.
pub(crate) fn of<T: 'static>() -> Width {
    if TypeId::of::<T>() == TypeId::of::<f64>() {
        Width::F64
    } else if TypeId::of::<T>() == TypeId::of::<f32>() {
        Width::F32
    } else {
        unreachable!("SimdScalar is f32 or f64")
    }
}

/// `value` as the type `U`, which is `T` (a type built for the concrete precision handed back at
/// the generic one).
///
/// # Panics
/// If `U` is not `T`.
pub(crate) fn cast<T: 'static, U: 'static>(value: T) -> U {
    *(Box::new(value) as Box<dyn Any>)
        .downcast::<U>()
        .unwrap_or_else(|_| panic!("the cast's types are one type"))
}

/// `value` as a reference to `U`, which is `T`.
///
/// # Panics
/// If `U` is not `T`.
pub(crate) fn cast_ref<T: 'static, U: 'static>(value: &T) -> &U {
    (value as &dyn Any)
        .downcast_ref::<U>()
        .expect("the cast's types are one type")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_precision_and_the_casts() {
        assert_eq!(of::<f32>(), Width::F32);
        assert_eq!(of::<f64>(), Width::F64);
        assert!(std::panic::catch_unwind(of::<u32>).is_err());
        assert_eq!(cast::<f32, f32>(1.5), 1.5);
        assert!(std::panic::catch_unwind(|| cast::<f32, f64>(1.5)).is_err());
        let x = 2.5f64;
        assert_eq!(*cast_ref::<f64, f64>(&x), 2.5);
        assert!(std::panic::catch_unwind(|| *cast_ref::<f64, f32>(&x)).is_err());
    }
}
