#![doc = include_str!("../README.md")]
#![allow(clippy::too_many_arguments, clippy::needless_range_loop, clippy::chunks_exact_to_as_chunks, clippy::neg_cmp_op_on_partial_ord, clippy::type_complexity)]

pub mod atmosphere;
pub mod cloud_profile;
pub mod ecckd;
pub mod four_stream;
pub mod gas_optics;
pub mod longwave;
pub mod model;
pub mod particles;
mod simd;
pub mod solar;
pub mod solver;
pub mod tables;

pub use atmosphere::Atmosphere;
pub use cloud_profile::CloudProfile;
pub use longwave::{LwFluxes, LwOutput};
pub use model::{AerosolInput, AerosolProfile, AerosolTypes, Cloud, Clouds, Column, Fluxes, Gases, Model, Options, Output, Overlap, Surface, Thermal, Workspace};
pub use particles::{Aerosol, AerosolAnchor, Phase};
pub use solar::SolarInterval;
