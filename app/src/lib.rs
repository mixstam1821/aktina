//! Everything around the radiation model: configuration, netCDF data, runs and quick cases.
#![allow(clippy::type_complexity, clippy::neg_cmp_op_on_partial_ord, clippy::large_enum_variant, clippy::needless_range_loop)]

pub mod average;
pub mod case;
pub mod config;
pub mod demo;
pub mod driver;
#[cfg(feature = "gui")]
pub mod gui;
pub mod input;
pub mod launch;
pub mod output;
pub mod regrid;
pub mod time;
