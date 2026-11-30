//! The rules of LOFTEE, as pure functions with no I/O.
//!
//! The behaviour to reproduce is specified in `docs/RULES.md`, with
//! `file:line` citations into the upstream Perl plugin.

pub mod annotation;
pub mod contig;
pub mod fixes;

pub use annotation::{Confidence, LofAnnotation};
pub use fixes::{Fix, FixSet};
