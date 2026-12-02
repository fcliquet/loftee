//! The rules of LOFTEE, as pure functions with no I/O.
//!
//! The behaviour to reproduce is specified in `docs/RULES.md`, with
//! `file:line` citations into the upstream Perl plugin.

pub mod annotation;
pub mod contig;
pub mod fixes;
pub mod model;
pub mod perl;
pub mod resources;
pub mod rules;
pub mod shift;
pub mod splice;

pub use annotation::{Confidence, LofAnnotation};
pub use fixes::{Fix, FixSet};
pub use model::{Transcript, TvAllele, VariationFeature};
pub use resources::{PhyloCsfScores, ResourceError, Resources};
pub use rules::{annotate, Assembly, Params, RecordState};
