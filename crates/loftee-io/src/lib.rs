//! Input and output: transcript models (through fastVEP's GFF3 reader), and
//! VCF/BCF with CSQ parsing from the header's `Format:` list, CSQ writing with
//! VEP's escaping, and the four LoF columns appended to each entry. See
//! `docs/DESIGN.md`.

pub mod transcripts;
pub mod vcf;
