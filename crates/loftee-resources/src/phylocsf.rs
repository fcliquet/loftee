//! The PhyloCSF table of `loftee.sql` (SQLite, table `phylocsf_summary`).
//!
//! Upstream runs `SELECT * FROM phylocsf_summary WHERE transcript = ? AND
//! exon = ?` with the unversioned transcript and the exon *number* as VEP
//! writes it (`LoF.pm:547-561`). The table is small (719,709 rows), so it is
//! read once into memory.

use std::collections::HashMap;
use std::path::Path;

use loftee_core::contig::canonical;
use rusqlite::{Connection, OpenFlags};

use crate::Error;

/// The two scores LOFTEE uses, and the row's coordinates.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct PhyloCsfRow {
    /// Exon number in the table.
    pub exon: i64,
    /// `chrom` column (`chr1`).
    pub chrom: String,
    /// `start` column.
    pub start: i64,
    /// `stop` column.
    pub stop: i64,
    /// `corresponding_orf_score`.
    pub corresponding_orf_score: f64,
    /// `max_score`.
    pub max_score: f64,
    /// `strand` column (`+`/`-`).
    pub strand: String,
    /// `phase` column: the GTF frame of the exon's first coding base.
    pub phase: i64,
}

/// `(canonical chrom, start, stop, strand, phase)` of a table row.
type RegionKey = (String, i64, i64, String, i64);

/// `phylocsf_summary`, by transcript.
#[derive(Debug, Default)]
pub struct PhyloCsf {
    by_transcript: HashMap<String, Vec<PhyloCsfRow>>,
    /// `(canonical chrom, start, stop, strand, phase)` → first row's scores.
    by_region: HashMap<RegionKey, (f64, f64)>,
}

impl PhyloCsf {
    /// Reads the whole table.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, Error> {
        let path = path.as_ref();
        if !path.exists() {
            return Err(Error::io(
                path,
                std::io::Error::from(std::io::ErrorKind::NotFound),
            ));
        }
        let conn = Connection::open_with_flags(path, OpenFlags::SQLITE_OPEN_READ_ONLY)
            .map_err(|e| Error::format(path, e.to_string()))?;
        let mut stmt = conn
            .prepare(
                "SELECT transcript, exon, chrom, start, stop, corresponding_orf_score, max_score, \
                 strand, phase FROM phylocsf_summary ORDER BY rowid",
            )
            .map_err(|e| Error::format(path, e.to_string()))?;
        let mut table = PhyloCsf::default();
        let rows = stmt
            .query_map([], |r| {
                Ok((
                    r.get::<_, String>(0)?,
                    PhyloCsfRow {
                        exon: r.get(1)?,
                        chrom: r.get(2)?,
                        start: r.get(3)?,
                        stop: r.get(4)?,
                        corresponding_orf_score: r.get(5)?,
                        max_score: r.get(6)?,
                        strand: r.get(7)?,
                        phase: r.get(8)?,
                    },
                ))
            })
            .map_err(|e| Error::format(path, e.to_string()))?;
        for row in rows {
            let (tx, row) = row.map_err(|e| Error::format(path, e.to_string()))?;
            table.add(tx, row);
        }
        Ok(table)
    }

    /// A table from rows (transcript, row), in table order, as a pack stores it.
    pub fn from_rows(rows: Vec<(String, PhyloCsfRow)>) -> Self {
        let mut table = PhyloCsf::default();
        for (tx, row) in rows {
            table.add(tx, row);
        }
        table
    }

    /// Every row, in table order within each transcript, transcripts sorted.
    pub fn all_rows(&self) -> Vec<(String, PhyloCsfRow)> {
        let mut txs: Vec<&String> = self.by_transcript.keys().collect();
        txs.sort();
        txs.into_iter()
            .flat_map(|tx| {
                self.by_transcript[tx]
                    .iter()
                    .map(move |r| (tx.clone(), r.clone()))
            })
            .collect()
    }

    fn add(&mut self, tx: String, row: PhyloCsfRow) {
        self.by_region
            .entry((
                canonical(&row.chrom),
                row.start,
                row.stop,
                row.strand.clone(),
                row.phase,
            ))
            .or_insert((row.corresponding_orf_score, row.max_score));
        self.by_transcript.entry(tx).or_default().push(row);
    }

    /// The upstream lookup: `transcript` unversioned, `exon` the text of
    /// VEP's exon number. SQLite compares the INT column with the text only
    /// when the text is a well-formed integer, so `2-3` finds nothing.
    pub fn by_number(&self, transcript: &str, exon: &str) -> Option<&PhyloCsfRow> {
        let exon: i64 = sqlite_integer(exon)?;
        self.by_transcript
            .get(transcript)?
            .iter()
            .find(|r| r.exon == exon)
    }

    /// The row of `transcript` covering exactly the 1-based `lo..=hi`.
    pub fn by_coords(&self, transcript: &str, lo: i64, hi: i64) -> Option<&PhyloCsfRow> {
        self.by_transcript
            .get(transcript)?
            .iter()
            .find(|r| r.start + 1 == lo && r.stop == hi)
    }

    /// The scores of any row with these coding coordinates (1-based
    /// `lo..=hi`), strand and frame.
    pub fn by_region(
        &self,
        chrom: &str,
        lo: i64,
        hi: i64,
        strand: i8,
        frame: i64,
    ) -> Option<(f64, f64)> {
        let strand = if strand == -1 { "-" } else { "+" };
        self.by_region
            .get(&(canonical(chrom), lo - 1, hi, strand.to_string(), frame))
            .copied()
    }

    /// Every row of a transcript, in table order.
    pub fn rows(&self, transcript: &str) -> &[PhyloCsfRow] {
        self.by_transcript
            .get(transcript)
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    /// Number of transcripts in the table.
    pub fn transcript_count(&self) -> usize {
        self.by_transcript.len()
    }
}

/// The integer SQLite's INTEGER affinity gives a text value, if any.
fn sqlite_integer(text: &str) -> Option<i64> {
    let t = text.trim();
    let digits = t.strip_prefix(['+', '-']).unwrap_or(t);
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    t.parse().ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exon_numbers_as_sqlite_compares_them() {
        assert_eq!(sqlite_integer("2"), Some(2));
        assert_eq!(sqlite_integer("12"), Some(12));
        assert_eq!(sqlite_integer("2-3"), None);
        assert_eq!(sqlite_integer(""), None);
    }
}
