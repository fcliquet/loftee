//! The PhyloCSF table of `loftee.sql` (SQLite, table `phylocsf_summary`), or
//! of `phylocsf_gerp.sql` for GRCh37 (table `phylocsf_data`).
//!
//! Upstream runs `SELECT * FROM phylocsf_summary WHERE transcript = ? AND
//! exon = ?` with the unversioned transcript and the exon *number* as VEP
//! writes it (`LoF.pm:547-561`); `master` runs the same on `phylocsf_data`
//! with `exon_number`. Both tables use `chr` names, `+`/`-` and the GTF
//! phase, and a 0-based start; `phylocsf_summary`'s stop is the last base
//! (1-based), `phylocsf_data`'s is 0-based too (all 630,428 rows are the
//! Ensembl 87 GTF's CDS shifted by one), so it is read plus one: rows hold
//! `phylocsf_summary`'s convention. The tables are small (719,709 and
//! 630,428 rows), so they are read once into memory.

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

/// Which LOFTEE's table a file holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TableKind {
    /// `phylocsf_summary` of `loftee.sql` (the `grch38` branch).
    #[default]
    Summary,
    /// `phylocsf_data` of `phylocsf_gerp.sql` (`master`, GRCh37).
    Data,
}

/// The PhyloCSF table of a SQLite file: `phylocsf_summary` if there, else
/// `phylocsf_data`.
pub fn table_kind(conn: &Connection) -> Result<TableKind, String> {
    let has = |name: &str| -> Result<bool, String> {
        conn.query_row(
            "SELECT count(*) FROM sqlite_master WHERE type = 'table' AND name = ?1",
            [name],
            |r| r.get::<_, i64>(0),
        )
        .map(|n| n > 0)
        .map_err(|e| e.to_string())
    };
    if has("phylocsf_summary")? {
        Ok(TableKind::Summary)
    } else if has("phylocsf_data")? {
        Ok(TableKind::Data)
    } else {
        Err("no phylocsf_summary or phylocsf_data table".into())
    }
}

/// Opens a SQLite file read-only, without locking (shares mounted by
/// SMB/CIFS refuse SQLite's locks).
pub fn open_sqlite(path: &Path) -> Result<Connection, Error> {
    if !path.exists() {
        return Err(Error::io(
            path,
            std::io::Error::from(std::io::ErrorKind::NotFound),
        ));
    }
    let escaped = path
        .display()
        .to_string()
        .replace('%', "%25")
        .replace('?', "%3f")
        .replace('#', "%23");
    let uri = format!("file:{escaped}?immutable=1");
    Connection::open_with_flags(
        uri,
        OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_URI,
    )
    .map_err(|e| Error::format(path, e.to_string()))
}

/// `phylocsf_summary` or `phylocsf_data`, by transcript.
#[derive(Debug, Default)]
pub struct PhyloCsf {
    /// The table read.
    pub kind: TableKind,
    by_transcript: HashMap<String, Vec<PhyloCsfRow>>,
    /// `(canonical chrom, start, stop, strand, phase)` → first row's scores.
    by_region: HashMap<RegionKey, (f64, f64)>,
}

impl PhyloCsf {
    /// Reads the whole table.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, Error> {
        let path = path.as_ref();
        let conn = open_sqlite(path)?;
        let kind = table_kind(&conn).map_err(|e| Error::format(path, e))?;
        let query = match kind {
            TableKind::Summary => {
                "SELECT transcript, exon, chrom, start, stop, corresponding_orf_score, max_score, \
                 strand, phase FROM phylocsf_summary ORDER BY rowid"
            }
            TableKind::Data => {
                "SELECT transcript, exon_number, chromosome_name, start_coordinate, \
                 end_coordinate, corresponding_orf_score, max_score, genomic_strand, \
                 genomic_phase FROM phylocsf_data ORDER BY rowid"
            }
        };
        let mut stmt = conn
            .prepare(query)
            .map_err(|e| Error::format(path, e.to_string()))?;
        let mut table = PhyloCsf {
            kind,
            ..PhyloCsf::default()
        };
        // `phylocsf_data`'s end is 0-based: plus one gives the last base
        let stop_shift = i64::from(kind == TableKind::Data);
        let rows = stmt
            .query_map([], |r| {
                Ok((
                    r.get::<_, String>(0)?,
                    PhyloCsfRow {
                        exon: r.get(1)?,
                        chrom: r.get(2)?,
                        start: r.get(3)?,
                        stop: r.get::<_, i64>(4)? + stop_shift,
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
