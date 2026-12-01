//! The `gerp_exons` table of `phylocsf_gerp.sql` (GRCh37, LOFTEE `master`):
//! the GERP sum of each whole exon, by unversioned transcript and 1-based
//! exon index (`get_exon_gerp`, `gerp_dist.pl`). 1,196,256 rows, read once.

use std::collections::HashMap;
use std::path::Path;

use crate::phylocsf::open_sqlite;
use crate::Error;

/// `gerp_exons`, by transcript.
#[derive(Debug, Default)]
pub struct GerpExons {
    /// Transcript → GERP by exon index − 1 (`None`: no row).
    by_transcript: HashMap<String, Vec<Option<f64>>>,
}

impl GerpExons {
    /// Reads the table of `path`; `None` if the file has no `gerp_exons`.
    pub fn open(path: impl AsRef<Path>) -> Result<Option<Self>, Error> {
        let path = path.as_ref();
        let conn = open_sqlite(path)?;
        let sql = |e: rusqlite::Error| Error::format(path, e.to_string());
        let present: i64 = conn
            .query_row(
                "SELECT count(*) FROM sqlite_master WHERE type = 'table' AND name = 'gerp_exons'",
                [],
                |r| r.get(0),
            )
            .map_err(sql)?;
        if present == 0 {
            return Ok(None);
        }
        let mut stmt = conn
            .prepare("SELECT transcript_id, exon_num, gerp FROM gerp_exons ORDER BY rowid")
            .map_err(sql)?;
        let rows = stmt
            .query_map([], |r| {
                Ok((
                    r.get::<_, Option<String>>(0)?,
                    r.get::<_, Option<i64>>(1)?,
                    r.get::<_, Option<f64>>(2)?,
                ))
            })
            .map_err(sql)?;
        let mut table = GerpExons::default();
        for row in rows {
            let (Some(tx), Some(num), gerp) = row.map_err(sql)? else {
                continue;
            };
            table.add(tx, num, gerp);
        }
        Ok(Some(table))
    }

    fn add(&mut self, tx: String, num: i64, gerp: Option<f64>) {
        let Ok(i) = usize::try_from(num - 1) else {
            return;
        };
        let v = self.by_transcript.entry(tx).or_default();
        if v.len() <= i {
            v.resize(i + 1, None);
        }
        // the first row wins, as `fetchrow_hashref` on the index does; a
        // NULL gerp is undef upstream, 0 in the sum
        if v[i].is_none() {
            v[i] = Some(gerp.unwrap_or(0.0));
        }
    }

    /// The row of (unversioned transcript, 1-based exon index).
    pub fn get(&self, transcript: &str, exon_num: i64) -> Option<f64> {
        let i = usize::try_from(exon_num - 1).ok()?;
        self.by_transcript
            .get(transcript)?
            .get(i)
            .copied()
            .flatten()
    }

    /// Transcripts in the table.
    pub fn transcript_count(&self) -> usize {
        self.by_transcript.len()
    }
}
