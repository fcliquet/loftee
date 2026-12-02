//! The GRCh37 GERP file of LOFTEE `master`: one line per base (`chrom`,
//! `pos`, `GERP`), bgzip-compressed and tabix-indexed
//! (`GERP_scores.final.sorted.txt.gz`).
//!
//! Upstream sums the third column of `tabix FILE chrom:a-b` (`gerp_dist.pl`
//! `get_interval_gerp_tabix`), swapping a reversed interval: the exact sum
//! over the interval, in file order. A chromosome the index does not know
//! gives no line, so 0.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};

use flate2::read::MultiGzDecoder;

use crate::Error;

/// Per sequence of a tabix index, the linear index: the virtual file
/// offset of the first record of each 16 kb window.
fn parse_tbi(raw: &[u8]) -> Option<(HashMap<String, Vec<u64>>, u8)> {
    let mut gz = Vec::new();
    MultiGzDecoder::new(raw).read_to_end(&mut gz).ok()?;
    let mut p = 0usize;
    let i32_at = |p: &mut usize| -> Option<i32> {
        let v = i32::from_le_bytes(gz.get(*p..*p + 4)?.try_into().ok()?);
        *p += 4;
        Some(v)
    };
    let u64_at = |p: &mut usize| -> Option<u64> {
        let v = u64::from_le_bytes(gz.get(*p..*p + 8)?.try_into().ok()?);
        *p += 8;
        Some(v)
    };
    if gz.get(0..4)? != b"TBI\x01" {
        return None;
    }
    p += 4;
    let n_ref = usize::try_from(i32_at(&mut p)?).ok()?;
    // format, col_seq, col_beg, col_end
    p += 16;
    let meta = i32_at(&mut p)? as u8;
    let _skip = i32_at(&mut p)?;
    let l_nm = usize::try_from(i32_at(&mut p)?).ok()?;
    let names: Vec<String> = gz
        .get(p..p + l_nm)?
        .split(|&b| b == 0)
        .filter(|s| !s.is_empty())
        .map(|s| String::from_utf8_lossy(s).into_owned())
        .collect();
    p += l_nm;
    if names.len() != n_ref {
        return None;
    }
    let mut linear = HashMap::new();
    for name in names {
        let n_bin = i32_at(&mut p)?;
        for _ in 0..n_bin {
            let _bin = i32_at(&mut p)?;
            let n_chunk = usize::try_from(i32_at(&mut p)?).ok()?;
            p += 16 * n_chunk;
        }
        let n_intv = usize::try_from(i32_at(&mut p)?).ok()?;
        let mut ioff = Vec::with_capacity(n_intv);
        for _ in 0..n_intv {
            ioff.push(u64_at(&mut p)?);
        }
        linear.insert(name, ioff);
    }
    Some((linear, meta))
}

/// The per-base GERP file of the GRCh37 profile.
#[derive(Debug)]
pub struct GerpTabix {
    path: PathBuf,
    file: File,
    /// Sequence name → linear index.
    linear: HashMap<String, Vec<u64>>,
    /// The comment character of the index (`#`).
    meta: u8,
}

/// A reader from an offset of a file, through positioned reads (threads
/// share the file).
struct At<'a> {
    file: &'a File,
    pos: u64,
}

impl Read for At<'_> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.file.read_at(buf, self.pos)?;
        self.pos += n as u64;
        Ok(n)
    }
}

impl GerpTabix {
    /// Opens `path` with `path.tbi`.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, Error> {
        let path = path.as_ref().to_path_buf();
        let file = File::open(&path).map_err(|e| Error::io(&path, e))?;
        let mut tbi_path = path.as_os_str().to_owned();
        tbi_path.push(".tbi");
        let tbi_path = PathBuf::from(tbi_path);
        let raw = std::fs::read(&tbi_path).map_err(|e| Error::io(&tbi_path, e))?;
        let (linear, meta) =
            parse_tbi(&raw).ok_or_else(|| Error::format(&tbi_path, "not a tabix index"))?;
        Ok(GerpTabix {
            path,
            file,
            linear,
            meta,
        })
    }

    /// The sequence names of the index.
    pub fn names(&self) -> impl Iterator<Item = &str> {
        self.linear.keys().map(String::as_str)
    }

    /// `get_interval_gerp_tabix(chrom, a, b)`: the sum of the scores of the
    /// bases from `a` to `b` (swapped if reversed), in file order; 0 for a
    /// chromosome the index does not know.
    pub fn interval_sum(&self, chrom: &str, a: i64, b: i64) -> Result<f64, Error> {
        let mut sum = 0.0f64;
        self.scan(chrom, a.min(b), a.max(b), |v| {
            sum += v.map(perl_number).unwrap_or(0.0)
        })?;
        Ok(sum)
    }

    /// `get_bp_gerp_tabix(chrom, pos)`: the third column of the base's line,
    /// `None` without a line (or without a third column).
    pub fn base(&self, chrom: &str, pos: i64) -> Result<Option<f64>, Error> {
        let mut out = None;
        self.scan(chrom, pos, pos, |v| {
            if out.is_none() {
                out = Some(v.map(perl_number));
            }
        })?;
        Ok(out.flatten())
    }

    /// Calls `f` with the third column of every line from `lo` to `hi`, in
    /// file order.
    fn scan(
        &self,
        chrom: &str,
        lo: i64,
        hi: i64,
        mut f: impl FnMut(Option<&str>),
    ) -> Result<(), Error> {
        let Some(linear) = self.linear.get(chrom) else {
            return Ok(());
        };
        if hi < 1 || linear.is_empty() {
            return Ok(());
        }
        // tabix's 16 kb windows are 0-based; an empty window holds 0
        let w = (((lo.max(1) - 1) >> 14) as usize).min(linear.len() - 1);
        let voff = linear[..=w]
            .iter()
            .rev()
            .copied()
            .find(|&v| v != 0)
            .unwrap_or(0);
        let (coff, uoff) = (voff >> 16, voff & 0xffff);
        let mut reader = BufReader::with_capacity(
            1 << 16,
            MultiGzDecoder::new(At {
                file: &self.file,
                pos: coff,
            }),
        );
        let io = |e| Error::io(&self.path, e);
        std::io::copy(&mut (&mut reader).take(uoff), &mut std::io::sink()).map_err(io)?;
        let mut line = String::new();
        loop {
            line.clear();
            if reader.read_line(&mut line).map_err(io)? == 0 {
                break;
            }
            if line.as_bytes().first() == Some(&self.meta) {
                continue;
            }
            let mut fields = line.trim_end_matches(['\n', '\r']).split('\t');
            let (Some(c), Some(pos)) = (fields.next(), fields.next()) else {
                continue;
            };
            if c != chrom {
                break;
            }
            let pos: i64 = pos
                .parse()
                .map_err(|_| Error::format(&self.path, format!("bad position {pos}")))?;
            if pos < lo {
                continue;
            }
            if pos > hi {
                break;
            }
            f(fields.next());
        }
        Ok(())
    }
}

/// The number Perl reads from a string (`$gerp += $res[2]`): its leading
/// decimal number, 0 if none.
pub(crate) fn perl_number(s: &str) -> f64 {
    let s = s.trim_start();
    if let Ok(v) = s.parse::<f64>() {
        return v;
    }
    let bytes = s.as_bytes();
    let mut end = 0;
    if matches!(bytes.first(), Some(b'+' | b'-')) {
        end = 1;
    }
    while end < bytes.len() && (bytes[end].is_ascii_digit() || bytes[end] == b'.') {
        end += 1;
    }
    (0..=end)
        .rev()
        .find_map(|k| s[..k].parse::<f64>().ok())
        .unwrap_or(0.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn perl_numbers() {
        assert_eq!(perl_number("-5.24"), -5.24);
        assert_eq!(perl_number("0"), 0.0);
        assert_eq!(perl_number("1.5e2"), 150.0);
        assert_eq!(perl_number("3abc"), 3.0);
        assert_eq!(perl_number(""), 0.0);
    }
}
