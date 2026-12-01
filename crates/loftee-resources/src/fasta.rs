//! Indexed FASTA, plain or bgzip-compressed, read in-process.
//!
//! Replaces upstream's `samtools faidx` call (ANC_ALLELE, `LoF.pm:539`) and
//! VEP's own FASTA access (intron motifs, NAGNAG context). A plain file needs
//! its `.fai`; a bgzip file also needs its `.gzi`, as samtools writes them.

use std::collections::HashMap;
use std::io::{BufReader, Read};
use std::path::{Path, PathBuf};

use flate2::read::MultiGzDecoder;
use loftee_kent::{FileSource, RandomAccess};

use crate::Error;

/// One `.fai` line.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FaiEntry {
    /// Sequence length.
    pub length: u64,
    /// Offset of the first base (in uncompressed bytes for bgzip).
    pub offset: u64,
    /// Bases per line.
    pub line_bases: u64,
    /// Bytes per line, newline included.
    pub line_width: u64,
}

/// An indexed FASTA file.
#[derive(Debug)]
pub struct Fasta {
    path: PathBuf,
    file: Box<dyn RandomAccess>,
    names: Vec<String>,
    index: HashMap<String, FaiEntry>,
    /// `(compressed, uncompressed)` block starts for bgzip files, sorted.
    gzi: Option<Vec<(u64, u64)>>,
}

impl Fasta {
    /// Opens `path` with `path.fai`, and `path.gzi` when the file is bgzip.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, Error> {
        let path = path.as_ref().to_path_buf();
        let file = FileSource::open(&path).map_err(|e| Error::io(&path, e))?;
        let fai_path = with_suffix(&path, ".fai");
        let fai = std::fs::read_to_string(&fai_path).map_err(|e| Error::io(&fai_path, e))?;
        let gzi_path = with_suffix(&path, ".gzi");
        let gzi = std::fs::read(&gzi_path).ok();
        Self::open_source(Box::new(file), &fai, gzi.as_deref())
    }

    /// Opens a FASTA from any [`RandomAccess`] source, with the text of its
    /// `.fai` and, for bgzip, the bytes of its `.gzi`.
    pub fn open_source(
        file: Box<dyn RandomAccess>,
        fai: &str,
        gzi_bytes: Option<&[u8]>,
    ) -> Result<Self, Error> {
        let path = PathBuf::from(file.name());
        let fai_path = with_suffix(&path, ".fai");
        let mut names = Vec::new();
        let mut index = HashMap::new();
        for (n, line) in fai.lines().enumerate() {
            let f: Vec<&str> = line.split('\t').collect();
            let parse = |i: usize| -> Result<u64, Error> {
                f.get(i).and_then(|v| v.parse().ok()).ok_or_else(|| {
                    Error::format(&fai_path, format!("line {}: bad .fai entry", n + 1))
                })
            };
            let entry = FaiEntry {
                length: parse(1)?,
                offset: parse(2)?,
                line_bases: parse(3)?,
                line_width: parse(4)?,
            };
            names.push(f[0].to_string());
            index.insert(f[0].to_string(), entry);
        }
        let mut magic = [0u8; 2];
        let compressed = file.read_exact_at(&mut magic, 0).is_ok() && magic == [0x1f, 0x8b];
        let gzi = if compressed {
            let gzi_path = with_suffix(&path, ".gzi");
            let raw = gzi_bytes.ok_or_else(|| Error::format(&gzi_path, "missing .gzi index"))?;
            Some(parse_gzi(raw).ok_or_else(|| Error::format(&gzi_path, "bad .gzi index"))?)
        } else {
            None
        };
        Ok(Fasta {
            path,
            file,
            names,
            index,
            gzi,
        })
    }

    /// The sequence names, in `.fai` order.
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// Bytes read from the source so far.
    pub fn bytes_read(&self) -> u64 {
        self.file.bytes_read()
    }

    /// Distinct 1 MiB pages of the source read so far.
    pub fn pages_touched(&self) -> u64 {
        self.file.pages_touched()
    }

    /// The `.fai` entry of a sequence, by its exact name.
    pub fn entry(&self, name: &str) -> Option<FaiEntry> {
        self.index.get(name).copied()
    }

    /// The bases of `name` from 1-based `start` to `end` inclusive, as stored
    /// (no case change). Clipped to the sequence like `samtools faidx`:
    /// empty when `start > end` or `start` is past the end.
    pub fn fetch(&self, name: &str, start: u64, end: u64) -> Result<Option<Vec<u8>>, Error> {
        let Some(e) = self.entry(name) else {
            return Ok(None);
        };
        let start = start.max(1);
        let end = end.min(e.length);
        if start > end {
            return Ok(Some(Vec::new()));
        }
        let pos = |p: u64| e.offset + (p / e.line_bases) * e.line_width + p % e.line_bases;
        let first = pos(start - 1);
        let last = pos(end - 1);
        let raw = self.read_uncompressed(first, (last - first + 1) as usize)?;
        let bases: Vec<u8> = raw
            .into_iter()
            .filter(|b| *b != b'\n' && *b != b'\r')
            .collect();
        if bases.len() as u64 != end - start + 1 {
            return Err(Error::format(
                &self.path,
                format!("{name}:{start}-{end}: index does not match the file"),
            ));
        }
        Ok(Some(bases))
    }

    fn read_uncompressed(&self, offset: u64, len: usize) -> Result<Vec<u8>, Error> {
        let mut buf = vec![0u8; len];
        match &self.gzi {
            None => self
                .file
                .read_exact_at(&mut buf, offset)
                .map_err(|e| Error::io(&self.path, e))?,
            Some(blocks) => {
                let i = blocks.partition_point(|&(_, u)| u <= offset) - 1;
                let (c_off, u_off) = blocks[i];
                // Positioned reads: no shared file offset, so threads can read at once.
                let f = ReadAt {
                    file: self.file.as_ref(),
                    pos: c_off,
                };
                let mut gz = MultiGzDecoder::new(BufReader::new(f));
                std::io::copy(&mut (&mut gz).take(offset - u_off), &mut std::io::sink())
                    .map_err(|e| Error::io(&self.path, e))?;
                gz.read_exact(&mut buf)
                    .map_err(|e| Error::io(&self.path, e))?;
            }
        }
        Ok(buf)
    }
}

/// A `Read` over a file from an offset, with `pread`: the file's own offset
/// is never moved, so several readers can share one `File`.
struct ReadAt<'a> {
    file: &'a dyn RandomAccess,
    pos: u64,
}

impl Read for ReadAt<'_> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        // bgzip blocks are at most 64 kB compressed: read in 64 kB steps, and
        // the last, shorter step at the end of the file.
        let want = buf.len().min(1 << 16);
        match self.file.read_exact_at(&mut buf[..want], self.pos) {
            Ok(()) => {
                self.pos += want as u64;
                Ok(want)
            }
            Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => {
                let mut n = 0;
                while n < want {
                    match self.file.read_exact_at(&mut buf[n..n + 1], self.pos) {
                        Ok(()) => {
                            n += 1;
                            self.pos += 1;
                        }
                        Err(_) => break,
                    }
                }
                Ok(n)
            }
            Err(e) => Err(e),
        }
    }
}

/// The `.gzi` index of a bgzip file: a count, then `(compressed,
/// uncompressed)` offset pairs; the first block `(0, 0)` is implicit.
fn parse_gzi(raw: &[u8]) -> Option<Vec<(u64, u64)>> {
    let n = u64::from_le_bytes(raw.get(0..8)?.try_into().ok()?) as usize;
    let mut out = vec![(0, 0)];
    for i in 0..n {
        let at = 8 + 16 * i;
        let c = u64::from_le_bytes(raw.get(at..at + 8)?.try_into().ok()?);
        let u = u64::from_le_bytes(raw.get(at + 8..at + 16)?.try_into().ok()?);
        out.push((c, u));
    }
    out.windows(2).all(|w| w[0].1 <= w[1].1).then_some(out)
}

fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(suffix);
    PathBuf::from(s)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs::File;
    use std::io::Write;

    #[test]
    fn plain_fasta_with_line_breaks() {
        let dir = std::env::temp_dir().join(format!("loftee-fasta-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("t.fa");
        let mut f = File::create(&fa).unwrap();
        // >s1, 10 bases, 4 per line
        f.write_all(b">s1\nACGT\nacgt\nNN\n>s2\nTTTT\n").unwrap();
        std::fs::write(dir.join("t.fa.fai"), "s1\t10\t4\t4\t5\ns2\t4\t23\t4\t5\n").unwrap();
        let fasta = Fasta::open(&fa).unwrap();
        assert_eq!(fasta.fetch("s1", 1, 10).unwrap().unwrap(), b"ACGTacgtNN");
        assert_eq!(fasta.fetch("s1", 4, 6).unwrap().unwrap(), b"Tac");
        assert_eq!(fasta.fetch("s1", 9, 20).unwrap().unwrap(), b"NN");
        assert_eq!(fasta.fetch("s1", 11, 12).unwrap().unwrap(), b"");
        assert_eq!(fasta.fetch("s2", 2, 2).unwrap().unwrap(), b"T");
        assert!(fasta.fetch("s3", 1, 1).unwrap().is_none());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
