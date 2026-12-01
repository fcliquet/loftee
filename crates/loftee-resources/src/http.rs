//! Downloads for `loftee pack --download`: LOFTEE's data files, fetched once,
//! whole, into a download directory, then packed like local files. A pack
//! touches about three quarters of the GERP bigWig (exons are spread over the
//! genome), so reading only ranges of it would save little; a download in
//! parallel chunks is faster, resumes after an interruption, is checked
//! against known sha256 sums, and serves every later release.

use std::collections::BTreeSet;
use std::fs::{File, OpenOptions};
use std::io::{self, BufRead, BufReader, Read, Write};
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::Duration;

/// Bytes per range request of a download.
const CHUNK: u64 = 64 << 20;

/// An HTTP agent, through the proxy of `https_proxy`/`HTTPS_PROXY` if set.
pub fn agent() -> ureq::Agent {
    let mut builder = ureq::AgentBuilder::new()
        .timeout_connect(Duration::from_secs(30))
        .timeout_read(Duration::from_secs(300))
        .user_agent(concat!("loftee/", env!("CARGO_PKG_VERSION")));
    for var in ["https_proxy", "HTTPS_PROXY", "all_proxy", "ALL_PROXY"] {
        if let Some(proxy) = std::env::var(var)
            .ok()
            .filter(|v| !v.is_empty())
            .and_then(|v| ureq::Proxy::new(v).ok())
        {
            builder = builder.proxy(proxy);
            break;
        }
    }
    builder.build()
}

fn other(e: impl std::fmt::Display) -> io::Error {
    io::Error::other(e.to_string())
}

/// sha256 of a file, as hex.
pub fn sha256_file(path: &Path) -> io::Result<String> {
    use sha2::{Digest, Sha256};
    let mut f = File::open(path)?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
    }
    Ok(h.finalize().iter().map(|b| format!("{b:02x}")).collect())
}

/// Downloads `url` to `dst` in `threads` parallel chunks of 64 MiB, unless
/// `dst` is already there with the expected sum. An interrupted download
/// resumes where it stopped (`dst.part` and the list of its finished chunks,
/// `dst.part.chunks`). With `sha256`, the file must have that sum.
pub fn download(
    url: &str,
    dst: &Path,
    threads: usize,
    sha256: Option<&str>,
    progress: &(dyn Fn(&str) + Sync),
) -> io::Result<()> {
    let ok_marker = with_suffix(dst, ".sha256-ok");
    if dst.exists() {
        match sha256 {
            None => return Ok(()),
            Some(want) => {
                if ok_marker.exists() && std::fs::read_to_string(&ok_marker)?.trim() == want {
                    return Ok(());
                }
                progress(&format!("checking {}", dst.display()));
                if sha256_file(dst)? == want {
                    std::fs::write(&ok_marker, want)?;
                    return Ok(());
                }
                return Err(other(format!(
                    "{} is there but its sha256 is not {want}: remove it to download it again",
                    dst.display()
                )));
            }
        }
    }
    let agent = agent();
    let head = agent.head(url).call().map_err(other)?;
    let size: u64 = head
        .header("content-length")
        .and_then(|v| v.parse().ok())
        .ok_or_else(|| other(format!("{url}: no content-length")))?;
    let ranges = head.header("accept-ranges") == Some("bytes");
    let part = with_suffix(dst, ".part");
    let chunks_file = with_suffix(dst, ".part.chunks");
    if !ranges || size <= CHUNK {
        progress(&format!("downloading {url} ({:.1} MB)", size as f64 / 1e6));
        let resp = agent.get(url).call().map_err(other)?;
        let mut out = File::create(&part)?;
        io::copy(&mut resp.into_reader(), &mut out)?;
    } else {
        let n = size.div_ceil(CHUNK);
        let done: BTreeSet<u64> = match File::open(&chunks_file) {
            Ok(f) if part.exists() => BufReader::new(f)
                .lines()
                .map_while(Result::ok)
                .filter_map(|l| l.trim().parse().ok())
                .collect(),
            _ => BTreeSet::new(),
        };
        let file = OpenOptions::new()
            .create(true)
            .write(true)
            .truncate(false)
            .open(&part)?;
        file.set_len(size)?;
        let log = Mutex::new(
            OpenOptions::new()
                .create(true)
                .append(true)
                .open(&chunks_file)?,
        );
        let todo: Vec<u64> = (0..n).filter(|i| !done.contains(i)).collect();
        progress(&format!(
            "downloading {url} ({:.1} GB, {} of {n} chunks of 64 MiB to go, {threads} at a time)",
            size as f64 / 1e9,
            todo.len()
        ));
        let finished = std::sync::atomic::AtomicU64::new(n - todo.len() as u64);
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads.max(1))
            .build()
            .map_err(other)?;
        let results: Vec<io::Result<()>> = pool.install(|| {
            use rayon::prelude::*;
            todo.par_iter()
                .map(|&i| {
                    let start = i * CHUNK;
                    let end = (start + CHUNK).min(size) - 1;
                    let mut last = None;
                    for attempt in 0..5 {
                        if attempt > 0 {
                            std::thread::sleep(Duration::from_secs(5 << attempt));
                        }
                        match get_range(&agent, url, start, end) {
                            Ok(bytes) => {
                                file.write_all_at(&bytes, start)?;
                                file.sync_data()?;
                                writeln!(log.lock().unwrap(), "{i}")?;
                                let k =
                                    finished.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
                                if k % 8 == 0 || k == n {
                                    progress(&format!("  {k} of {n} chunks"));
                                }
                                return Ok(());
                            }
                            Err(e) => last = Some(e),
                        }
                    }
                    Err(last.unwrap())
                })
                .collect()
        });
        for r in results {
            r?;
        }
    }
    if std::fs::metadata(&part)?.len() != size {
        return Err(other(format!(
            "{}: size differs from {url}",
            part.display()
        )));
    }
    if let Some(want) = sha256 {
        progress(&format!("checking {}", dst.display()));
        let got = sha256_file(&part)?;
        if got != want {
            return Err(other(format!(
                "{url}: sha256 {got}, expected {want}; {} kept for inspection",
                part.display()
            )));
        }
        std::fs::write(&ok_marker, want)?;
    }
    std::fs::rename(&part, dst)?;
    let _ = std::fs::remove_file(&chunks_file);
    Ok(())
}

fn get_range(agent: &ureq::Agent, url: &str, start: u64, end: u64) -> io::Result<Vec<u8>> {
    let resp = agent
        .get(url)
        .set("Range", &format!("bytes={start}-{end}"))
        .call()
        .map_err(other)?;
    if resp.status() != 206 {
        return Err(other(format!(
            "{url}: HTTP {} to a range request",
            resp.status()
        )));
    }
    let mut bytes = Vec::with_capacity((end - start + 1) as usize);
    resp.into_reader().read_to_end(&mut bytes)?;
    if bytes.len() as u64 != end - start + 1 {
        return Err(other(format!(
            "{url}: {} bytes for a range of {}",
            bytes.len(),
            end - start + 1
        )));
    }
    Ok(bytes)
}

fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(suffix);
    PathBuf::from(s)
}
