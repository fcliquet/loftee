"""Resume an oracle chunk that stopped part-way (killed VEP, Docker restart).

VEP writes the output VCF in input order, one line per input record, and
LoFProbe writes its TSV as it goes, so a stopped run leaves a valid prefix.

  split IN.vcf RUN.vcf RUN.probe.tsv REST.vcf
      Drops a half-written last line from RUN.vcf and RUN.probe.tsv, checks that
      RUN.vcf's records are exactly the first N records of IN.vcf, and writes
      the remaining records (with IN.vcf's header) to REST.vcf. Run the oracle
      on REST.vcf next.
  merge RUN.vcf RUN.probe.tsv REST_RUN.vcf REST_RUN.probe.tsv
      Appends the rest run to the first run in place. Probe lines already in
      RUN.probe.tsv are skipped: the stopped run probed some variants of the
      buffer it was working on without writing them to the VCF.
  cut REST.vcf SIZE PREFIX
      Cuts REST.vcf into PREFIX_001.vcf, PREFIX_002.vcf... of SIZE records,
      each with the header. VEP's memory grows for as long as it runs
      (3 GB after 4 h with the full cache), so long chunks run as short
      pieces, each a fresh VEP; merge them back in order.
  trim FILE...
      Drops a half-written last line from each file (a rest run that was
      stopped too: trim it, merge it, then split again).
"""

import hashlib
import sys


def trim_partial(path):
    """Cut a last line without its newline; return the number of bytes cut."""
    with open(path, "rb+") as fh:
        fh.seek(0, 2)
        size = fh.tell()
        if size == 0:
            return 0
        back = min(size, 1 << 20)
        fh.seek(size - back)
        tail = fh.read()
        if tail.endswith(b"\n"):
            return 0
        keep = size - back + tail.rfind(b"\n") + 1
        fh.truncate(keep)
        return size - keep


def key(line):
    f = line.split("\t", 5)
    return tuple(f[:2]) + tuple(f[3:5])


def split(inp, run, probe, rest):
    cut = trim_partial(run), trim_partial(probe)
    done = []
    with open(run) as fh:
        for line in fh:
            if not line.startswith("#"):
                done.append(key(line))
    n = 0
    with open(inp) as src, open(rest, "w") as out:
        for line in src:
            if line.startswith("#"):
                out.write(line)
                continue
            if n < len(done):
                if key(line) != done[n]:
                    sys.exit(f"record {n + 1}: {run} has {done[n]}, {inp} has {key(line)}")
                n += 1
                continue
            out.write(line)
            n += 1
    if n < len(done):
        sys.exit(f"{run} has more records ({len(done)}) than {inp} ({n})")
    print(f"{run}: {len(done)} records done, {n - len(done)} left -> {rest} "
          f"(trimmed {cut[0]} + {cut[1]} bytes)", file=sys.stderr)


def merge(run, probe, rest_run, rest_probe):
    if trim_partial(rest_run) or trim_partial(rest_probe):
        sys.exit("the rest run has a half-written line: did it finish?")
    with open(run, "a") as out, open(rest_run) as src:
        added = sum(out.write(line) > 0 for line in src if not line.startswith("#"))
    seen = set()
    with open(probe, "rb") as fh:
        next(fh, None)
        for line in fh:
            seen.add(hashlib.blake2b(line, digest_size=12).digest())
    skipped = 0
    with open(probe, "ab") as out, open(rest_probe, "rb") as src:
        next(src, None)
        for line in src:
            if hashlib.blake2b(line, digest_size=12).digest() in seen:
                skipped += 1
            else:
                out.write(line)
    print(f"{run}: +{added} records; {rest_probe}: {skipped} probe lines already present",
          file=sys.stderr)


def cut(rest, size, prefix):
    size = int(size)
    header, out, n, piece = [], None, 0, 0
    with open(rest) as src:
        for line in src:
            if line.startswith("#"):
                header.append(line)
                continue
            if n % size == 0:
                if out:
                    out.close()
                piece += 1
                out = open(f"{prefix}_{piece:03d}.vcf", "w")
                out.writelines(header)
            out.write(line)
            n += 1
    if out:
        out.close()
    print(f"{rest}: {n} records in {piece} pieces", file=sys.stderr)


def trim(*paths):
    for path in paths:
        print(f"{path}: trimmed {trim_partial(path)} bytes", file=sys.stderr)


if __name__ == "__main__":
    if sys.argv[1] == "trim":
        trim(*sys.argv[2:])
    else:
        {"split": split, "merge": merge, "cut": cut}[sys.argv[1]](*sys.argv[2:6])
