//! VEP's 3′ shift of indels, as far as it reaches the plugin.
//!
//! When VEP runs with `--hgvs`, it shifts each insertion or deletion as far
//! as possible in the transcript's 3′ direction to write HGVSp
//! (`TranscriptVariationAllele::_genomic_shift` and `perform_shift`). The
//! shifted CDS coordinates stay cached on the TranscriptVariation
//! (`_get_alternate_cds` calls `cds_end(undef, strand × shift_length)`), and
//! the plugin, run after the HGVS fields, reads that `cds_end`. The CSQ's
//! `CDS_position` was written before the shift. So with `--hgvs`, the
//! plugin's PERCENTILE of an indel in a repeat is that of its 3′-shifted
//! copy, while its GERP distance uses the unshifted position.

use crate::model::{Transcript, TvAllele, VariationFeature};
use crate::resources::{ResourceError, Resources};

/// Bases VEP reads on each side to shift (`$area_to_search`).
const AREA: i64 = 1000;

/// `perform_shift` on the genome, in the transcript's direction: how many
/// bases the inserted or deleted sequence can move 3′. 0 for anything that
/// is not a simple insertion or deletion.
pub fn shift_length(
    vf: &VariationFeature,
    strand: i8,
    res: &dyn Resources,
) -> Result<i64, ResourceError> {
    let alleles: Vec<&str> = vf.allele_string.split('/').collect();
    let [reference, alt] = alleles.as_slice() else {
        return Ok(0);
    };
    let seq: Vec<u8> = match (*reference, *alt) {
        ("-", ins) if ins != "-" => ins.as_bytes().to_vec(),
        (del, "-") if del != "-" => del.as_bytes().to_vec(),
        _ => return Ok(0),
    };
    let mut seq = seq;
    let len = seq.len() as i64;
    let mut shift = 0i64;
    if strand == 1 {
        let post = res
            .reference(&vf.chrom, vf.end + 1, vf.end + AREA)?
            .into_bytes();
        let mut limit = post.len() as i64 - len;
        if limit < 0 {
            limit = post.len() as i64;
        }
        let mut n = 0i64;
        while n <= limit {
            let next = post.get(n as usize).copied();
            if Some(seq[0]) != next {
                break;
            }
            shift += 1;
            seq.rotate_left(1);
            n += 1;
        }
    } else {
        let pre = res
            .reference(&vf.chrom, (vf.start - AREA).max(1), vf.start - 1)?
            .into_bytes();
        let mut limit = pre.len() as i64 - len + 1;
        if limit < 0 {
            limit = pre.len() as i64;
        }
        let mut n = 1i64;
        while n <= limit {
            let next = (pre.len() as i64 - n)
                .try_into()
                .ok()
                .and_then(|i: usize| pre.get(i).copied());
            if Some(*seq.last().unwrap()) != next {
                break;
            }
            shift += 1;
            seq.rotate_right(1);
            n += 1;
        }
    }
    Ok(shift)
}

/// cDNA position of a genomic base, if it is in an exon.
fn cdna_of(tr: &Transcript, g: i64) -> Option<i64> {
    let mut acc = 0;
    for &(s, e) in &tr.exons {
        if (s..=e).contains(&g) {
            return Some(
                acc + if tr.strand == -1 {
                    e - g + 1
                } else {
                    g - s + 1
                },
            );
        }
        acc += e - s + 1;
    }
    None
}

/// The `cds_end` the plugin reads after VEP's HGVS shift: the CSQ's
/// `cds_end` moved by the shift when the shifted base is still coding;
/// otherwise the unshifted one (VEP's mapper finds a gap and falls back,
/// `BaseTranscriptVariation::cds_coords`). On 36 production families this
/// gives the plugin's value on every row.
pub fn shifted_cds_end(
    tr: &Transcript,
    vf: &VariationFeature,
    tva: &TvAllele,
    res: &dyn Resources,
) -> Result<Option<i64>, ResourceError> {
    let Some(cds_end) = tva.cds_end else {
        return Ok(None);
    };
    let shift = shift_length(vf, tr.strand, res)?;
    if shift == 0 {
        return Ok(Some(cds_end));
    }
    // The base whose CDS number is `cds_end`: the 3'-most deleted base, or
    // the 5' flank of an insertion, in transcript order.
    let insertion = vf.start > vf.end;
    let base = match (tr.strand, insertion) {
        (1, false) => vf.end,
        (1, true) => vf.end,
        (_, false) => vf.start,
        (_, true) => vf.start,
    };
    let moved = base + tr.strand as i64 * shift;
    let cds_len = tr.cdna_coding_end.unwrap_or(0) - tr.cdna_coding_start.unwrap_or(0) + 1;
    let shifted = match (cdna_of(tr, base), cdna_of(tr, moved)) {
        // moved within the exons: by the same number of cDNA bases
        (Some(from), Some(to)) => cds_end + (to - from),
        // from an exon edge (an insertion between intron and exon) into
        // the exon: the shifted base's own CDS number
        (None, Some(to)) => to - tr.cdna_coding_start.unwrap_or(0) + 1,
        _ => return Ok(Some(cds_end)),
    };
    Ok(Some(if (1..=cds_len).contains(&shifted) {
        shifted
    } else {
        cds_end
    }))
}
