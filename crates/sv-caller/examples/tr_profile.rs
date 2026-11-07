//! Diagnostic: depth and fragment-span profile of every reference tandem repeat in a
//! window. Not used by the caller.
//!
//! usage: tr_profile BAM REF CONTIG START END MEDIAN PREFIX > out.tsv
use std::fs::File;
use std::io::{BufReader, Write};

use sv_caller::bam::{BamScan, DUPLICATE, QC_FAIL, REVERSE, SECONDARY, SUPPLEMENTARY, UNMAPPED};
use sv_caller::reference::{Fasta, RefSource};
use sv_caller::repeat::find_tandem_repeats;

fn main() -> sv_caller::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (bam, reference, contig) = (&a[1], &a[2], &a[3]);
    let start: i64 = a[4].parse().unwrap();
    let end: i64 = a[5].parse().unwrap();
    let median: f64 = a[6].parse().unwrap();
    let fasta = Fasta::open(reference)?;
    let lo = (start - 5000).max(0);
    let hi = end + 5000;
    let n = (hi - lo) as usize;
    let mut cov_all = vec![0i32; n + 1];
    let mut cov_q = vec![0i32; n + 1];
    // (left read end, right read start, tlen)
    let mut frags: Vec<(i64, i64, i64)> = Vec::new();
    let mut scan = BamScan::open(BufReader::new(File::open(bam).unwrap()))?;
    let tid_of = scan.contigs.iter().position(|c| c.0 == *contig).unwrap() as i32;
    scan.for_each(|r| {
        if r.has(UNMAPPED | SECONDARY | SUPPLEMENTARY | DUPLICATE | QC_FAIL) || r.tid != tid_of {
            return Ok(());
        }
        let mut p = r.pos;
        for &(op, len) in &r.cigar {
            let len = i64::from(len);
            match op {
                b'M' | b'=' | b'X' => {
                    let (s, e) = ((p - lo).clamp(0, n as i64), (p + len - lo).clamp(0, n as i64));
                    if s < e {
                        cov_all[s as usize] += 1;
                        cov_all[e as usize] -= 1;
                        if r.mapq >= 20 {
                            cov_q[s as usize] += 1;
                            cov_q[e as usize] -= 1;
                        }
                    }
                    p += len;
                }
                b'D' | b'N' => p += len,
                _ => {}
            }
        }
        if r.tlen > 0
            && r.mate_tid == r.tid
            && !r.has(REVERSE)
            && r.mapq >= 20
            && r.mate_mapq.is_some_and(|q| q >= 20)
            && r.tlen < 5000
        {
            frags.push((r.ref_end(), r.mate_pos, r.tlen));
        }
        Ok(())
    })?;
    for c in [&mut cov_all, &mut cov_q] {
        let mut run = 0;
        for v in c.iter_mut() {
            run += *v;
            *v = run;
        }
    }
    frags.sort_unstable();
    let seq = fasta.fetch(contig, lo as u64, hi as u64)?;
    let mut repeats = find_tandem_repeats(&seq, 200, 0.8);
    repeats.retain(|t| t.end - t.start >= 30);
    repeats.sort_by_key(|t| (t.start, t.end));
    // Overlapping or adjacent pieces of one array, at any period, become one array.
    // The period of its longest piece describes it.
    let mut arrays: Vec<(i64, i64, usize, f64, i64)> = Vec::new();
    for t in repeats {
        if let Some(a) = arrays.last_mut()
            && t.start <= a.1 + 10
        {
            a.1 = a.1.max(t.end);
            if t.end - t.start > a.4 {
                (a.2, a.3, a.4) = (t.period, t.identity, t.end - t.start);
            }
            continue;
        }
        arrays.push((t.start, t.end, t.period, t.identity, t.end - t.start));
    }
    let mean = |c: &[i32], s: i64, e: i64| -> f64 {
        let (s, e) = ((s - lo).clamp(0, n as i64) as usize, (e - lo).clamp(0, n as i64) as usize);
        if s >= e {
            return f64::NAN;
        }
        c[s..e].iter().map(|&v| f64::from(v)).sum::<f64>() / (e - s) as f64
    };
    // Fragments with both reads outside [s, e).
    let spanning = |s: i64, e: i64| -> Vec<i64> {
        let first = frags.partition_point(|f| f.0 < s - 3000);
        frags[first..]
            .iter()
            .take_while(|f| f.0 <= s)
            .filter(|f| f.1 >= e)
            .map(|f| f.2)
            .collect()
    };
    let mut hist = vec![0u32; 5000];
    for f in &frags {
        hist[f.2 as usize] += 1;
    }
    let h = std::fs::File::create(format!("{}.tlen", a[7])).unwrap();
    let mut h = std::io::BufWriter::new(h);
    for (t, c) in hist.iter().enumerate() {
        writeln!(h, "{t}\t{c}").unwrap();
    }
    let out = std::io::stdout();
    let mut out = out.lock();
    writeln!(out, "chrom\tstart\tend\tperiod\tidentity\tlen\tgc\tflank\tflank_q\tarray\tarray_q\tctrl\tspans").unwrap();
    for (s, e, period, identity, _) in arrays {
        let (us, ue) = (s as usize, e as usize);
        let (s, e) = (lo + s, lo + e);
        if s < start || s >= end {
            continue;
        }
        let unit = &seq[us..ue];
        let gc = unit.iter().filter(|&&b| b == b'G' || b == b'C').count() as f64 / unit.len() as f64;
        let flank = (mean(&cov_all, s - 600, s - 100) + mean(&cov_all, e + 100, e + 600)) / 2.0;
        let flank_q = (mean(&cov_q, s - 600, s - 100) + mean(&cov_q, e + 100, e + 600)) / 2.0;
        let span = spanning(s, e);
        let ctrl = (spanning(s - 1500, e - 1500).len() + spanning(s + 1500, e + 1500).len()) as f64 / 2.0;
        let list: Vec<String> = span.iter().map(|x| x.to_string()).collect();
        writeln!(
            out,
            "{contig}\t{s}\t{e}\t{period}\t{identity:.3}\t{}\t{gc:.3}\t{flank:.1}\t{flank_q:.1}\t{:.1}\t{:.1}\t{ctrl}\t{}",
            e - s,
            mean(&cov_all, s, e),
            mean(&cov_q, s, e),
            list.join(",")
        )
        .unwrap();
    }
    Ok(())
}
