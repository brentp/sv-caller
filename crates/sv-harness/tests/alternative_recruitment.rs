//! Hand-built BAM checks: alternative placements need not be produced by an aligner.
#![cfg(feature = "production")]

use sv_caller::assemble::{active_regions, assemble, reverse_complement};
use sv_caller::bam::{DUPLICATE, QC_FAIL, SECONDARY, SUPPLEMENTARY, read_bam};
use sv_caller::{Config, Extractor, Library};
use sv_harness::{AlignedSample, BamHeader, HeaderContig, MateTags, RecordBuilder};

fn reference_sequence(n: usize) -> Vec<u8> {
    let mut x = 17u64;
    (0..n)
        .map(|_| {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(x >> 60) as usize & 3]
        })
        .collect()
}

#[test]
fn xa_and_mapq_zero_are_indexed_once_and_extend_candidate_assembly() {
    let sequence = reference_sequence(120);
    let mut records = Vec::new();
    for i in 0..3 {
        let mut r = RecordBuilder::new(
            &format!("signal-{i}"),
            0,
            0,
            1000,
            &[(b'M', 50), (b'S', 20)],
        );
        r.seq = sequence[..70].to_vec();
        // Same primary sequence, multiple placements inside its own region.
        if i == 0 {
            r = r.z_tag(b"XA", "c,+1001,70M,0;c,+1011,70M,0;");
        }
        records.push(r.build());
    }
    for i in 0..2 {
        let mut r = RecordBuilder::new(&format!("remote-{i}"), 0, 1, 5000, &[(b'M', 90)]);
        r.mapq = 0;
        r.seq = reverse_complement(&sequence[30..]);
        r = r.z_tag(b"XA", "c,-1031,90M,1;bad;c,-1031,90M,1;");
        records.push(r.build());
        let mut r = RecordBuilder::new(&format!("mapq0-{i}"), 0, 0, 1030, &[(b'M', 90)]);
        r.mapq = 0; // No XA: the primary placement alone is recruitable.
        r.seq = sequence[30..].to_vec();
        records.push(r.build());
    }
    for flags in [DUPLICATE, QC_FAIL, SECONDARY, SUPPLEMENTARY] {
        let mut r = RecordBuilder::new(&format!("excluded-{flags}"), flags, 0, 1030, &[(b'M', 90)])
            .z_tag(b"XA", "c,+1031,90M,0;");
        r.mapq = 0;
        records.push(r.build());
    }
    let header = BamHeader::for_simulation(
        vec![
            HeaderContig {
                name: "c".into(),
                len: 10000,
            },
            HeaderContig {
                name: "d".into(),
                len: 10000,
            },
        ],
        "fixture",
    );
    let bam = AlignedSample::prepare(header, records, MateTags::Absent)
        .unwrap()
        .to_bam_bytes();
    let (contigs, records) = read_bam(bam.as_slice()).unwrap();
    assert!(
        records
            .iter()
            .any(|r| r.xa.as_deref().is_some_and(|s| s.contains("c,-1031")))
    );
    let config = Config::default();
    let library = Library {
        median: 350.0,
        sigma: 50.0,
        read_len: 90,
    };
    let mut extractor = Extractor::new(&config, &library, &contigs);
    for r in &records {
        extractor.push(r);
    }
    let evidence = extractor.finish();
    assert_eq!(evidence.reads.len(), 3); // Alternatives never become confident anchors.
    assert_eq!(evidence.alternatives.reads.len(), 5);
    assert_eq!(evidence.diagnostics.malformed_xa, 2);
    let regions = active_regions(&evidence, &config, &library);
    assert_eq!(regions.len(), 1);
    let sequences = regions[0].seqs(&evidence);
    assert_eq!(sequences.len(), 7); // Three local + two XA + two MAPQ0, no XA duplicates.
    assert_eq!(
        sequences
            .iter()
            .filter(|s| s.as_ref() == &sequence[30..])
            .count(),
        4
    );
    let refs: Vec<&[u8]> = sequences.iter().map(|s| s.as_ref()).collect();
    assert_eq!(assemble(&refs, 31, 2, 3, 1000)[0].seq, sequence);
    let local: Vec<&[u8]> = evidence.reads.iter().map(|r| r.seq.as_slice()).collect();
    assert_eq!(assemble(&local, 31, 2, 3, 1000)[0].seq, sequence[..70]);

    let mut only_alternatives = Extractor::new(&config, &library, &contigs);
    for r in records.iter().filter(|r| r.mapq == 0) {
        only_alternatives.push(r);
    }
    assert!(active_regions(&only_alternatives.finish(), &config, &library).is_empty());
}
