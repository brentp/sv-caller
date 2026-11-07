# Documentation Index

Start with [caller-design.md](caller-design.md) for the architecture and data-pass
budget, then [implementation-plan.md](implementation-plan.md) for the build order.
The first target is one single-sample `call` command: one sequential BAM/CRAM scan,
compact evidence, clustering, conservative typing, filters, and VCF output.

The full caller extends that path. Assembly, genotyping, depth/CNV, somatic and
cohort analysis, and persistent evidence storage are staged capabilities. They
are not prerequisites for the first VCF. Build the
[site simulation harness](testing-harness.md) before the first calling slice
so agents can iterate rapidly on deterministic cases and reference-only controls.

**SVSIG v1 is a deferred storage draft; it does not define the scope of the first
caller release.**

| Document | Purpose |
|---|---|
| [caller-design.md](caller-design.md) | Authoritative scope, shared evidence model, bounded state, pass budget, and extension boundaries |
| [implementation-plan.md](implementation-plan.md) | Small end-to-end milestones, acceptance criteria, and benchmark-driven extensions |
| [discovery-filtering.md](discovery-filtering.md) | Opt-in repeat discovery, span evidence, filter thresholds and replay |
| [multi-context-assembly.md](multi-context-assembly.md) | Longest-supported-context assembly, accuracy, resource limits and reproducibility |
| [looped-contigs.md](looped-contigs.md) | Optional rejection of looped assembly walks and measured sensitivity–precision tradeoffs |
| [recall-research.md](recall-research.md) | Repeat-associated recall gaps, literature and current hypotheses |
| [long-allele-recruitment.md](long-allele-recruitment.md) | Long-insertion read-recruitment audit and bounded next experiment |
| [allele-fit-evidence.md](allele-fit-evidence.md) | Method-labeled advisory ALT fit evidence, interpretation and development audit |
| [read-balance.md](read-balance.md) | Comparing supported haplotypes with local reads, conservative contradiction handling and measured precision |
| [precision-recall-round8.md](precision-recall-round8.md) | Tandem junction recovery, error/SNP/indel guards and follow-up hypotheses |
| [hg002-real-data.md](hg002-real-data.md) | Real 30× HG002 acquisition, library calibration, GIAB/Truvari method and scalability validation |
| [dysgu-comparison.md](dysgu-comparison.md) | Matched simulation comparison with Dysgu and methods worth exploring |
| [experiments.md](experiments.md) | What has been tried against the harness, what it did, and the current scores |
| [alternative-recruitment.md](alternative-recruitment.md) | How XA and MAPQ 0 reads join local assembly |
| [testing-harness.md](testing-harness.md) | Known, inline, or generated events to heterozygous simulated reads aligned on request, production-function tests, fixed-seed agent iteration, and failure replay |
| [signal-extraction.md](signal-extraction.md) | One-scan extraction, in-stream calibration, temporary storage, and shared targeted follow-up |
| [extraction-rules.md](extraction-rules.md) | Concrete extraction defaults, CIGAR indels, SA/mate handling, fragment identity, and boundary cases |
| [clustering.md](clustering.md) | Junction/breakend clustering, support merging, and optional depth/cohort extensions |
| [classification.md](classification.md) | Conservative simple typing and VCF representation, then assembly/complex-event refinement |
| [genotyping.md](genotyping.md) | Initial support/filter output, targeted reference counting, germline/somatic models, and validation |
| [binary-format.md](binary-format.md) | Deferred SVSIG storage proposal, including assembly, depth, and cohort layouts; gaps to resolve before freezing it |
| [implementation-notes.md](implementation-notes.md) | Initial code organization and provisional assembly/alignment dependency choices |
| [signals.md](signals.md) | Evidence and literature survey for the full caller; not an implementation checklist |

If a detailed extension needs broader evidence or another read fetch, its design
must state that cost. The pass budget in `caller-design.md` takes precedence over
older assumptions about always writing sidecars or staying BAM-free downstream.
