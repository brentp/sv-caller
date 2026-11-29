# Large-indel caller literature: HG002 screens

Three independent investigations used the cached `mergedseed-v1` svx calls and
HG002 BAMs. The caller binary matches the clean current svx build (SHA256
`31f7f9a0824f284b711ef16387a3ad1698a8e06166b465b64c0764f116937153`). No
production change was adopted. Tests are retrospective on previously studied
slices, so chr20 is an aggregate check, not a wholly untouched holdout.

- **Scalpel:** local microassembly, adaptive k-mer length, and allele-specific
  k-mer coverage balance. [Narzisi et al.](https://doi.org/10.1038/nmeth.3069)
  describe repeat-aware microassembly; [Fang et al.](https://doi.org/10.1186/s13073-014-0089-z)
  examine coverage and chi-square quality. A bounded [allele k-mer proxy](experiment-scalpel-allele-kmer.md),
  using the published chi-square cutoff 20, reduced chr19 strict FP from 20 to 15,
  but lost 56 truth matches (205 to 149) and lowered strict precision from
  90.43% to 90.13%. This proxy is not a faithful Scalpel implementation.
- **ExpansionHunter Denovo and GangSTR:** anchored in-repeat reads and joint
  use of fragment classes. [Dolzhenko et al.](https://doi.org/10.1186/s13059-020-02017-z)
  and [Mousavi et al.](https://doi.org/10.1093/nar/gkz501) motivate the test.
  An [extended-motif anchored-read screen](experiment-extended-motif-irr.md)
  was enriched among false calls but a fixed filtered-callset rebench lost 12
  chr19 and 18 chr20 truth events. It remained below Manta precision on chr20
  strict and both location-aware lanes. It was a proxy and not a repeat-genotype
  implementation; repeated exploration makes its descriptive p-values
  non-confirmatory.
- **Pindel, Manta and ScanIndel:** breakpoint-oriented read realignment,
  breakpoint graph reasoning, and pooling clipped and unmapped reads. The
  [alignment screen](experiment-gapped-aligner-literature.md) did not
  distinguish false from true calls using its edge-mismatch proxy. ScanIndel's
  [broader unmapped-read pool](experiment-scanindel-unmapped-pool.md) could not
  be evaluated because the supplied chromosome BAMs lack the relevant unmapped
  mate sequences. See [ScanIndel's methods](https://doi.org/10.1186/s13073-015-0251-2).

The per-truth funnel rows for the extended-motif screen are retained in
[chr19](experiment-extended-motif-irr/chr19.funnel.tsv) and
[chr20](experiment-extended-motif-irr/chr20.funnel.tsv). The screen was applied
by removing calls, not tagging them with FILTER, so its post-screen funnel shows
remaining evidence rather than explicitly labeling those removed records.
