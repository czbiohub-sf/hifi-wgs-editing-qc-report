# Terminology
In some cases our report uses terms in ways specific to computational analysis which may be different from their use in other dialects.

 - **CNV**: Copy Number Variation, specifically a large duplication or deletion event _or chromosomal abnormality_ **detected by read depth evidence**
 - **SV**: Structural Variation, specifically a sequence change (DEL, INS, INV) of at least 50 base pairs **detected by sequence alignment evidence against a reference sequence**
 - **Small Variant**: Sequence variants affecting less than 50 base pairs, including small indels and single nucleotide variations **detected by sequence alignment evidence against a reference sequence**
 - **Parent**: Referring to source cells from which an edited cell line was derived from, relationship defined in sample input JSON.  Aligning directly against a parent "reference sequence" is currently not possible while supporting arbitrary cell lines and maintaining annotation quality (though we are currently exploring options): it is important to define a parent sample against which to filter alignment-based variant calls against.
 
While CNVs are by definition structural variations, they are detected so differently by bioinformatics software that listing them together in our report is difficult and would confuse interpretation.  Therefore please find non-CNV structural variants under variant reports, and CNVs separately under the CNV report.  Also, we detect chromosomal abnormality and aneuploidy as CNV.

# Summary
Presents a table summarizing basic sample configuration (ID, expected edit specified, depth, read length).

If a parent sample relationship is not provided (or the parent sample has very low coverage), a warning banner will be displayed because of the expectation that variant interpretation (including at on- and off-targets) will be more difficult.

Also presents links to the various component reports.

# Read QC
## Read Summary Statistics
| Row                     | Description                   |
|-------------------------|-------------------------------|
| Sample ID               | Name specified in sample list |
| Number of Reads         | Total reads processed         |
| Median Read Length (bp) | (as reported by samtools)     |
| Median Read Quality     | (as reported by samtools)     |
| Mapped Percent          | % of reads aligned by `pbmm2` |
| Mean Depth              | (as reported by samtools)     |

Longer read length is better for structural variant calling.
We have not characterized a "minimum usable length," and instead note that reads are less likely to comfortably span an insert as the read length becomes shorter relative to the insertion length.  In one case we noticed that for an CRISPR insert of 1311bp, a HiFi CCS movie with median read length 7332bp resulted in 21% (6/28) of reads being incomplete observations of the edit site.

With PacBio HiFi, read quality is not really a concern -- the CCS process eliminates reads with fewer than 3 full-length subreads (consensus passes), so the HiFi reads (our pipeline input) have a read quality minimum of Phred 20 anyway.  Many will be capped at Phred 60, but especially long subreads that don't get maximum full passes come through in the Phred 20-55 range.

Low mapping rates would indicate contamination.  We have not observed a read mapping % lower than about 99.9%.

Higher depth is better.
At minimum you should expect that variants cannot be called without at least 3 reads of evidence.
This implies that observing both alleles requires 6x coverage, in ideal conditions.
Of course, even with 6x depth, if you have four reads of haplotype 1 and two reads of haplotype 2 then you aren't getting a call for haplotype 2, and a mean depth does not guarantee a _minimum_ depth for all observable regions of the genome.  Also, read evidence actually has to agree on some fraction of reads for a variant to be considered.

In short, I would not trust depth under 20x to give a reliable and complete picture of the observable genome, though if one is only interested in capturing an _incomplete_ picture, specific regions which are not problematic for sequencing or alignment (such as most single-copy genes), you may get away with mean 10x coverage.  Variant call consistency plateaus after 20x and saturates above 30x for 10kbp reads.
TODO: there should be a plot here from the subsampling analysis.

## Read Length Distribution
Histogram of read lengths.  At the point read length is an issue, your sequencing team probably caught it, but presented here alongside report results for convenience.

## Read Quality Distribution
Histogram of read quality Phred scores.  As stated above, reads will not pass HiFi filters if lower than Phred 20.  Shorter lengths in combination with low quality bias indicates sequencing issues, but your sequencing team probably caught that already.  Presented here alongside results for convenience.

## Positional Coverage
TODO: need to stick a depth overview map or IGV embedded in here.

There will be regions with 0 depth due to lack of representation in the hg38 reference.  These are primarily found in centromeric, telomeric, and the acrocentric small arms, though other smaller reference gaps or regions masked with N also dot the genome.

# Edit Validation
Edit ID: Name specified in expected edit JSON file

## Expected Edit Report

### Variants called at intended edit site
Reports structural variants (if expected edit is >=50bp) or small variants (is <50bp) at the intended edit site.

This is the coarsest view of the edit site, and mainly helps validate extreme misintegrations or input/screening problems (if no matching variants surface).

In faithful editing, should see one variant, of expected payload length.  The genotype is reported here.
We recommend reviewing any additional variants detected beyond the expected parent variants. Evaluate these on a case-by-case basis, as some may be minor modifications of a known parental variant with no biological or clinical significance.

### Read-Level Payload Integration Analysis
This table summarizes, for each read overlapping the edit site, the outcome evidenced.

 - Faithful Edit: read suggests all parts are present in expected order and quantity, with high concordance with expected sequence
 - No Edit: read suggests "wild type" unedited state.
 - Misintegration: read fails one or more assumptions, such as part(s) not meeting match threshold, multi-insertion, etc.
 - Inconclusive: read has some edit site parts in correct order and coverage, but does not cover the entire insert to fully validate.

Most reads with incomplete observations of the edit site should be categorized as "Inconclusive," but we currently see some tricky partial observations result in tricky alignments that cause the read to look like a mismatched alignment and get classified as "Misintegration," which still need to be fixed.
That is, 1 or even 2 reported misintegration when all other reads are good is probably not concerning.  Inconclusive read rate may also be a clue that reads are being cut short in the insert.

Heterozygous outcomes should show up as relatively even splits between classifications (other than inconclusive reads)

#### Insertion
 - "Faithful Edit" checks `[Left HA][Payload][Right HA]`
 - "No Edit" checks `[Left HA][Right HA]`

#### Deletion
TODO: not currently implemented
 - "Faithful Edit" checks `[gRNA1 flank][gRNA2 flank]`
 - "No Edit" checks `[gRNA1 flank][inter-cut seq][gRNA2 flank]`

#### SNV
TODO: not currently implemented
 - "Faithful Edit" checks all expected bases and no other novel variants (not mapping-based)
 - "No Edit" checks reference bases and no other novel variants (not mapping-based)
 - "Misintegration" checks any other nearby novel variants (not mapping-based)

### Consensus Sequence Annotations
At the edit site, haplotype consensus sequences are constructed and annotated in genebank format.  The parent sample consensus sequences are also provided, which may help investigating unexpected variants and CRISPR design modification according to WT.

If previous results are clear and unambiguous, digging into the annotated sequence is not necessary, but in unclear cases this consensus sequence evidence may be more clear than checking reads.

Note, however, that the haplotype consensus method requires consistent (diploid) cell outcomes.  If multiple genotypes are present in the sample, consensus sequence based on bam phasing may hide or present confused sequence.  i.e., when variant calls or read-level analysis suggest inconsistent outcomes, consensus annotation maps should not be trusted over read sequences.

## Off-Target Report
We use GuideScan2 (doi.org/10.1186/s13059-025-03488-8) to predict possible CRISPR off-target sites for the expected edit gRNA.

For each predicted off-target site, we check for any filtered variants (not in parent) within 20 bp extending from both the 5′ and 3′ ends of the off-target binding site and report them.
Because GuideScan2 allows up to 5 mismatched bases, some guides will end up with many (over 100) off-target sites checked, and it is not unusual to see 1-2 non-concerning small variants reported at one of the sites.

### Putative Off-Target Mutations
Each novel variant is presented in a table below the off-target sites table, showing variant details including position, type, variant allele fraction, and genotype.

The embedded IGV browser may be useful for evaluating putative off-target mutations in their genomic context.

# Variant Report
This report lists tables of variants flagged as "possibly concerning" by the pipeline.
Some prerequisite understanding of variant calling and our annotation is required to properly interpret this table.

Firstly, note that variants are called against GRCh38 (hg38) reference sequence, not your parent assembly.  This means that we are somewhat at mercy to the problems in the hg38 reference (its own variants, collapsed repeat/homology sequence, gaps).  In exchange for this, variants are in the correct space for annotation (by gnomAD allele frequency, sequence consequence, known database variant, etc.).
To make up for differences between hg38 and the provided lines, we recommend providing a parent sample to filter variants against.  In our experience this reduces the concerning variant calls listed by ~75% (unfortunately, this implying that at least 75% of calls are merely differences from hg38).  The number of variants filtered by matching parent variants are listed in the summary tables at the top of the page.
In our experience, (as of 2026-01-27) we see slightly over 100 "concerning small variants" and 1-4 "concerning structural variants" reported in good-coverage successful lines with parent filtering.

"Concerning" means all of the following apply
 - The variant passed basic quality filtering
 - Not found as variant in the parent sample (after truvari normalization)
 - (Small Var) gnomAD population allele frequency, if present, is < 0.001
 - (Small Var) VEP "Impact" rating is HIGH or MODERATE (i.e. usually amino acid consequences)
 - (Small Var) The variant is not "Tolerated" according to SIFT or "Benign" according to PolyPhen
 - (Structural Var) Not a known high-frequency population SV
 - (Structural Var) (AnnotSV pathogenicity score)[https://www.lbgi.fr/AnnotSV/ranking] is >= 0.30 (leaning pathogenic within "uncertain significance")

There are some important limitations that should inform interpretation.
 - a variant not characterized (or not characterized in human populations) will not have gnomAD AF, weakening this rare variant check.  (Around half of small variants we see are not known to be rare, just missing AF).
 - "Impact" more or less selects for annotated coding regions (also splice acceptor...).  We tend to see some of the same "Gene" entries show up between samples and lines, such as MUC2, MUC4, NPIPB, NBPF, GOLGA6L, USP17, LOC124903229, LOC124905153.  Many of these recurring concern sites overlap hg38 low mapping/segmental duplication regions and may reflect reference/mappability issues more than true concerning variants. (TODO: color-code these rows, and add a point recommending looking at non-problematic site variants first)
 - (Structural Var) "TRDN;LOC105377982 DEL-6059 0/1" and "TRPM4 DEL-3145 ./1" show up between samples and lines in our experiments.
 - We suspect that false negatives in parent variant calling occurs at some rate, and this leads to various technical noise variants being surfaced in the variant report (especially at loci such as the above).
 - The "Depth" and "VAF" fields may be inexact or not match pileup depth in some cases where the variant caller considers some reads "uninformative" and drops them from allele counting.
 - The "Depth" and "VAF" fields may be inaccurate at multiallelic sites.
 - (Structural Var) "Depth" and "VAF" fields may be estimated or unavailable if a variant was called using assembly evidence.

## Variant Report: Small Variants
Small variants after parent-filtering that pass a basic "concern" filter are presented in a table.
Only variants with an (Ensembl IMPACT rating)[https://grch37.ensembl.org/info/genome/variation/prediction/predicted_data.html] of at least "MODERATE" is presented.  These are generally variants that affect the protein or could disrupt transcription.

### Typical WGS counts by IMPACT category
This is an example of the small var counts by IMPACT rating for `czML1181`, KOLF-2.1J-derived line with C-terminus mEGFP insertion at LAMP1 vs parent KOLF2.1J.  All variant counts are against hg38 and after basic quality filtering*.  `Edit (-Parent)` is a successfully CRISPR-edited child line after filtering out `Parent` variants (via `truvari` matching), i.e. what would be presented for a typical edited line case.

(* `(PASS), AF ≤ max_af, nhomalt ≤ max_nhomalt, AC ≤ max_ac, GQ ≥ 20, AB ≥ 0.20, DP ≥ 6`)
| IMPACT   | Parent   | Edit (-Parent)  |
|:---------|---------:|----------------:|
| High     |      518 |              37 |
| Moderate |    12958 |             443 |
| Low      |    18948 |             318 |
| Modifier |  5384875 |          148110 |

We identified a behavior in our GLnexus configuration that caused low-quality overlapping variants to prevent the well-evidenced overlapping variant presence in joint-call output.  These are the numbers observed after requiring a minimum allele quality of Phred 2 before attempting overlap merging.
For comparison we show the effect of this GLnexus sensitivity change on small variant counts.  (Note that `Edit (-Parent)` difference will show effect of both lower sensitivity and any parent variants now visible for parent filtering -- consider e.g. LOW total `Parent` calls decrease by 13 while `Edit (-Parent)` filtered calls decrease by 37.)
| IMPACT   | Parent   | Edit (-Parent)  |
|:---------|---------:|----------------:|
| High     |      516 |              32 |
| Moderate |    12919 |             412 |
| Low      |    18935 |             281 |
| Modifier |  5368444 |          131291 |

### Allele Frequency (AF) common variant filtering
`gnomAD AF` is a gnomAD allele database maximum human population allele frequency, if available, and can be compared to the sample VAF (variant allele fraction, estimated fraction of reads supporting the variant).

We also filter out any variants with a gnomAD `max_af` of greater than 0.001, intent being to ignore any known variants which are common in any human population.
The result is that listed variants are a mix of
 - rare variants
 - variants with no database information

In our findings, composition leans toward the latter.

### Predicted pathogenicity filtering
Variants that have a predicted pathogenicity of "tolerated" by SIFT or "benign" by PolyPhen are also not surfaced in the report table.

Like AF filtering, this means remaining variants are a mix of "predicted pathogenic" and "I don't know" scores.
Unfortunately, we can't at this time provide more guidance interpreting these scores or their patterns.

Because of this, the pathogenicity predictions are not displayed directly in the concerning variants tables at this time due to the low informativity.
Instead, the Ensembl `Consequence` field is recommended as an explanation for why a variant is surfaced.

### Known patterns and general interpretation
to repeat from general variant report guidance:
> "Impact" more or less selects for annotated coding regions (also splice acceptor...).  We tend to see some of the same "Gene" entries show up between samples and lines, such as MUC2, MUC4, NPIPB, NBPF, GOLGA6L, USP17, LOC124903229, LOC124905153.  Many of these recurring concern sites overlap hg38 low mapping/segmental duplication regions and may reflect reference/mappability issues more than true concerning variants.

We suspect that in some problematic mapping cases, e.g. in the GOLGA6 family, variants may be reported with greater than expected frequency due in part to poor characterization by older sequencing technologies, including those used to construct the hg38 reference genome.
We pull this informative snippet from the NCBI gene page for GOLGA6A:
> This gene is found in a large, low copy repeat sequence or duplicon that is found in multiple copies, that are greater than 90% similar, on chromosome 15. Duplicons are associated with deletions, inversions and other chromosome rearrangements that underlie genomic disease.

and urge caution interpreting the impact of small variants at this time.  We recommend checking if an indel seems repetitive, and using the embedded IGV viewer to check whether its position overlaps with the "Low Map + SegDup" reference annotation track.

TODO: We hope to improve the reliability of variant calls in the future by reducing our reliance on alignment to the hg38 reference, but this remains experimental due to annotation and filtering requirements.

## Variant Report: Structural Variants
Structural Variants come from two sources:
 - alignment-based variant calls (pbmm2 -> sawfish)
 - assembly-based variant calls (hifiasm -> PAV)

Only very large structural variants (>1000bp) called by PAV are kept, for smaller structural variants we trust the pbsv calls.

Our current assembly-based calling has a tradeoff; while it detects very large (I've seen 99Mbp) structural variants, because we lose read-level agreement information after  assembly, we do not get read depth or VAF metrics directly for variants called by assembly, which can make evaluating those variants more difficult.  When possible we fill in mean depth over the call from another source (mosdepth), but cannot recover VAF.

### AnnotSV concern filtering
We use AnnotSV to annotate structural variants and overlapped genes.
Like in small variants, we use AnnotSV's scoring as a predicted pathogenicity filter, keeping variants with score ≥ 0.3 (where -0.99 is "benign", -0.89 to 0.89 is uncertain significance, and 0.99 is "pathogenic")

In our tests we find that most variants that pass this filter have score of "0.9", and the uncertain range in [0.0, 0.3) includes lower quality, less "concerning" variants.

Variants that pass tend to affect genes annotated in GenCC to be disease-related.
One example, NC_000001.11:g.155190202_155190379del (or, a 177bp deletion in chr1), overlaps coding sequence of MUC1 by 1bp.  MUC1 is associated with a kidney disease in GenCC, and this variant implies a frameshift.  This variant gets an AnnotSV score of 0.9, "Likely Pathogenic."

### Known patterns and general interpretation
Total structural variant calls tend to be in the tens of thousands, the vast majority being related to genomic repeats.  The concerning structural variants report acts as a low-pass filter on these variants by flagging SVs predicted to be pathogenic.

Unlike small variants, structural variant quality is influenced more by the sequencing quality of both the parent and child lines, due to the need for reads spanning a variant to make a confident SV call.  Shorter reads and lower sequencing depth increases the chances an SV fails detection, which leads to (if in parent) false positives or (if in child) false negatives.

Like small variants, structural variant calls are limited by the quality of the reference genome.  Variant calls may be artifacts of mappability issues, variants in the reference itself, and, we suspect, reference gaps.

For the most part, this reference noise is filtered out when looking at edited lines with parent-filtering (with caveat of sequencing quality).

Still, at least in our iPSC lines, we tend to see a few SVs called repeatedly between samples and lines:
 - chr3:151424675 DEL of 6079bp in TRDN;LOC105377982
 - DEL of 3145bp in TRPM
 - SVs overlapping MUC1 seem to surface more often

TODO: are these variants "related" to parent variants, but differing by a few bp over time and thus not filtered?  that is, how much can an INS differ in sequence but not in position from a parent variant to escape parent matching?  how much can a DEL differ in length to not be merged?

Disease-association annotation at the gene level will result in false positives for structural variants that overlap but do not disrupt gene function, and structural variants surfaced must be evaluated on a case-by-case basis and in context of the intended experiment.

In lines with very good parent sequencing quality we tend to see 0 or 1 concerning structural variants after filtering.  In a poorly filtered line up to 8 "concerning" variants surfacing is not unusual.  Without parent reads to filter against, up to 10 or so "concerning" structural variants (very likely reflecting "variants" in GRCh38) are observed with HiFi WGS.

# CNV Report
## Sample Information
Lists the sample ID, specified sex, and time of report creation.

## CNV Summary Statistics
| Row | Description | 
|-----|-------------|
| Total CNV Calls       | # CNVs called by sawfish  |
| Deletions             | # loss in copy number     |
| Duplications          | # gain in copy number     |
| Total Length Affected | bases covered by CN calls |

## CNVpytor Normalized Read Depth Analysis (Plot)
CNVpytor-generated manhattan plot of read depth-based copy number predictions under diploid assumptions.

The Y-axis, "RD [CN]" can be read as "Read Depth normalized to predict Copy Number."
CNVpytor's manhattan plot finds a read depth baseline and shows deviation from this baseline.  If read depth in a bin (100kbp) is higher than expected, the dot is above 2; if lower, the dot is below 2.

Mapping-based read depth may be higher than average if
 - the region is a very long repetitive region, or has genuine segment duplications.
 - the region is duplicated across multiple positions on the genome and alternate positions are masked out of the reference to prevent multimapping.
 - the region is, for any reason, preferentially sequenced or aligned to.
 - genuine duplication aneuploidy.
 
Mapping-based read-depth may be lower than average if
 - the region is adjacent to a very long repetitive region
 - the region is not possible to align to due to reference gaps, or reference masking to avoid multimapping issues.
 - the region is, for any reason, less accessible to sequencing.
 - genuine deletion aneuploidy.

Commonly we see sparse very high depth around the fringes of reference gaps, then very low depth over the length of the gap, such as centromeric and telomeric regions, and the short arms of the acrocentric chromosomes 13, 14, 15, 21, and 22.  Around half of chromosome Y is also unmappable in GRCh38.

These deviations are expected, and a limitation of the reference and sequence alignment.
This plot is most useful as a visual summary of very large karyotypic abnormalities, aiding in catching trisomy or several-megabase CNVs, where, counterintuitively, the extreme length can become a problem for structural variant calling to detect and report accurately.

## Copy Number Variation Calls (Table)
Table of every Sawfish CNV call.  Large "% of Respective Chromosome" is shaded red, low "% Overlap with Parent CNV" is shaded yellow.  Any non-shaded CNV is probably safe to ignore.

This table is provided for completeness, but generally not informative without context such as available in the IGV embedded browser.

Known challenges with interpretation:
 - Many small CNVs, upon inspection, will be overlapping problematic reference regions (either known duplications, centromeres, or telomeres), where depth is highly unreliable (and thus CN estimation unreliable).  Small centromeric, telomeric, or acrocentric small arm CNVs can be ignored.
 - Normal male chrX and chrY ploidy tend to be flagged as CNV.
 - chrY seems to generally have reference mappability issues.
 - Because Sawfish calls CNVs in intervals of 1000bp, % parent overlap may be understated.

The table can be used to view (by clicking the 👁︎ icon) the genomic context for CNVs that are apparent from the manhattan plot, or those highlighted for being large and not shared with parent.
