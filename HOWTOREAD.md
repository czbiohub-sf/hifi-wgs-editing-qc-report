# Edit Validation
| Edit ID | Name specified in expected edit JSON file |

## Expected Edit Report

### Variants called at intended edit site
Reports structural variants (if expected edit is >=50bp) or small variants (is <50bp) at the intended edit site.

This is the coarsest view of the edit site, and mainly helps validate extreme misintegrations or input/screening problems (if no matching variants surface).

In faithful integration, should see one variant, around expected payload length.  The genotype is reported here.
We occasionally see other variants called, which must be considered on a case by case basis, e.g. sometimes they are inconsequential changes to an existing parent variant

### Read-Level Payload Integration Analysis
This table summarizes, for each read overlapping the edit site, the outcome evidenced.

 - Faithful Edit: read suggests all parts are present in expected order and quantity, with high concordance with expected sequence
 - No Edit: read suggests "wild type" unedited state.
 - Misintegration: read fails one or more assumptions, such as part(s) not meeting match threshold, multi-insertion, etc.
 - Inconclusive: read has some edit site parts in correct order and coverage, but does not cover the entire insert to fully validate.

Most reads with the edit site offcut should be categorized as "Inconclusive," but we currently see some tricky partial observations result in tricky alignments that cause the read to look like a mismatched alignment and get classified as "Misintegration," which still need to be fixed.
That is, 1 or even 2 reported misintegration when all other reads are good is probably not concerning.  Inconclusive read rate may also be a clue that reads are being offcut in the insert.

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

For each off-target site, we check for any novel variants (not in parent) within 20bp of the off-target binding site and report them.
Because GuideScan2 allows up to 5 mismatched bases, some guides will end up with many (over 100) off-target sites checked, and it is not unusual to see 1-2 non-concerning small variants reported at one of the sites.

### Putative Off-Target Mutations
Each novel variant is presented in a table below the off-target sites table, showing variant details including position, type, variant allele fraction, and genotype.

The embedded IGV browser may be useful for evaluating putative off-target mutations.

# Variant Report
This report lists tables of variants flagged as "possibly concerning" by the pipeline.
Some prerequisite understanding of variant calling and our annotation is required to properly interpret this table.

Firstly, note that variants are called against GRCh38 (hg38) reference sequence, not your parent assembly.  This means that we are somewhat at mercy to the problems in the hg38 reference (its own variants, collapsed repeat/homology sequence, gaps).  In exchange for this, variants are in the correct space for annotation (by gnomAD allele frequency, sequence consequence, known database variant, etc.).
To make up for differences between hg38 and the provided lines, we recommend providing a parent sample to filter variants against.  In our experience this reduces the concerning variant calls listed by ~75% (unfortunately, this implying that at least 75% of calls are merely differences from hg38).  The number of variants filtered by matching parent variants are listed in the summary tables at the top of the page.
In our experience, (as of 2026-01-27) we see slightly over 100 "concerning small variants" and 1-4 "concerning structural variants" reported in good-coverage successful lines with parent filtering.

"Concerning" means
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
 - We suspect that false negatives in parent variant calling occurs at some rate, and this leads to various technical noise variants being surfaces in the variant report (especially at loci such as the above).
 - The "Depth" and "VAF" fields may be inexact or not match pileup depth in some cases where the variant caller considers some reads "uninformative" and drops them from allele counting.
 - The "Depth" and "VAF" fields may be inaccurate at multiallelic sites.
 - (Structural Var) "Depth" and "VAF" fields may be estimated or unavailable if a variant was called using assembly evidence.
