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
That is, 1 reported misintegration when all other reads are good is probably not concerning.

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
