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
