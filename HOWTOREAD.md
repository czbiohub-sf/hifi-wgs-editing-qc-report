# Edit Validation
| Edit ID | Name specified in expected edit JSON file |

## Expected Edit Report

### Variants called at intended edit site
Reports structural variants (if expected edit is >=50bp) or small variants (is <50bp) at the intended edit site.

This is the coarsest view of the edit site, and mainly helps validate extreme misintegrations or input/screening problems (if no matching variants surface).

In faithful integration, should see one variant, around expected payload length.  The genotype is reported here.
We occasionally see other variants called, which must be considered on a case by case basis, e.g. sometimes they are inconsequential changes to an existing parent variant
