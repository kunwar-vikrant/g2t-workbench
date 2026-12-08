# NCI feature-only QC before local outcome evaluation

The author-provided v2 Nmer training source has 4,904 mutation-window records
from 70 published patient IDs. The separate test source has 8,782 records from
26 IDs. Only development labels have been extracted at this stage. Test labels
remain null in the registry and have not been used to choose the model.

The initial 200-residue importer cap rejected one canonical 277-residue test
window. The cap was increased to 512 before protocol locking. No record was
dropped. Five pairs of identical patient/sequence windows occur at distinct
source genomic variants. Their variant/transcript contexts are retained as
separate assay mutation units. Top-k therefore does not count distinct vaccine
peptides. There are no duplicate units after including those source contexts.

The initial context-free imports remain immutable in the registry for audit
history. They are superseded by `nci-nmer-development-v2-u1` and
`nci-nmer-test-v2-u1`. No model or outcome evaluation used the superseded imports.

The pre-model overlap audit found 27 test records with exact window matches in
development and 20 with a single-substitution match (counts can overlap). No
published patient IDs overlap. Training rows with exact or near test matches
will be excluded using label-free test features; no test records will be
removed. This is a disclosed transductive exclusion, not pristine external
validation. Whole-window similarity can miss shared embedded minimal epitopes.

Available modeling inputs are source gene-expression decile, exome VAF decile,
and RNA variant-detection flag, plus sequence length and hydrophobic fraction.
No HLA restriction, peptide binding, antigen presentation, normal-tissue safety,
or manufacturing measurements are invented. Expression is the available ranking
baseline. Missing binding/presentation baselines will be reported unavailable.

TESLA S4 is separately registered as already inspected. Its peptide/HLA assay
unit is not interchangeable with the NCI mutation-window unit; it is not pooled
into training or labeled a fresh held-out test.

Sources: Jared Gartner, NIH Figshare v2, training file 26042741 and test file
26040932 (CC BY 4.0). Publication: https://doi.org/10.1038/s43018-021-00197-6.
These checks do not reproduce the paper's model or establish clinical validity.
