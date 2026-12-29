# Repository contents

The [file list](../RELEASE_FILES.txt) and [SHA-256 manifest](../MANIFEST.sha256) identify the files in this snapshot. See the [code layout](code_layout.md) for the original numerical and figure directories.

| Location | Contents |
|---|---|
| [paper_protocol/](../paper_protocol/) | Entry point and source checks for the numerical solver |
| [revision_analyses/](../revision_analyses/README.md) | Orientation, prior sensitivity, weight selection, timing and resource analyses |
| [supplementary_files/](../supplementary_files/) | Files S1–S5, including the original and reduced priors, paired scores, settings and result workbooks |
| [figures/](../figures/) and [lrot_output/](../lrot_output/) | Archived artwork, inputs, saved arrays and selected numerical summaries |
| [data/go/](../data/go/README.md) | Fixed ontology and annotation files, hashes and source notices |
| [provenance/](../provenance/) | Numerical sources, verification records, resource preparation and case-specific protocols |

The [figure source index](../revision_analyses/figure_index.md) maps the revised figures to their inputs. File S2 in the supplementary directory and the [original 30-pair CSV](../lrot_output/s23_support/Supplementary_File_S2_synthetic_seed_pairs.csv) contain the same bytes.

Obtain the original tissue matrices, coordinates, annotation files and CellChatDB binaries separately. See [data preparation](../data/README.md) and [external resources](external_resources.md). The STAligner source recipe includes the upstream MIT notice and the patch used in the comparison. Third-party materials retain their own terms.

[Check or rebuild a snapshot](repository_upload.md) · [Verification by case](release_readiness.md) · [Citation](../CITATION.cff)
