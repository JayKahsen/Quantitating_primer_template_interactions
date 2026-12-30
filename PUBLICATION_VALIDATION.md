# Publication audit - 29 December 2026

Article: https://doi.org/10.7717/peerj.17787

| Check | Verified result | Limit or remaining work |
|---|---|---|
| Figures 3-6 | Both figure entry points completed; exports include Figure 3, 4A/B, 5A/C and Figure 6. | The script calls the published Figure 5C component Fig_5b.png; README mapping added. |
| Input and derived-table identity | All 24 pre-existing data_tables files remain byte-identical after recomputation, including index, mismatch, t-test and A1 regional summaries. | FASTQ reconstruction not repeated; retained processed inputs were used. |
| Visual comparison | Main point distributions, stacked-bar patterns, ordination groups and regional error-rate patterns agree with the article. | Final panel assemblies, colored strips/backgrounds, Figure 3 pairwise annotations and table panels 3E, 4C-E, 5B/D are absent from current exports. |
| Display repair | Corrected Figure 4B temperature legend: second entry previously repeated 45 degrees instead of 55 degrees. | Underlying temperature groups and values unchanged. |
| Remaining artwork | Figures 1/2 are schematics; complete editable published layouts were not found in this repository. | Further work is needed for exact composite reproduction, using source artwork or an explicitly reconstructed assembly. |

Evidence: local `validation/` contains run logs, before/after SHA-256 checks, and rendered paper comparisons. `local_history/before_publication_audit_20261229.zip` preserves the pre-run inputs and outputs. Figures are recalculated, not copied from the publication.
