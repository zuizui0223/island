# Source-domain preflight, 10 December 2026

The user-requested native-source-domain test is separate from the closed Bombus-share analysis and from Article A PR386. No plant outcomes opened.

## Verified public data

Laborieux et al. 2026, PNAS 123:e2620558123, DOI 10.1073/pnas.2620558123. The article's concept DOI 10.5281/zenodo.20525239 resolves to the versioned record 10.5281/zenodo.20525240 (published 3 June 2026); Zenodo and DataCite both indicate CC BY 4.0. Actual metadata run [48491147337](https://github.com/zuizui0223/island/actions/runs/48491147337) succeeded. The deposited readme and scripts were read, not executed, with exact sizes and MD5 verified in successful [run 48491262345](https://github.com/zuizui0223/island/actions/runs/48491262345). Readme SHA256 47106a5770245a12e30176508144650fa1d0977173cac7a6563d02117c18aad4; matrix-generation R script SHA256 171527032bef424e3866514bad0af2abf80d5b16b3279a1f502b700b22e3339d.

- `data.zip` (126,014,850 bytes, MD5 4bfd250a66d21c791d0a55db08b5ada6) contains the documented intermediate `bee_presence_only_matrix_15deg.csv`.
- `Hexgon_shapefile.zip` (13,239,571 bytes, MD5 999c8c9eb6688628588d0d794ac390e1) provides the grid.
- `sdm.zip` (21,650,768,708 bytes) is deliberately excluded. The readme describes 6,048 modelled species rasters and 5,675 polygon estimates; these counts are not a disjoint species universe. The published phylogenetically filtered analysis used 3,370 species; the pre-phylogeny matrix is distinct.
- Source scripts construct a long positive siteid × species matrix from raster and polygon predictions; a zero cannot be interpreted as demonstrated native absence. The exact taxonomic and spatial coverage remains to be measured, not inferred from the published 3,370-species count.

## Actual coverage workflow

[Run 48491466319](https://github.com/zuizui0223/island/actions/runs/48491466319), code commit 2810dc20cce99929c9f21c72dce91d2e8d24fb86, downloads only the two bounded checksum-pinned public archives, reads their documented matrix/grid, and reports Bombus labels, positive cells and spatial grain. At the last readback the dependency installation had succeeded and the audit step was running. No verified numeric coverage result yet. This run cannot itself classify native range, present island occupancy, or historical disruption. No new biological fit or protected-input access.

## Next decision

The existing source-positive island inventory has 7,154 islands, 824 detected, 23 adequately nondetected, 5,983 insufficient effort and 324 unresolved. The major bottleneck is the island-side qualified nondetection denominator, not only the mainland predictor. Do not treat a new range model's zero as a negative survey to solve the overlap problem. Require independent native-range documentation and source-pool assignments; retain explicit introduced/uncertain states and the fixed within-context support gates before opening plant outcomes. Article A, its review bundle, and its scientific selector unchanged. See PROTOCOL.md.
