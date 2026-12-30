# Umethod 0.9.2 (2026-12-30)

* `FindUniqueMarkers()` has a second optional test, `test = "PairMax"`: one-sided two-sample proportion tests of the target cluster against every other cluster. The p-value is the largest of them. The z-score test stays the default.
* New function `MakeVisiumPanels()`, which draws one map for each signature on a Visium HD section.
* `varfeatures` in `FindUniqueMarkers()` can be in any order. Before, the results could stand next to the wrong gene names, so please run it again if you used `varfeatures`.
* `UmethodSignatureMap()` works without `library(Seurat)`.

The results of the default settings did not change.

# Umethod 1.0.0-beta (2025-02-17)

* First version.
