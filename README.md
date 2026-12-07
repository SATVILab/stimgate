# stimgate

`stimgate` (StimGate) is an R package implementing an automated, batch-effect-robust cytokine-gating algorithm that identifies rare antigen-responsive cytokine-positive cells by comparing stimulated samples against matched unstimulated controls and adaptively lowering thresholds for multi-cytokine-expressing cells.

## Role in the compendium

Used by [`DataTidyACSCyTOFCytokinesTCells@flowsom`](https://github.com/SATVILab/DataTidyACSCyTOFCytokinesTCells/tree/flowsom) (superseding [`SATVILab/outliergatev1`](https://github.com/SATVILab/outliergatev1)) as part of the [`CompACSCyTOFTCells`](https://github.com/SATVILab/CompACSCyTOFTCells) research compendium.

## Installation

```r
# install.packages("remotes")
remotes::install_github("SATVILab/stimgate")
```

Within the compendium, this package is installed automatically via `renv::restore()` (or pre-installed in the shared container).
