# Trichoderma Temperature Reproduction

**Interactive website:** https://cjh129.github.io/trichoderma-temperature-reproduction/

Reproducible reanalysis of the public experiment reported in:

> Di Lelio I, Coppola M, Comite E, et al. *Temperature Differentially Influences the Capacity of Trichoderma Species to Induce Plant Defense Responses in Tomato Against Insect Pests.* Frontiers in Plant Science. 2021;12:678830.  
> DOI: https://doi.org/10.3389/fpls.2021.678830

The analysis and workflow follow the reproducibility requirements in
[`cjh129/data-analysis-skill`](https://github.com/cjh129/data-analysis-skill).

## Key finding

The reanalysis supports the paper's central biological conclusion: the relative performance of the two *Trichoderma* strains depends on temperature. *Trichoderma atroviride* P1 performed better at 20°C, while *T. afroharzianum* T22 performed better at 25°C.

This repository also documents where published statistics are not exactly recoverable from the public raw workbook. Of 36 checkable statistics, 20 match within 1% relative error and 16 differ, mainly in the log-rank survival tests. See the full report for the item-by-item comparison and quality notes.

## Contents

- [Full Chinese reproduction report](README_reproduction.md)
- [Interactive website source](index.html)
- [Analysis code](analysis.py)
- [Automated tests](test_reproduction.py)
- [Published versus reproduced values](outputs/published_vs_reproduced.csv)
- [Raw Zenodo workbook](raw%20data%20Di%20Lelio%20et%20al%202021.xls)
- [Supplementary materials](supplementary/)
- [Generated tables and figures](outputs/)
- [Source and license notes](SOURCE_AND_LICENSE.md)

## Reproduce

```powershell
python -m pip install -r requirements.txt
python analysis.py
python -m pytest -q
```

The current automated test result is `6 passed`.

## Data citation

Di Lelio I, Coppola M, Comite E, et al. (2021). *DATASET: Temperature Differentially Influences the Capacity of Trichoderma Species to Induce Plant Defense Responses in Tomato Against Insect Pests.* Zenodo.

DOI: https://doi.org/10.5281/zenodo.7875721
