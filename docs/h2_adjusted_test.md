# The H2 adjusted test (frozen in pre-registration v2 section 9)

**Date:** 2026-12-03  
**Script:** `scripts/run_h2_adjusted_test.py`  
**Frozen:** `docs/pre_registration_v2.md` section 9 (the commit that freezes the test precedes the commit that carries this result)  
**Family:** exploratory (amendment 4). The pre-registered endpoint, the 24 arms, the released tables and `release/*.zip` are untouched.

## The registered test

- the observation: the per-network median margin over the four catalogues;
- the model: margin ~ 1 + log10(n_nodes) + coverage + class, by ordinary least squares;
- the statistic: the partial F for the class term (2 df);
- the null: the class labels permuted among the 11 networks with the class sizes kept, 10,000 permutations, seed 20261203;
- the p-value: (1 + #{F_perm >= F_obs}) / (1 + 10,000).

## The result

- the extended panel (11 networks): **F = 4.129**, the permutation p = **0.0870** (10,000 permutations).
- **the decision: H2 not supported: no class effect is detectable on this panel.**
- the class coefficients (protein as the reference, the same model): RNA -0.0632, curated-literature -0.0582. In the raw medians the protein class sits about six percentage points above the other two (0.128 vs 0.072 and 0.064), but that difference does not survive the permutation test: it is what p = 0.087 means on eleven networks.
- the exploratory robustness run on the released six-network panel: F = 5.284, the permutation p = 0.2191 (one residual degree of freedom: it is a robustness note, not a test).

## The eleven networks

| network | class | n_nodes | coverage | the median margin | the residual |
|---|---|---|---|---|---|
| biogrid_curated | curated-literature | 15,218 | 0.890 | +0.0446 | -0.0135 |
| funmap | curated-literature | 10,189 | 0.673 | +0.0817 | +0.0134 |
| intact | curated-literature | 17,918 | 0.982 | +0.0718 | +0.0179 |
| reactome | curated-literature | 3,953 | 0.552 | +0.0712 | -0.0178 |
| rna_coexp | rna | 9,152 | 0.595 | +0.0644 | -0.0018 |
| rna_coexp_d150k | rna | 8,091 | 0.538 | +0.0778 | +0.0085 |
| rna_coexp_d250k | rna | 10,103 | 0.646 | +0.0570 | -0.0067 |
| string_full400 | protein | 19,486 | 0.995 | +0.0745 | -0.0357 |
| string_full700 | protein | 15,882 | 0.973 | +0.1167 | +0.0021 |
| string_full900 | protein | 11,693 | 0.899 | +0.1425 | +0.0209 |
| string_phys700 | protein | 9,830 | 0.846 | +0.1386 | +0.0128 |

## Reading

The class term is the last thing that could have explained the provenance question, and it is now tested once, with the assignment, the statistic, the null and the decision rule frozen in advance.

## Caveats

1. The size effect and the coverage effect are strongly correlated, so the model cannot separate them; the test only says whether a class term survives both.
2. Eleven networks is a small panel: a non-significant result is "no class effect is detectable here", not "the class effect is zero".
3. The panel is not a random sample of networks; the p-value is a permutation p-value for this panel.
4. Exploratory family (amendment 4): the pre-registered endpoint is untouched.
