# EFIRM_fragment_decomposition
FLED_EFIRM_fragment_decomposition
# EFIRM NSCLC/KRAS MATLAB Analysis Scripts

This repository contains MATLAB scripts for EFIRM-based fragment decomposition and ROC analysis.
All scripts are written to load input files from the **current working directory**.

## Files
### MATLAB scripts
- `NSCLC_final_En.m` — NSCLC fragment decomposition (Short/Medium/Long) and outputs plots/CSVs
- `NSCLC_ROC_final_En.m` — ROC analysis for NSCLC
- `KRAS_data_emb_final_En.m` — KRAS analysis pipeline

### Input data (place in the same folder as the scripts)
- `20250917 All NSCLC Clinical .csv`
- `20250829 Plasma GIT-NEG.xlsx`
- `20250829 Saliva GIT-NEG.xlsx`

## Requirements
- MATLAB R2021a or later (recommended)
- Optimization Toolbox (required if `fmincon` is used)

## How to run
1. Download this repository as a ZIP (Code → Download ZIP), and unzip it.
2. Open MATLAB and set the **Current Folder** to the unzipped repository folder.
3. Run the scripts from the MATLAB Command Window:

```matlab
NSCLC_final_En
NSCLC_ROC_final_En
KRAS_data_emb_final_En

```

## Note on sample IDs (NSCLC data)

The NSCLC samples were received as two separate batches, each labeled by its provider. Both batches use the prefix "UCLA" followed by a number: one with a space (e.g., `UCLA 074`) and one without (e.g., `UCLA074`). The numbering of the two batches is independent.

Six numbers happen to occur in both batches. **These are different samples, not replicates or duplicate entries:**

| With space | Without space |
|---|---|
| `UCLA 074` | `UCLA074` |
| `UCLA 079` | `UCLA079` |
| `UCLA 082` | `UCLA082` |
| `UCLA 085` | `UCLA085` |
| `UCLA 101` | `UCLA101` |
| `UCLA 137` | `UCLA137` |

Please keep the IDs exactly as provided. Do not remove spaces, and do not merge or average these pairs.

The original IDs are retained in all data files. The scripts treat each pair as separate samples, so the analysis is unaffected. This note is a clarification only; no data or code were changed.
