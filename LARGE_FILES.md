# Large Files (>20 MB)

The following files exceed 20 MB and are explicitly ignored in `.gitignore`.

| Filepath | Size | Shape | Content Summary |
| --- | --- | --- | --- |
| `Dataset_Sparsim/simulation_results.rds` | 2.2 GB | N/A | Serialized R object containing SPARSim simulation results. |
| `Dataset_TCGA/data/RNA.tsv` | 1.1 GB | 19,037 × 8,712 | TCGA RNA expression matrix (rows = genes/features, columns = samples). |
| `Dataset_TCGA/data/miRNA.tsv` | 70.5 MB | 1,881 × 8,664 | TCGA miRNA expression matrix (rows = miRNAs, columns = samples). |
| `FlowSets_examples/GTEx_proteome.ipynb` | 20.1 MB | N/A | Notebook output for GTEx proteome analysis. |
| `FlowSets_examples/Reschke_longflowset_example.ipynb` | 42.5 MB | N/A | Notebook output for long FlowSets example. |
| `FlowSets_examples/multicat_flowsets/Multidifferential_reschke_distances.ipynb` | 81.7 MB | N/A | Notebook output for multicategory FlowSets distances. |
| `FlowSets_examples/multicat_flowsets/input/outputdataset.rds` | 248.2 MB | N/A | Serialized R object for multicategory inputs. |
| `FlowSets_examples/multicat_flowsets/input_foldchanges/outputdataset.rds` | 2.1 GB | N/A | Serialized R object with fold-change inputs for multicategory runs. |
| `FlowSets_examples/data/TRNSCRPT_HEART_DA.csv` | 34.5 MB | 115,560 × 1 | Transcript heart dataset (single-column CSV). |
| `Fuzzy_DEmethod/input/outputdataset.rds` | 248.2 MB | N/A | Serialized R object for Fuzzy_DEmethod input/output dataset. |
| `Fuzzy_DEmethod/input_foldchanges/outputdataset.rds` | 2.1 GB | N/A | Serialized R object with fold-change dataset for Fuzzy_DEmethod. |
| `Fuzzy_evaluation/data/input/outputdataset.rds` | 248.2 MB | N/A | Serialized R object for evaluation inputs. |
| `Fuzzy_evaluation/data/input_foldchanges/outputdataset.rds` | 2.1 GB | N/A | Serialized R object with fold-change evaluation inputs. |
| `Fuzzy_evaluation/data/yeastract2019-flat-file.tsv` | 36.2 MB | 315,496 × 10 | Yeastract 2019 flat file of regulatory interactions. |

Notes:
- Shapes are reported as `rows × columns` for tab-delimited files.
- Binary R files (`.RData`, `.rds`) are not loaded for shape inspection.
