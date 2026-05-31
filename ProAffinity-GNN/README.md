# ProAffinity-GNN

## Updated Inference Implementation

The inference script in this working copy has been rewritten as a command-line
entry point with robust PDBQT residue parsing, contiguous residue indexing, GPU
selection when CUDA is available, and a checkpoint path resolved relative to the
script location. It also supports dumping learned graph embeddings:

```console
cd ProAffinity-GNN_inference
python ProAffinity-GNN_inference.py \
  -f 1ak4_processed.pdbqt \
  -c A,D \
  --dump_emb \
  --emb_out ../data/A6/out/embeddings/example.pt
```

Use `-c GROUP1,GROUP2` with exactly two chain groups. For example, the A6 TCR
experiments use `DE,AC`.

## New Implementation: A6 RMSF Binding-Affinity Pipeline

The `scripts/` folder adds an A6 proof-of-concept pipeline that combines
ProAffinity-GNN predictions and embeddings with RMSF-derived binding features:

1. `make_a6_examples_from_atlas.py`: filters ATLAS rows to A6 and creates the
   base example table.
2. `make_a6_row_spec.py` or `infer_chains_and_write_specs.py`: maps rows to
   PDBQT files and ProAffinity chain groups.
3. `01_dump_embeddings_batch.py`: runs the updated inference script and writes
   `.pt` payloads containing pKa predictions plus `z_concat` and `z_fc1`
   graph embeddings.
4. `02_make_features_rmsf_bind.py`: builds `data/A6/out/features_rmsf_bind.csv`
   with pKd labels and alpha/beta RMSF binding-window summaries.
5. `03_train_mlp_ablation.py`: trains grouped 5-fold MLP ablations for
   `full`, `no_rmsf`, `shuffled_rmsf`, and `random_rmsf` settings.

The current run artifacts are stored under `data/A6/out/` and
`model/a6_poc_rmsf/`, including `results.csv` and the per-fold best checkpoints.

## Data Access
Please download the data list from the Support Information in this link
https://pubs.acs.org/doi/10.1021/acs.jcim.4c01850

## Data Preparation

### 1. Prepare PDBQT File
- Save under `data/pdbqt/`.
- If you have a PDB file, install ADFR and use the command:
  `prepare_receptor -r ****.pdb -A hydrogens -o your_pdbqt_file.pdbqt`


### 2. Prepare FASTA File
- Save under `data/FASTA/mixed`. Also, place the FASTA file in the `2mole` or `3mole` directory according to the molecule number the pdb contains.

### 3. Prepare PPI Data Index Files
- One file contains the pairwise division for pdb, and another contains the binding affinity value (pKa).

## Graph Construction

### 1. Run `pdb2graph.py` and `pdb2graph_individual.py`
- The intermediate files generated will be saved in `/data/graph_construct/inter_graph` and `/data/graph_construct/individual_graph` respectively.

### 2. Run `graph_construct.py` and `graph_construct_indi.py`
- The graph data will be saved in `/data/graph/inter/graph` and `/data/graph/individual_graph` respectively.

## Train and Test

- Run `ProAffinity_GNN.py` to train. To retrain this work, please prepare the full training dataset.
- Run `test.py` to test.
- Please prepare the data needed to be trained or tested. The example data files are under the `data` folder.
- The model trained in this work in provided in the `model` folder.

## Inference

- To easily use ProAffinity-GNN to test on any protein-protein complex, we provide the inference code, see `/ProAffinity-GNN_inference`.
- It's an easy-to-use version without the requirement of FASTA sequence information, so the accuracy would be slightly affected.
- Run `python ProAffinity-GNN_inference.py -f [your pdbqt input file] -c [interaction chains, e.g., AB,C]`
- Example: Run `cd ./ProAffinity-GNN_inference`, and Run `python ProAffinity-GNN_inference.py -f 1ak4_processed.pdbqt -c A,D`
- Input file would be PDBQT format, please prepare it from pdb file.

## Prerequisites

- Python=3.8
- PyTorch=2.2
- PyTorch-Geometric=2.30
- Transformers=4.38 (Install using pip)
- Scikit-Learn=1.3.2
