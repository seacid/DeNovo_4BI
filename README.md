# De novo design of 4-bromoindole-binding proteins

We designed proteins to bind 4-bromoindole (4BI) and screened them for selectivity over L-tryptophan (Trp). We selected five initial constructs, SeqA through SeqE. Two rounds of site-saturation mutagenesis (SSM) and combinatorial screening yielded **Mut1** from **SeqB** and then **SPE6** from **Mut1**.

<p align="center">
  <img src="figures/protein.png" width="280" alt="Predicted SPE6 fold with 4-bromoindole and surrounding pocket side chains shown as sticks">
</p>
<p align="center"><em>SPE6 with 4-bromoindole in the binding pocket.</em></p>

[Sequences & structures](#sequences-and-structures) · [Design](#design-and-screening) · [Setup](#software-and-setup) · [Commands](#design-commands) · [SSM](#mutation-screening) · [Heatmaps](#ssm-heatmaps) · [Scores](#score-definitions)

## Sequences and structures

Open the [**six protein sequences (FASTA)**](sequences.fasta) or select an individual Chai-1 co-fold below. The FASTA headers are the construct identifiers. Each record begins at residue 1 of the designed protein core. Expression tags, linkers and protease recognition sequences lie outside this numbering scheme.

| Construct | Residues | Design parent | Changes from parent | 4BI co-fold |
|---|---:|---|---|---|
| SeqA | 120 | `L_120_Seq_6192` | A77C | — |
| SeqB | 120 | `L_120_Seq_6150` | A36C, C50A | [SeqB PDB](structures/SeqB_4BI.pdb) |
| SeqC | 110 | `L_110_Seq_4235` | A8C, C49A | — |
| SeqD | 110 | `L_110_Seq_4674` | A24C | — |
| SeqE | 110 | `L_110_Seq_4674` | A99C | — |
| SPE6 | 120 | SeqB | L27I, N83D, A84P, H102F, A120V | [SPE6 PDB](structures/SPE6_4BI.pdb) |

Four Rosetta sequence designs gave rise to the five initial constructs. SeqD and SeqE share a parent sequence but differ in the position of their cysteine residue. The SeqB coordinates come from the top-ranked Chai-1 model (rank 0). The SPE6 coordinates come from the Chai-1 model used for the manuscript. Both PDB files contain the predicted protein coordinates in chain A and one 4BI molecule in chain B, residue `LIG 1`. Each ligand has eight carbon atoms, one nitrogen atom and one bromine atom. The PDB files retain the prediction confidence values and specify ligand connectivity with `CONECT` records.

### Inspect SPE6 in PyMOL

Run these commands from the repository root in PyMOL. The selection includes every protein residue with at least one heavy atom within 5 Å of a ligand heavy atom.

```pymol
load structures/SPE6_4BI.pdb, SPE6
hide everything, SPE6
show cartoon, SPE6 and chain A
select ligand_4bi, SPE6 and chain B and resn LIG
select pocket, byres ((SPE6 and chain A and not hydro) within 5 of (ligand_4bi and not hydro))
show sticks, ligand_4bi or (pocket and sidechain)
color teal, SPE6 and chain A and elem C
color orange, ligand_4bi and elem C
color marine, SPE6 and elem N
color red, SPE6 and elem O
color brown, ligand_4bi and elem Br
zoom ligand_4bi, 9
```

## Design and screening

![RFdiffusion3, LigandMPNN, ESMFold, Smina, Rosetta and structural assessment of 4BI binders](figures/design_workflow.png)

### How the candidate set changed

| Stage | Study count | Selection or calculation |
|---|---:|---|
| RFdiffusion3 (RFD3) | 180 backbones | Twenty models at each of nine lengths from 80 to 160 residues in steps of 10 |
| LigandMPNN | 11,520 sequences | Two batches of 32 designs per backbone, ligand atom context enabled, sampling temperature 0.15 |
| ESMFold | 11,132 score records | Mean pLDDT on a 0–100 scale |
| Confidence and pocket filters | 3,125 structures | Mean pLDDT ≥ 70 and a pocket volume of 120–400 Å³ |
| Initial Smina docking | 500 structures | Descending Fpocket druggability score |
| Rosetta remodeling and Boltz-2 | 165 designs | Initial Smina score below −5.0 kcal/mol |
| Combined assessment | 58 designs | Simultaneous docking, pose and Rosetta score criteria |
| AlphaFold 3 (AF3) | 30 parents | Descending weighted score |
| Construct selection | 5 sequences | SeqA–SeqE, mapped to their parent designs above |

The LigandMPNN table assigns a zero-based index to each sequence. The ESMFold coordinate archive contains a PDB for every index from 0 through 11,519. The score table from the resumed run covers indices 388 through 11,519. We applied the confidence filter to these 11,132 records.

### Pocket selection and parent ranking

**Pocket selection.** Fpocket identifies cavities in the ESMFold structures. For each structure, the first pass records the highest druggability among cavities in the volume window. A second pass centers the docking box on the mean coordinates of the atoms in the highest-scoring pocket. Smina searches a cubic box with an edge length of 18 Å and an exhaustiveness setting of 16. A second docking step places the Rosetta ligand template using a 15 Å box and an exhaustiveness setting of 8.

**Local remodeling.** Rosetta selects residues within 8 Å of the ligand for packing. The active-site script adds distance restraints when the starting geometry places the bromine near oxygen, the indole nitrogen near an acidic side chain, or a ligand ring carbon near an aromatic side chain. The study recorded one or more restraints for 105 designs and zero for 60. `Rosetta_Energy_Drop` is the final total score minus the starting total score for that run.

**Complex assessment.** Boltz-2 predicts the structure of each optimized protein in complex with 4BI. Model 0 supplies the ligand coordinates for rigid and flexible Smina docking and GNINA rescoring. The Smina box is 40 Å wide, the flexible side-chain radius is 5 Å, and the GNINA box is 22 Å wide. Separate columns report the two local redocking scores obtained with 15 Å boxes.

**Selection for AF3.** [The ranking script](code/design/09_rank.py) calculates the Rosetta median over the 165 parents before filtering. Of those parents, 164 have complete rigid, flexible and GNINA docking scores. The following conditions together retained 58 parents.

| Field | Criterion |
|---|---|
| `Smina_Rigid_Score`, `Smina_Flex_Score`, `GNINA_Vina_Score` | Each below −0.5 |
| `CNN_Pose_Score` | Above 0.7 |
| `Rosetta_Energy_Drop` | At or below the cohort median, −759.9464717 Rosetta energy units (REU) in the study |

Flexible docking contributes 50% of the weighted score. The 30 highest-scoring designs advance to AF3.

```text
AF3_Weighted_Score = 0.20 × CNN_Pose_Score
                   + 0.30 × abs(Smina_Rigid_Score) / 10
                   + 0.50 × abs(Smina_Flex_Score) / 10
```

**Parent ranking and construct identity.** The AF3 jobs contain one protein chain. The script stores the diagonal element of the monomer score matrix, `chain_pair_iptm[0][0]`, in `AF3_chain_score`. The original table labels this value `AF3_iPTM`. Smina then docks 4BI to the predicted protein. [The final script](code/design/11_final.py) orders parents by descending chain score, ascending AF3 flexible docking score, descending CNN pose score and ascending rigid docking score from the initial validation step. The script reports the five highest-ranked parents and the five named constructs in separate files. It verifies the SHA-256 checksum of each archived parent sequence before applying the substitutions listed in the sequence table.

## Software and setup

Use Python 3.10 or later. Run commands from the repository root in a shell that supports Bash syntax. The numbered scripts in [code/design](code/design) exchange files through one working directory. The [SSM scripts](code/ssm/scripts) use the shared [Rosetta functions](code/ssm/rosetta_pipeline) and accept explicit input and output paths.

| Task | Software and inputs |
|---|---|
| Backbones and sequences | RDKit, Foundry with RFD3 and its checkpoint, LigandMPNN and `ligandmpnn_v_32_010_25.pt`, Biopython, pandas, tqdm |
| Folding | CUDA-capable PyTorch, Transformers with `EsmForProteinFolding`, Accelerate, `facebook/esmfold_v1` |
| Pocket screening and docking | Fpocket, Open Babel, RDKit, Meeko, Gemmi, Smina, GNINA, NumPy, SciPy |
| Rosetta | PyRosetta, Rosetta's `molfile_to_params.py` for stage 05 |
| Structural predictions | Boltz-2, PyYAML, AF3 monomer results and Chai-1 protein–ligand predictions |
| Mutation tables and figures | Python standard library for ranking, NumPy and Matplotlib for plots, PyRosetta for energy calculations, Smina for redocking |

Install each prediction engine and its model weights in the appropriate environment. Keep the same working directory when switching environments. The example paths under `inputs/` refer to separately supplied predictions or study tables. The scripts create the result tables and intermediate models under `runs/`. The following example assumes that the tools are installed under `$HOME/tools`. Change those paths to match the local installations. Use a working path without spaces for PyRosetta.

```bash
export DENO_WORK_DIR="$PWD/runs/design"
export RFD3_REPO="$HOME/tools/foundry"
export RFD3_CHECKPOINT="$HOME/tools/checkpoints/rfd3_latest.ckpt"
export LIGANDMPNN_REPO="$HOME/tools/LigandMPNN"
export LIGANDMPNN_PARAMS="$LIGANDMPNN_REPO/model_params"
export MOLFILE_TO_PARAMS="$HOME/tools/rosetta/main/source/scripts/python/public/molfile_to_params.py"
export FPOCKET_BIN=fpocket OBABEL_BIN=obabel SMINA_BIN=smina GNINA_BIN=gnina
mkdir -p "$DENO_WORK_DIR"
```

[settings.py](code/design/settings.py) defines the default file layout, length grid, model counts, pLDDT cutoff, pocket volume window and Smina parameters. Set the corresponding `DENO_*` variables before starting a stage. Give each independent run its own directory so that cached models and sequence indices stay together.

## Design commands

### 1. Generate and screen the designs

```bash
python code/design/01_backbones.py
python code/design/02_sequences.py
python code/design/03_esmfold.py
python code/design/04_pockets.py
```

| Script | Main files under `DENO_WORK_DIR` |
|---|---|
| [01_backbones.py](code/design/01_backbones.py) | `4-bromoindole_seed.pdb`, `combined_scan_spec.json`, `combined_config.yaml`, `rfd3_designs/` |
| [02_sequences.py](code/design/02_sequences.py) | `ligand_ready_pdbs/`, `mpnn_results_full/`, `4_bromoindole_mpnn_results.csv` |
| [03_esmfold.py](code/design/03_esmfold.py) | `esmfold_top_pdbs/`, `esmfold_survivors.csv`, `esmfold_plddt70_filtered.csv` |
| [04_pockets.py](code/design/04_pockets.py) | `fpocket_elites.csv`, `smina_docking_results.csv`, `rosetta_final_queue.csv`, `rosetta_candidates/` |

The release uses the 4BI SMILES `Brc1cccc2c1cc[nH]2` for the RFD3 seed, docking and Boltz-2. The original RFD3 notebook encoded the 7-bromo isomer in its seed cell and wrote `B` in the element field for bromine. The released seed writer uses `BR`. The counts above describe the archived screen.

### 2. Remodel and assess complexes

```bash
python code/design/05_complexes.py
python code/design/06_rosetta.py
python code/design/07_boltz.py
```

[Stage 05](code/design/05_complexes.py) writes the ligand parameters and assembled complexes under `ligand/` and `complex_candidates/`. [Stage 06](code/design/06_rosetta.py) writes optimized PDBs and `rosetta_results/mac_rosetta_results.csv`. [Stage 07](code/design/07_boltz.py) reads those PDBs and writes one YAML input per sequence plus `boltz_input_manifest.csv`.

The next command sends protein sequences to the Boltz multiple sequence alignment service and runs the predictions. Stage 08 reads the model-0 CIF and its confidence JSON from `Boltz_Predictions_4BI/`.

```bash
python code/design/07_boltz.py --use-msa-server
python code/design/08_validation.py
python code/design/09_rank.py
```

[Stage 08](code/design/08_validation.py) joins the docking queue, Rosetta scores and Boltz manifest by `Seq_ID` and writes `AAA_FINAL_MASTER_ALL_SCORES_MERGED.csv`. The identifier `L_120_Seq_6150` denotes a 120-residue design with original sequence index 6150. Stage 09 writes `Top_30_for_AlphaFold3_Weighted.csv` and `af3_requests.json`.

### 3. Import AF3 predictions and rank the parents

Submit the protein-only requests in `af3_requests.json` to AlphaFold Server. Extract each prediction under `$DENO_WORK_DIR/af3_results/`. Keep the common job prefix and the original `_model_0.cif`, `_summary_confidences_0.json` and `_full_data_0.json` suffixes.

```bash
python code/design/10_af3.py --model-index 0
python code/design/11_final.py
```

[Stage 10](code/design/10_af3.py) uses one model index for coordinates, summary confidence and atom-level pLDDT. The archived analysis selected the three files independently. The option `--archive-indices` restores the recorded file choices for the 30 original jobs. Docking uses the initial `Center_XYZ` values in the AF3 coordinate frame, with an 18 Å rigid box and a 20 Å flexible box. Stage 11 writes `af3_ranked.csv` and `ranked_top_five.csv`.

With the two original study score tables available locally, the following commands reproduce the ranking and write the construct mapping to `final_five.csv`.

```bash
python code/design/09_rank.py --master inputs/AAA_FINAL_MASTER_ALL_SCORES_MERGED.csv
python code/design/11_final.py --scores inputs/AF3_FINAL_CONSOLIDATED_SCORES.csv --published-panel
```

## Mutation screening

<p align="center">
  <img src="figures/ssm_workflow.png" width="326" alt="SeqB single substitutions, three-site enumeration, paired Mut1 scans, specificity screening and SPE6 selection">
</p>

The [mutation pipeline](code/ssm) starts directly from the deposited SeqB–4BI complex. The design stages above and the SSM workflow have independent entry points. Both rounds use one-based protein core numbering.

| Step | Protein and ligand | Sites | Study output |
|---|---|---|---|
| First single-site scan | SeqB with 4BI | 119 non-cysteine sites | 2,142 substitutions |
| First combination screen | SeqB with 4BI | L27, A120, A84 | 6,859 combinations |
| First co-fold assessment | Mut series with 4BI | Three first-round sites | Mut1 selected as the next parent |
| Paired single-site scans | Mut1 with 4BI and Mut1 with Trp | 119 sites per complex | 2,142 paired substitutions |
| Paired combination screens | Mut1 with 4BI and Mut1 with Trp | N83, H102, L60 | 6,859 pairs and 51 passing both total-score thresholds |
| Final co-fold assessment | SPE series with each ligand | Three second-round sites | SPE6 selected for characterization |

### Reading the mutation labels

On the command line, `27A` means residue 27 of chain A. In a scan table, `L27A` identifies leucine at that site. In a combination key, `L27AI` means leucine at position 27 of chain A changes to isoleucine. The conventional sequence notation for this substitution is **L27I**.

The single-site alphabet contains 19 amino acids after excluding cysteine. Each position has 18 alternatives after removing its parent residue. SeqB contains one cysteine at position 36, which stays fixed. This gives **119 × 18 = 2,142** single substitutions. A combinatorial scan retains the parent identity as an option at each of the three positions, giving **19³ = 6,859** combinations.

### Round 1 · SeqB to Mut1

The following commands use [SeqB_4BI.pdb](structures/SeqB_4BI.pdb) and the archived parameter template. The [score definitions](#score-definitions) describe the parameter sets and the energy calculation. Set `S` and `R` once for the commands throughout this section.

```bash
S=code/ssm/scripts
R=runs/ssm
mkdir -p "$R"

python "$S/run_ssm.py" --pdb structures/SeqB_4BI.pdb \
  --complex-name SeqB-4BI --archive-params --out "$R/seqb.csv"

python "$S/select_sites_from_ssm.py" --ssm-csv "$R/seqb.csv" \
  --top 20 --out "$R/seqb_sites.csv"
```

[Site summarization](code/ssm/scripts/select_sites_from_ssm.py) reports the best substitution, the minimum, median and mean score changes, and the number of alternatives at each site. When sites were ranked by their lowest `ddG_Binding` value, L27, A120 and A84 ranked first, second and third, respectively. The following heatmap highlights 21 positions. A position appears in this panel if the shortest distance between a residue heavy atom and a ligand heavy atom is at most 5 Å in either the SeqB–4BI model or the Mut1–Trp model.

<p align="center">
  <img src="figures/ssm_SeqB_pocket.png" width="390" alt="SeqB 4BI binding score changes at 21 positions in the shared pocket panel">
</p>

The [three-site scan](code/ssm/scripts/run_combinatorial.py) uses the site order in the original combination keys. The [ranking script](code/ssm/scripts/rank_variants.py) sorts the combinations by increasing `Joint_Fitness = ddG_Total + 5 × ddG_Binding`. In the scatter plot, color encodes `ddG_Total + 4 × ddG_Binding`. The circles mark the ten best combinations by joint fitness.

```bash
python "$S/run_combinatorial.py" --pdb structures/SeqB_4BI.pdb \
  --complex-name SeqB-4BI --sites 27A,120A,84A \
  --archive-params --out "$R/seqb_combo.csv"
python "$S/rank_variants.py" --mode seqb --four-bi "$R/seqb_combo.csv" \
  --out "$R/seqb_ranked.csv"
python "$S/plot_combinations.py" --four-bi "$R/seqb_combo.csv" \
  --out "$R/seqb_landscape.png"
```

The first-round Chai-1 assessment uses a separate protein–4BI prediction for each selected sequence. Place these models in `inputs/round1/` using names such as `Mut_1_L27I_A84P_A120V.pdb`. The following command compares the models with SeqB using local relaxation at the three selected sites.

```bash
python "$S/score_pdbs.py" --wt-pdb structures/SeqB_4BI.pdb \
  --pdb-glob 'inputs/round1/Mut_*.pdb' --sites 27A,120A,84A \
  --archive-params --out "$R/round1_cofolds.csv"
```

**Mut1 carries L27I, A84P and A120V relative to SeqB.** The Mut numbers identify the variants evaluated by co-folding. The same combination appears as `L27AI+A120AV+A84AP` in the first-round scan.

### Round 2 · Mut1 to SPE6

Use two independent Chai-1 predictions of Mut1, one with 4BI and one with Trp. Supply the PDBs as `inputs/Mut1_4BI.pdb` and `inputs/Mut1_Trp.pdb`. Each contains the same 120-residue protein and a single ligand. The scripts represent 4BI as `LIG` and free tryptophan as `TRX`.

```bash
python "$S/run_ssm.py" --pdb inputs/Mut1_4BI.pdb \
  --complex-name Mut_1 --archive-params --out "$R/mut1_4bi.csv"
python "$S/run_ssm.py" --pdb inputs/Mut1_Trp.pdb \
  --complex-name Mut_1_Trp --ligand-name TRX --ligand-aliases TRX,TRP,UNL,LIG \
  --archive-params --out "$R/mut1_trp.csv"
python "$S/rank_variants.py" --mode single --four-bi "$R/mut1_4bi.csv" \
  --trp "$R/mut1_trp.csv" --out "$R/paired_sites.csv"
```

The single-site comparison matches `Position` and `Mut_AA` across the two tables. A substitution passes when both total-score changes are ≤ 5 REU, its 4BI binding-score change is ≤ 0.5 REU and its Trp binding-score change is > 0.5 REU. The **specificity gap** is the change in the Trp score minus the change in the 4BI score. A larger gap favors 4BI in this comparison.

Eight substitutions passed at six positions. The file `paired_sites.sites.csv` gives the best qualifying substitution at each position. N83, H102, V120 and L60 led the site ranking. The second round retained V120 from Mut1 and varied N83, H102 and L60.

```bash
python "$S/run_combinatorial.py" --pdb inputs/Mut1_4BI.pdb \
  --complex-name Mut_1_4BI --sites 83A,102A,60A \
  --archive-params --out "$R/mut1_combo_4bi.csv"
python "$S/run_combinatorial.py" --pdb inputs/Mut1_Trp.pdb \
  --complex-name Mut_1_Trp --sites 83A,102A,60A \
  --ligand-name TRX --ligand-aliases TRX,TRP,UNL,LIG \
  --archive-params --out "$R/mut1_combo_trp.csv"
python "$S/rank_variants.py" --mode combo --four-bi "$R/mut1_combo_4bi.csv" \
  --trp "$R/mut1_combo_trp.csv" --out "$R/specificity.csv"
python "$S/plot_combinations.py" --four-bi "$R/mut1_combo_4bi.csv" \
  --trp "$R/mut1_combo_trp.csv" --out "$R/specificity_landscape.png"
```

The combinatorial comparison pairs rows by the complete `Combination` key, applies the two total-score thresholds and sorts by decreasing specificity gap. The plot uses the full paired scans and highlights the ten leading combinations. The sixth entry, `N83AD+H102AF+L60AL`, retains L60. The two changes from Mut1 are **N83D and H102F**.

### Chai-1 assessment and redocking

For each SPE candidate, predict two complexes by co-folding, one with 4BI and one with Trp. Export the structures to PDB with the ligand in `HETATM` records and atom names matching its parameter file. Place the pairs in `inputs/paired/` using names such as `SPE6-4BI.pdb` and `SPE6-Trp.pdb`. The [paired scorer](code/ssm/scripts/score_chai.py) groups files by SPE number, verifies the two protein sequences and uses the matching Mut1 reference for each ligand.

```bash
python "$S/score_chai.py" --wt-4bi inputs/Mut1_4BI.pdb \
  --wt-trp inputs/Mut1_Trp.pdb --models inputs/paired \
  --archive-params --out "$R/spe_cofolds.csv"
python "$S/redock.py" --pdb-glob 'inputs/paired/SPE*.pdb' \
  --smina smina --out "$R/spe_redocking.csv"
```

[Smina redocking](code/ssm/scripts/redock.py) uses the predicted ligand to define an automatic box with 4 Å of padding. Both searches use an exhaustiveness setting of 8. The flexible run selects residues within 3 Å of the ligand.

[Plot the validation scores](code/ssm/scripts/plot_validation.py) as paired bars for 4BI and Trp. The plotting script orders variants by SPE number and marks missing scores as `NA`.

```bash
python "$S/plot_validation.py" --scores "$R/spe_cofolds.csv" \
  --metric ddG_Binding --out "$R/spe_binding.png"
python "$S/plot_validation.py" --scores "$R/spe_redocking.csv" \
  --metric Smina_Flex_dG --out "$R/spe_flex.png"
```

## SSM heatmaps

Columns follow core residue numbering. Rows represent the substituted amino acid. Each letter marks the parent residue for that column. Teal indicates a lower score, gray indicates a change near zero and red indicates a higher score. The binding panels span −5 to +5 REU and the total-score panels span −50 to +50 REU. Values beyond these limits use the end colors. The CSV tables retain the numerical scores.

### SeqB with 4BI

The upper panel shows changes in the binding score. The lower panel shows changes in the total complex score.

![Figure S6. SeqB full-sequence saturation scan with 4BI, binding and total score changes](figures/ssm_SeqB_4BI.png)

### Mut1 with 4BI and Trp

Panel A shows the 4BI scan and panel B shows the Trp scan. Each pair uses the same residue order and color scales as the SeqB figure.

![Figure S7. Mut1 full-sequence saturation scans for 4BI and tryptophan](figures/ssm_Mut1_4BI_Trp.png)

Use [plot_ssm.py](code/ssm/scripts/plot_ssm.py) to generate individual heatmaps from the scan tables. The pocket option selects the same 21 positions used in the compact panel.

```bash
for sample in seqb mut1_4bi mut1_trp; do
  for metric in ddG_Binding ddG_Total; do
    python "$S/plot_ssm.py" --ssm-csv "$R/$sample.csv" --metric "$metric" \
      --out "$R/${sample}_${metric}.png"
  done
done
python "$S/plot_ssm.py" --ssm-csv "$R/seqb.csv" --metric ddG_Binding \
  --pocket-panel --out "$R/seqb_pocket.png"
```

## Score definitions

[The shared PyRosetta protocol](code/ssm/rosetta_pipeline/rosetta_core.py) prepares a parent pose by global repacking and side-chain minimization. Each variant starts from a clone of that pose. Repacking and chi minimization act within 6 Å of the selected sites, with the backbone and rigid-body jumps fixed. To calculate a binding score, the script translates the ligand by 500 Å along the x axis in a copy of the complex.

```text
Binding score   = E(complex) − E(separated)
ddG_Binding     = Binding score(variant) − Binding score(parent)
ddG_Total       = E(complex, variant) − E(complex, parent)
Specificity_Gap = ddG_Binding(Trp) − ddG_Binding(4BI)
```

All four quantities use Rosetta energy units. A negative binding-score change favors the variant relative to its parent for the specified ligand. The single-site and combination scripts write periodic `.checkpoint.csv` snapshots. Their final CSV files contain the scores for the complete scan, rounded to three decimal places.

### Parameter sets and reference values

The commands above select the [study parameter templates](code/ssm/rosetta_pipeline/ligands.py) with `--archive-params`. With PyRosetta 2026.06 and a random seed of 111, the SeqB–4BI baseline scores are −307.667 REU for the total score and −11.173 REU for the binding score. The first baseline printed by the scorer provides a quick check of the input structure and parameter set.

The archived 4BI template has a summed partial charge of −1.27 e. The Trp template assigns zero partial charge to every atom. After repacking, atoms C3 and C9 occupied the same position in all 11 Trp complexes examined, including Mut1 and the ten SPE variants. These features affect the electrostatic and repulsive terms in the historical scores. The heatmaps and rankings describe that parameterization.

For calculations with independently parameterized ligands, replace `--archive-params` with `--params inputs/LIG.params` or `--params inputs/TRX.params` in the single-ligand scripts. The paired scorer takes `--params-4bi inputs/LIG.params --params-trp inputs/TRX.params`. Use matching atom names, residue names and parameter sets for each parent and its variants.
