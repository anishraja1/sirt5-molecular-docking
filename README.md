
# SIRT5 Molecular Docking and Quantitative Analysis

All commands should be executed from the sirt5_docking directory. All of the software versions and experimental parameters are documented in the reproducibility statement.

## 1. Setup of Environment

```bash
conda create -n docking -c conda-forge vina
conda activate docking
conda install -c conda-forge meeko rdkit openbabel
```

## 2. Receptor Preparation

The crystal structures (2NYR and 2B4Y) were obtained from RCSB PDB. 2NYR was used for molecular docking.

Extract the protein chains while retaining the structural zinc ions:

```bash
grep -E '^ATOM  |^HETATM.{11} ZN' structures/2NYR.pdb > receptors/sirt5.pdb
```

Convert the receptor to the PDBQT format:

```bash
python -m meeko.cli.mk_prepare_receptor \
    --read_pdb receptors/sirt5.pdb \
    -o receptors/sirt5 -p
```

## 3. Docking Protocol Validation

The crystallographic suramin structures are provided in validation/.

Prepare suramin:

```bash
obabel validation/suramin_crystal.sdf \
    -O validation/suramin_prepared.sdf -p 7.4

python -m meeko.cli.mk_prepare_ligand \
    -i validation/suramin_prepared.sdf \
    -o validation/suramin.pdbqt
```

The search box was defined using scripts/define_box.py. 
The resulting coordinates and dimensions are provided in config.txt.

Redock suramin:

```bash
vina --receptor receptors/sirt5.pdbqt \
    --ligand validation/suramin.pdbqt \
    --config config.txt \
    --exhaustiveness 64 \
    --num_modes 20 \
    --energy_range 10 \
    --seed 42 \
    --out validation/suramin_docked.pdbqt \
    | tee validation/suramin_docking.log
```

Calculate RMSD:

```bash
obabel validation/suramin_docked.pdbqt \
    -O validation/suramin_docked.sdf

obrms -f validation/suramin_crystal.pdb \
    validation/suramin_docked.sdf
```

The RMSD reported was 0.2588 Å.

## 4. Ligand Preparation

Ligand structures were obtained from PubChem and ChEMBL or generated from the SMILES strings. The compound identifiers and SMILES strings are documented in the project report.

Open Babel's --gen3d option was used to generate 3D structures for compounds that lacked them.

Prepare ligands at physiological pH:

```bash
for file in ligands/preprepared/*.sdf; do
    obabel "$file" \
        -O "ligands/prepared/$(basename "$file")" -p 7.4
done
```

Convert ligands to the PDBQT format:

```bash
for file in ligands/prepared/*.sdf; do
    python -m meeko.cli.mk_prepare_ligand \
        -i "$file" \
        -o "${file%.sdf}.pdbqt"
done
```

## 5. Molecular Docking

Dock all 14 compounds using three random seeds:

```bash
for file in ligands/prepared/*.pdbqt; do
    name=$(basename "$file" .pdbqt)

    for seed in 42 8173 29651; do
        vina --receptor receptors/sirt5.pdbqt \
            --ligand "$file" \
            --config config.txt \
            --exhaustiveness 64 \
            --num_modes 20 \
            --energy_range 10 \
            --seed "$seed" \
            --out "results/${name}_${seed}.pdbqt" \
            | tee "results/${name}_${seed}.log"
    done
done
```

The results of all 42 docking runs can be found in results/, including the raw log files and predicted binding poses.

## 6. Interaction Analysis

Load the receptor and a candidate ligand in PyMOL:

```
load receptors/sirt5.pdb, receptor
load results/CID_5361_42.pdbqt, ligand
frame 1
```

Interaction analysis was performed using the first frame (highest-ranked docking pose) of each candidate compound from seed 42. Protein residues within 3 Å of the ligand were identified, excluding hydrogen atoms.

```
select contacts, byres ((receptor and polymer.protein and not hydro) within 3.0 of (ligand and not hydro))
show sticks, contacts
color green, contacts
```

Repeat for CID_2827646 and CID_168477800.

## 7. Quantitative Analysis in R

Required R packages: dplyr and ggplot2.

```bash
Rscript quantitative_analysis.R
```

The script reads docking_results.csv or generates it from the raw docking logs if the CSV is absent.

Outputs:

- docking_results.csv
- docking_summary_R.csv
- docking_scores.png
- candidate_control_comparison.png

The script calculates summary statistics, 95% confidence intervals, performs the Mann-Whitney U test, generates figures, and reports the R session information.