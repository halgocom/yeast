# YeAST — Yet Another Screening Tool

YeAST is a container-oriented workflow for protein–ligand preparation, virtual screening, docking and molecular-dynamics preparation/analysis. It combines cheminformatics and molecular-modelling tools with Python orchestration, so that individual preparation and screening steps can be run reproducibly on a workstation or an HPC system.

## What it does

- Accepts ligand collections in SDF (`.sdf` and `.sdf.gz`) or tabular input containing ligand identifiers and SMILES.
- Prepares ligand structures and conformers with RDKit (ETKDGv3), with support for molecular preparation tools such as molscrub and Meeko.
- Prepares protein structures using structural-biology utilities including PDBFixer and ProDy.
- Runs AutoDock Vina docking workflows, including the use of precomputed affinity maps where appropriate.
- Supports filtering and ranking of docking poses using docking scores and geometric criteria.
- Provides tools and environments for downstream molecular-dynamics workflows using OpenMM and GROMACS, with analysis based on tools such as MDTraj.
- Uses containerized environments to make software dependencies and execution more reproducible across local and HPC systems.

## Unified workflow

The diagram below combines the screening and downstream molecular-dynamics stages into one workflow. Only the specific target and ligand-library names are withheld; software names, project details and paths are retained.

```mermaid
flowchart TD
    A["Experiment inputs"] --> B["Ligand library — name withheld"]
    A --> C["Target structure — name withheld"]
    B --> D["Ligand preparation<br/>RDKit / Open Babel / Meeko / molscrub"]
    C --> E["Target preparation<br/>PDBFixer / ProDy"]
    D --> F["Molecular docking<br/>AutoDock Vina"]
    E --> F
    F --> G["Pose filtering and ranking<br/>Docking scores + geometric criteria"]
    G --> H["Selected poses and screening results"]
    H --> I["Ligand parameterization<br/>SDF or PDBQT → MOL2 → ACPYPE / GAFF2"]
    E --> J["Prepared target structure"]
    I --> K["Protein–ligand system preparation"]
    J --> K
    K --> L["Downstream MD setup<br/>GROMACS / OpenMM"]
    L --> M["Energy minimization"]
    M --> N["NVT equilibration"]
    N --> O["NPT equilibration"]
    O --> P["Production molecular dynamics"]
    P --> Q["Trajectory analysis<br/>MDTraj"]
```

### Workflow, step by step

1. **Inputs.** An experiment provides the ligand collection and target structure. For the parameterization script, the reproduced CSV identifies each ligand through `ligand_id` and its full docking-file path through `file`.
2. **Structure preparation.** Ligands and the target are prepared for docking. The specific preparation tools depend on the input and workflow.
3. **Docking.** Prepared ligand and target structures are passed to AutoDock Vina. A target-specific search box defines the binding region; Vina scores candidate poses and writes the predicted conformations. For repeated screening against the same target and box, affinity maps can be generated once and reused where supported by the workflow. Independent ligand jobs can be distributed across CPU workers.
4. **Filtering and ranking.** Docking results are post-processed using the Vina score and geometric checks. These can include checking how much of a pose lies within the search region and its spatial relationship to a reference binding pose. Poses passing the configured criteria are prioritized for follow-up. This is a prioritization step, not proof of binding or biological activity.
5. **Ligand parameterization.** For selected ligands, `parametrize_ligand.py` reads the corresponding SDF by default (or PDBQT when requested), converts it to MOL2 with Open Babel, and generates a GROMACS-compatible topology with ACPYPE/GAFF2.
6. **Molecular dynamics.** The prepared ligand topology is combined with the prepared target to build the simulation system. The general GROMACS stages are minimization, NVT, NPT and production.
7. **Analysis.** Trajectories can then be examined with tools such as MDTraj. The MD part is a downstream workflow and requires the appropriate system and simulation parameters.

YeAST is a screening and workflow-orchestration project. Docking scores and pose filters are used to prioritize compounds for further investigation; they are not, by themselves, evidence of biological activity. The workflow does not perform de novo molecular design.

## Main software

The project uses the following tools across its workflows. Not every workflow requires every package.

| Area | Tools |
|---|---|
| Cheminformatics and ligand preparation | RDKit, Open Babel, molscrub, Meeko |
| Protein and structure preparation | PDBFixer, ProDy, CCTBX |
| Conformer and molecular preparation | CREST |
| Docking | AutoDock Vina |
| Force-field parameterization | ACPYPE, AmberTools, GAFF2 |
| Molecular dynamics | OpenMM, GROMACS |
| Trajectory analysis | MDTraj |
| Orchestration | Python 3.12, Bash, Docker, Micromamba |

## Requirements

For the containerized workflow:

- Docker or a compatible container runtime.
- The repository's Docker build files.
- Access to the input structures and a writable directory for results.

For execution directly on a host, install the dependencies required by the specific workflow and make the relevant command-line tools available on `PATH`. In particular, ligand conversion requires Open Babel (`obabel`), GAFF2 parameterization through ACPYPE requires its AmberTools dependencies, and GROMACS workflows require the `gmx` executable.

## Installation

### Docker

Build the image from the repository root:

```bash
docker build -t yeast:latest .
```

Start an interactive container, mounting the repository and the shared input/output directory:

```bash
docker run --rm -it \
    -v "$PWD:/home/gromacs/app" \
    -v "/path/to/shared_files:/home/shared_files" \
    --entrypoint /bin/bash \
    yeast:latest
```

Replace `/path/to/shared_files` with the directory containing the experiment data. The mount point inside the container should match the value of `SHR_FILE_PATH` in the `.env` file.

### Micromamba

When running outside the container, use the environment definition supplied with the repository, if present:

```bash
micromamba env create -f environment.yml
micromamba activate yeast
```

If the environment file uses a different name, replace `environment.yml` accordingly. Keep the environment definition under version control so that the software setup can be recreated.

## Configuration

Create a `.env` file in the working directory and set the shared-data root:

```dotenv
SHR_FILE_PATH=/home/shared_files
```

`SHR_FILE_PATH` is used by scripts that locate experiment inputs and write generated files. Inside Docker, it must point to the mounted shared-data directory.

## Input data

The screening workflow accepts ligand structures as SDF files (including compressed SDF) or a CSV containing ligand identifiers and SMILES. Individual scripts may require a particular input format; check their command-line help before running them.

For the ligand-parameterization step described below, the reproduced experiment CSV must contain at least these columns:

| Column | Description |
|---|---|
| `ligand_id` | Identifier used to name the ligand output directory and generated files. |
| `file` | Full path to one of the docking output files. The corresponding SDF or PDBQT file must be in the same directory and have the same base filename. |

For example, if `file` contains `/data/docking/LIG123.pdbqt`, the default SDF input is expected at `/data/docking/LIG123.sdf`.

## Molecular docking with AutoDock Vina

The docking stage uses prepared ligand and target structures as inputs to AutoDock Vina. Ligands must be converted to the format expected by the docking workflow (typically PDBQT), and the target must be prepared with the required hydrogens, atom types and charges.

The search space is defined by a target-specific docking box (center and dimensions). These values should be set for the binding region being investigated rather than reused blindly between different targets. When screening many ligands against the same prepared target and box, Vina affinity maps can be calculated once and reused if the selected Vina workflow supports map-based docking.

Docking produces poses and associated affinity scores. The post-processing stage should retain both the score and the pose geometry: score thresholds alone are not sufficient to establish a plausible binding mode. Geometric filters can assess whether the pose is located in the intended region and whether its heavy atoms satisfy the configured spatial criteria relative to the search box or a reference pose. Thresholds are target- and workflow-dependent and should be recorded with the results.

For reproducibility, record at least the target structure, ligand input, docking-box center and dimensions, Vina settings (including exhaustiveness and number of output modes), random seed when specified, and any score or geometry thresholds. A redocking test with a reference ligand and pose comparison (for example, RMSD) can be used to check the docking setup before screening a larger library.

The resulting poses and scores are used for filtering, ranking and compound preselection. They are not experimental binding measurements, and this workflow does not perform de novo molecular design.

## Ligand parameterization with ACPYPE

The `parametrize_ligand.py` script reads the reproduced CSV for one experiment, run and target. It converts each ligand from SDF (default) or PDBQT to MOL2 using Open Babel, then generates a GROMACS-compatible ligand topology with ACPYPE and GAFF2.

Run it from the repository root:

```bash
python scripts/parametrize_ligand.py EXP_ID RUN_ID TARGET_ID
```

The input format defaults to SDF. To use PDBQT instead:

```bash
python scripts/parametrize_ligand.py EXP_ID RUN_ID TARGET_ID \
    --input-format pdbqt
```

The number of parallel workers and ACPYPE settings can be supplied explicitly:

```bash
python scripts/parametrize_ligand.py EXP_ID RUN_ID TARGET_ID \
    --input-format sdf \
    --workers 4 \
    --charge-type bcc \
    --charge 0 \
    --atom-type gaff2
```

The script expects the input CSV at:

```text
$SHR_FILE_PATH/EXP_ID/RUN_ID/results/TARGET_ID/TARGET_ID_RUN_ID_reproduced.csv
```

It writes one directory per ligand:

```text
$SHR_FILE_PATH/EXP_ID/RUN_ID/md/ligands/LIGAND_ID/
```

Each ligand directory contains the converted MOL2 file and ACPYPE outputs, including the GROMACS topology, ITP and GRO files when generated. The prepared manifest is written alongside the original CSV:

```text
$SHR_FILE_PATH/EXP_ID/RUN_ID/results/TARGET_ID/TARGET_ID_RUN_ID_prepared.csv
```

The prepared CSV preserves the original columns and adds the paths to the generated files, together with parameterization status and error information. Set `--charge` to the actual total ligand charge; `0` is only the default, not a universal value.

## GROMACS molecular-dynamics example

The following is a generic GROMACS sequence for a prepared and solvated protein–ligand system. It assumes that the coordinate file, topology and corresponding MDP parameter files already exist, and that the system has been appropriately solvated and ionized.

### Energy minimization

```bash
gmx grompp -f em.mdp -c solv_ions.gro -p topol.top -o em.tpr
gmx mdrun -deffnm em
```

### NVT equilibration

```bash
gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr
gmx mdrun -deffnm nvt
```

### NPT equilibration

```bash
gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr
gmx mdrun -deffnm npt
```

### Production

```bash
gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr
gmx mdrun -deffnm md
```

The `.mdp` files must define the intended integration steps, time step, temperature and pressure coupling, output frequencies, and any position restraints. Check the GROMACS log and energy output after each stage before proceeding. The example commands are a general GROMACS workflow; the appropriate parameters depend on the system and simulation objective.

If GROMACS is installed under `/usr/local/gromacs/bin`, add it to `PATH` before running the commands:

```bash
export PATH="/usr/local/gromacs/bin:$PATH"
gmx --version
```

## Reproducibility and execution notes

- Keep input files, experiment identifiers and run identifiers consistent between preparation and downstream stages.
- Use a separate output directory for each ligand to avoid file collisions during parallel parameterization.
- Record the ligand charge and force-field settings used by ACPYPE.
- Preserve the generated manifest CSV: it maps each ligand identifier to its prepared structure and topology files.
- For HPC execution, request CPU and memory resources according to the number of parallel ligand jobs and the requirements of the selected modelling tools.

## Citation and acknowledgements

Please cite the software packages and force fields used in an analysis according to their respective documentation and publications, including AutoDock Vina, RDKit, Meeko, ACPYPE/GAFF2, OpenMM and GROMACS where applicable.
