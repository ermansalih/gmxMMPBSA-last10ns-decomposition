# gmxMMPBSA Last-10-ns Explicit Decomposition Workflow

A robust Bash workflow for **last-10-ns MM-GBSA binding free-energy analysis** and **explicit per-residue decomposition** using pre-fitted GROMACS trajectories and `gmx_MMPBSA`.

The workflow was developed to prevent several recurrent problems encountered in practical MM-GBSA analyses, including TPR-version incompatibility, accidental double fitting, unsafe periodic-boundary-condition handling, invalid automatic residue selections, complex/reference mismatches, PDB atom-number overflow, undefined energy terms, and MPI/frame imbalance.

## Main capabilities

- Uses an already fitted GROMACS trajectory and **does not apply a second fit**.
- Extracts only the final 10 ns of the trajectory.
- Generates a GROMACS-version-compatible analysis TPR from the GRO file and topology.
- Applies a controlled PBC workflow:
  `whole → nojump → center/-pbc mol`.
- Detects the ligand residue name and relevant index groups automatically.
- Creates matched `-cs` and `-cr` structures with consistent atom order, chain IDs, and residue numbering.
- Avoids fragile `print_res="within X"` and computationally expensive `print_res="all"` selections.
- Identifies real protein–ligand contacts within a configurable cutoff and builds an explicit decomposition mask:
  `print_res="A/17,18,35,... B/1"`.
- Handles large systems in which PDB atom serial numbers exceed the conventional five-digit field.
- Runs a short validation calculation before the full calculation.
- Automatically limits test MPI ranks to the number of test frames.
- Starts the full calculation only after the validation test succeeds.
- Scans logs for common fatal conditions such as undefined energies, NaN values, structure mismatches, and MPI/frame errors.

## Expected input files

The current release expects the following filenames in the working directory:

```text
INH.itp
md_0_100.gro
md_0_100_fit.xtc
topol.top
index.ndx
```

An original `md_0_100.tpr` may also be retained in the directory, but the workflow creates its own compatible analysis TPR.

The ligand topology must be included in `topol.top`, for example:

```text
#include "INH.itp"
```

## Software requirements

- Linux or WSL
- Bash
- GROMACS
- `gmx_MMPBSA`
- Python 3
- MPI (`mpirun`)

The workflow was developed and validated in a Conda-based `gmx_MMPBSA` environment using GROMACS 2023.1 for trajectory preparation and compatibility processing.

## Usage

Place the script in the directory containing the input files, then run:

```bash
conda activate gmxMMPBSA

chmod +x gmx_MMPBSA_last10ns_prefitted_explicit_decomp_INH.sh

./gmx_MMPBSA_last10ns_prefitted_explicit_decomp_INH.sh \
  2>&1 | tee gmx_MMPBSA_last10ns_prefitted_explicit_decomp_INH.log
```

## Configurable parameters

The default full calculation uses 8 MPI ranks and a 6 Å contact cutoff.

Override them without editing the script:

```bash
FULL_NPROC=12 CUTOFF_ANGSTROM=5.0 \
./gmx_MMPBSA_last10ns_prefitted_explicit_decomp_INH.sh
```

Use no more MPI ranks than are appropriate for the available CPU resources.

## Validation strategy

Before the complete analysis, the workflow runs a short calculation using approximately the beginning, middle, and final frames of the last-10-ns trajectory.

The test MPI count is automatically constrained:

```text
test MPI ranks ≤ number of test frames
```

The full calculation begins only when the validation step completes without critical errors.

## Main output files

```text
FINAL_RESULTS_MMPBSA_last10ns_INH.dat
FINAL_RESULTS_MMPBSA_last10ns_INH.csv
FINAL_DECOMP_MMPBSA_last10ns_INH.dat
FINAL_DECOMP_MMPBSA_last10ns_INH.csv
FINAL_MMGBSA_INH.log
```

Additional diagnostic outputs include:

```text
decomp_contact_residues.txt
decomp_print_res_mask.txt
protein_ligand_minimum_distance.txt
md_compat_2023.tpr
index_MMPBSA.ndx
```

## Important scope

This release is configured for an inhibitor topology named `INH.itp` and a pre-fitted trajectory named `md_0_100_fit.xtc`.

For another ligand or naming convention, edit the filename variables near the beginning of the script or rename the input files accordingly.

The workflow performs MM-GBSA post-processing. It does not replace proper trajectory-quality assessment, convergence analysis, replicate simulations, or expert interpretation of binding free-energy estimates.

## Citation

Citation metadata are provided in `CITATION.cff`. When using or adapting this workflow in research, please cite the repository release and acknowledge GROMACS and `gmx_MMPBSA`.

## License

Released under the MIT License. See `LICENSE`.
