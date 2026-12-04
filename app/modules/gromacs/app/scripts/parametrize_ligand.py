import argparse
import multiprocessing as mp
import os
import subprocess
from pathlib import Path

import pandas as pd
from dotenv import load_dotenv
from acpype.topol import ACTopol


def create_ligand_topology(
    exp_id,
    run_id,
    ligand_id,
    file,
    input_format,
    shared_root,
    charge_type,
    charge,
    atom_type,
):
    ligand_dir = (
        Path(shared_root)
        / exp_id
        / run_id
        / "md"
        / "ligands"
        / ligand_id
    )
    ligand_dir.mkdir(parents=True, exist_ok=True)

    ligand_mol2 = ligand_dir / f"{ligand_id}.mol2"
    input_file = Path(file).expanduser().with_suffix(
        f".{input_format}"
    )

    try:
        if not input_file.is_file():
            raise FileNotFoundError(f"Ligand file not found: {input_file}")

        subprocess.run(
            [
                "obabel",
                f"-i{input_format}",
                str(input_file),
                "-O",
                str(ligand_mol2),
                "-h",
            ],
            cwd=str(ligand_dir),
            check=True,
            capture_output=True,
            text=True,
        )

        if not ligand_mol2.is_file() or ligand_mol2.stat().st_size == 0:
            raise RuntimeError("Open Babel did not generate the MOL2 file")

        # Each worker runs in a separate process.
        os.chdir(ligand_dir)

        molecule = ACTopol(
            verbose=False,
            inputFile=str(ligand_mol2),
            chargeType=charge_type,
            chargeVal=charge,
            atomType=atom_type,
            basename=ligand_id,
            chiral=True,
            outTopol="gmx",
        )

        molecule.createACTopol()
        molecule.createMolTopol()
        molecule.molTopol.writeGromacsTopolFiles()

        generated = [
            path for path in ligand_dir.rglob("*")
            if path.is_file()
        ]

        ligand_top = next(
            (p for p in generated if p.name.endswith("_GMX.top")),
            None,
        )
        ligand_itp = next(
            (p for p in generated if p.name.endswith("_GMX.itp")),
            None,
        )
        ligand_gro = next(
            (p for p in generated if p.name.endswith("_GMX.gro")),
            None,
        )

        if ligand_top is None:
            raise FileNotFoundError(
                f"No *_GMX.top found in {ligand_dir}"
            )

        return (
            ligand_id,
            str(input_file),
            str(ligand_mol2),
            str(ligand_top),
            str(ligand_itp) if ligand_itp else "",
            str(ligand_gro) if ligand_gro else "",
            str(ligand_dir),
            "ok",
            "",
        )

    except Exception as exc:
        error = (
            exc.stderr.strip()
            if isinstance(exc, subprocess.CalledProcessError) and exc.stderr
            else f"{type(exc).__name__}: {exc}"
        )

        return (
            ligand_id,
            str(input_file),
            str(ligand_mol2),
            "",
            "",
            "",
            str(ligand_dir),
            "failed",
            error,
        )


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("exp_id")
    parser.add_argument("run_id")
    parser.add_argument(
        "--input-format",
        choices=["sdf", "pdbqt"],
        default="sdf",
    )
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--charge-type", default="bcc")
    parser.add_argument("--charge", type=int, default=0)
    parser.add_argument("--atom-type", default="gaff2")

    args = parser.parse_args()

    if args.workers < 1:
        parser.error("--workers must be at least 1")

    load_dotenv()

    shared_root = os.getenv("SHR_FILE_PATH")
    if not shared_root:
        parser.error("SHR_FILE_PATH is not defined in .env")

    SHR_FILE_PATH = Path(shared_root).resolve()

    RESULTS_PATH = (
        SHR_FILE_PATH
        / args.exp_id
        / args.run_id
        / "results"
    )

    if not RESULTS_PATH.is_dir():
        parser.error(f"Results directory not found: {RESULTS_PATH}")

    csv_found = False

    for TARGET_PATH in sorted(RESULTS_PATH.iterdir()):
        if not TARGET_PATH.is_dir():
            continue

        TARGET_ID = TARGET_PATH.name
        DF_PATH = (
            TARGET_PATH
            / f"{TARGET_ID}_{args.run_id}_reproduced.csv"
        )

        if not DF_PATH.is_file():
            continue

        csv_found = True
        print(f"Reading {DF_PATH}")

        df = pd.read_csv(DF_PATH)

        required = {"file", "ligand_id"}
        missing = required - set(df.columns)

        if missing:
            print(f"Skipping CSV; missing columns: {sorted(missing)}")
            continue

        if df[["file", "ligand_id"]].isna().any().any():
            raise ValueError(f"Missing file or ligand_id in {DF_PATH}")

        df["file"] = df["file"].astype(str)
        df["ligand_id"] = df["ligand_id"].astype(str)

        unique_ligands = df[["ligand_id", "file"]].drop_duplicates()

        if unique_ligands["ligand_id"].duplicated().any():
            raise ValueError(
                f"A ligand_id refers to multiple files in {DF_PATH}"
            )

        tasks = [
            (
                args.exp_id,
                args.run_id,
                ligand_id,
                file,
                args.input_format,
                str(SHR_FILE_PATH),
                args.charge_type,
                args.charge,
                args.atom_type,
            )
            for ligand_id, file in unique_ligands.itertuples(
                index=False,
                name=None,
            )
        ]

        with mp.Pool(processes=args.workers) as pool:
            results = pool.starmap(create_ligand_topology, tasks)

        result_map = {result[0]: result for result in results}

        columns = {
            "docking_file": 1,
            "ligand_mol2": 2,
            "ligand_top": 3,
            "ligand_itp": 4,
            "ligand_gro": 5,
            "ligand_dir": 6,
            "parameterization_status": 7,
            "parameterization_error": 8,
        }

        for column, index in columns.items():
            values = {
                ligand_id: result[index] or None
                for ligand_id, result in result_map.items()
            }
            df[column] = df["ligand_id"].map(values)

        OUTPUT_PATH = (
            TARGET_PATH
            / f"{TARGET_ID}_{args.run_id}_prepared.csv"
        )
        df.to_csv(OUTPUT_PATH, index=False)

        print(f"Saved: {OUTPUT_PATH}")
        print(
            f"Successful: "
            f"{(df['parameterization_status'] == 'ok').sum()}"
        )
        print(
            f"Failed: "
            f"{(df['parameterization_status'] == 'failed').sum()}"
        )

    if not csv_found:
        parser.error(f"No reproduced CSV files found under {RESULTS_PATH}")


if __name__ == "__main__":
    mp.freeze_support()
    main()