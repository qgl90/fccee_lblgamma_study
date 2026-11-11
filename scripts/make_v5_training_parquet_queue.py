#!/usr/bin/env python3
"""Make one Condor row per v5 Stage-1 ROOT file without opening ROOT files."""
import argparse
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--queue", type=Path, default=Path("work/condor/v5_training_parquet.queue"))
    parser.add_argument("--output-eos", default=(
        "/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/"
        "stage1_v5_training_parquet_20261007"))
    parser.add_argument("--force", action="store_true", help="Include jobs whose EOS parquet output already exists")
    args = parser.parse_args()
    base = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs")
    directories = {
        "zbb": base / "zbb_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zbb_ecm91",
        "zcc": base / "zcc_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zcc_ecm91",
        "zss": base / "zss_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zss_ecm91",
        "signal": base / "stage1_v5_forced_modes_1m_20261006",
    }
    inventory = {
        sample: (sorted(directory.glob("chunk_*.root"),
                        key=lambda path: int(path.stem.rsplit("_", 1)[-1]))
                 if sample != "signal" else sorted(directory.glob(
                     "Lb2LambdaGammaPhysics_nev1000000_chunk*/chunk_0.root")))
        for sample, directory in directories.items()
    }
    for sample, paths in inventory.items():
        if not paths:
            parser.error(f"No Stage-1 ROOT files found for {sample}")
        print(f"[{sample.upper()}] inventory={len(paths)} files", flush=True)

    output_root = Path(args.output_eos)
    existing_by_sample = {}
    if not args.force:
        for sample in inventory:
            output_dir = output_root / sample
            parquet_names = ({path.stem for path in output_dir.glob("*.parquet")}
                             if output_dir.exists() else set())
            sidecar_names = ({path.stem for path in output_dir.glob("*.json")}
                             if output_dir.exists() else set())
            # A shard is complete only when both payload and metadata arrived.
            existing_by_sample[sample] = parquet_names & sidecar_names

    rows = []
    for sample, paths in inventory.items():
        for path in paths:
            source_id = f"{path.parent.name}__{path.stem}"
            output = (Path(args.output_eos) / sample / f"{source_id}.parquet")
            if not args.force and output.stem in existing_by_sample[sample]:
                continue
            rows.append((sample, str(path), source_id, str(output)))
    args.queue.parent.mkdir(parents=True, exist_ok=True)
    (Path("outputs/logs/condor/v5_parquet")).mkdir(parents=True, exist_ok=True)
    with args.queue.open("w") as stream:
        for row in rows:
            stream.write(" ".join(row) + "\n")
    print(f"Queue written: {args.queue}; jobs={len(rows)}; output={args.output_eos}",
          flush=True)


if __name__ == "__main__":
    main()
