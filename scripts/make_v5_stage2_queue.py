#!/usr/bin/env python3
"""Make one Condor row per v5 Stage-1 ROOT file for the Stage-2 BDT filter.

Default samples: the four forced modes (HELAMP Physics signal, PHSP signal,
Lambda eta, Lambda pi0) and inclusive Zbb, Zcc, Zss. Each output goes to
<output-eos>/<sample>/<source_id>.root next to its .stage2.json sidecar.
Inputs whose output already exists on EOS are skipped unless --force.
"""
import argparse
from pathlib import Path

EOS = Path("/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs")
FORCED = EOS / "stage1_v5_forced_modes_1m_20261006"
# output directory name -> (--sample label for stage2_v5_filter.py, Stage-1 glob)
SAMPLES = {
    "signal_physics": ("signal", FORCED, "Lb2LambdaGammaPhysics_nev1000000_chunk*_IDEA_edm4hep/chunk_0.root"),
    "signal_phsp": ("phsp", FORCED, "Lb2LambdaGamma_nev1000000_chunk*_IDEA_edm4hep/chunk_0.root"),
    "lambda_eta": ("lambda_eta", FORCED, "Lb2LambdaEtaPhysics_nev1000000_chunk*_IDEA_edm4hep/chunk_0.root"),
    "lambda_pi0": ("lambda_pi0", FORCED, "Lb2LambdaPi0Physics_nev1000000_chunk*_IDEA_edm4hep/chunk_0.root"),
    "zbb": ("zbb", EOS / "zbb_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zbb_ecm91", "chunk_*.root"),
    "zcc": ("zcc", EOS / "zcc_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zcc_ecm91", "chunk_*.root"),
    "zss": ("zss", EOS / "zss_full_condor/stage1_v5_flavtag_20261006/p8_ee_Zss_ecm91", "chunk_*.root"),
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--queue", type=Path, default=Path("work/condor/v5_stage2_bdt0p4.queue"))
    ap.add_argument("--output-eos", type=Path, default=EOS / "stage2_v5_bdt0p4_20261007")
    ap.add_argument("--samples", default=",".join(SAMPLES))
    ap.add_argument("--max-files", type=int, default=0, help="per sample, for tests; 0 = all")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    rows = []
    for name in args.samples.split(","):
        label, base, pattern = SAMPLES[name]
        inputs = sorted(base.glob(pattern))
        if not inputs:
            ap.error(f"no Stage-1 inputs for {name}: {base}/{pattern}")
        done = 0
        for path in inputs[: args.max_files or None]:
            source_id = f"{path.parent.name}__{path.stem}"
            output = args.output_eos / name / f"{source_id}.root"
            sidecar = Path(str(output) + ".stage2.json")
            if output.is_file() and sidecar.is_file() and not args.force:
                done += 1
                continue
            rows.append(f"{name} {label} {path} {output}")
        print(f"[{name}] inputs={len(inputs)} already_done={done} queued={len([r for r in rows if r.startswith(name + ' ')])}")
    args.queue.parent.mkdir(parents=True, exist_ok=True)
    args.queue.write_text("\n".join(rows) + ("\n" if rows else ""))
    print(f"wrote {len(rows)} rows to {args.queue}")


if __name__ == "__main__":
    main()
