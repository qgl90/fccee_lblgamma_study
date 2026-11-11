#!/usr/bin/env python3
"""Export the talk as a self-contained LaTeX project (main.tex + figures/) for a GitHub repo synced to Overleaf.

Runs make_talk.py, rewrites the generated talk.tex so every figure is read from the
project's own figures/ (no paths into this analysis repository), copies only the figures
the talk uses (talk figures/ first, then the working deck's figures/), and writes
PROVENANCE.md with the analysis-repository commit and the source of every figure.
The export directory is a git working tree; this script never commits or pushes.

Usage: python3 export_overleaf.py EXPORT_DIR [--prune]
  --prune  remove files in EXPORT_DIR/figures/ that this export previously wrote but no longer uses
           (listed in EXPORT_DIR/.export_figures); other files are never touched
"""
import hashlib
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SOURCES = (HERE / "figures", HERE.parent / "v5_analysis_strategy_20261007" / "figures")
GITIGNORE = "*.aux\n*.log\n*.nav\n*.out\n*.snm\n*.toc\n*.vrb\n*.synctex.gz\n*.fls\n*.fdb_latexmk\nmain.pdf\n"


def main():
    args = [a for a in sys.argv[1:] if a != "--prune"]
    if len(args) != 1:
        sys.exit(__doc__)
    prune = "--prune" in sys.argv
    dest = Path(args[0]).resolve()
    (dest / "figures").mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, str(HERE / "make_talk.py")], check=True, cwd=HERE)
    tex = (HERE / "talk.tex").read_text()
    tex = tex.replace(r"\graphicspath{{figures/}{../v5_analysis_strategy_20261007/figures/}}", r"\graphicspath{{figures/}}")
    # Drop the second-location branch of the placeholder macro.
    tex = tex.replace(r"\IfFileExists{../v5_analysis_strategy_20261007/figures/#2}{\includegraphics[width=\linewidth,height=#3\textheight,keepaspectratio]{#2}}{%" + "\n", "")
    tex = tex.replace(r"\texttt{\detokenize{#2}}\\#1}}}}}", r"\texttt{\detokenize{#2}}\\#1}}}}")
    if "v5_analysis_strategy" in tex:
        sys.exit("talk.tex still refers to the working deck; update export_overleaf.py")
    names = sorted(set(re.findall(r"\\fig(?:\[[^\]]*\])?\{([^}#]+)\}", tex))
                   | set(re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}#]+)\}", tex)))
    rows, missing = [], []
    for n in names:
        src = next((d / n for d in SOURCES if (d / n).is_file()), None)
        if src is None:
            missing.append(n); continue
        shutil.copy2(src, dest / "figures" / n)
        rows.append((n, src.relative_to(REPO), hashlib.sha256(src.read_bytes()).hexdigest()[:16]))
    record = dest / ".export_figures"
    previous = set(record.read_text().split()) if record.exists() else set()
    if prune:
        for old in previous - set(names):
            (dest / "figures" / old).unlink(missing_ok=True)
    record.write_text("\n".join(sorted(set(names) | (set() if prune else previous))) + "\n")
    (dest / "main.tex").write_text(tex)
    gi = dest / ".gitignore"
    have = gi.read_text().splitlines() if gi.exists() else []
    gi.write_text("\n".join(have + [l for l in GITIGNORE.splitlines() if l not in have]) + "\n")
    commit = subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "-C", str(REPO), "status", "--porcelain", "--", str(HERE.relative_to(REPO))],
                           capture_output=True, text=True).stdout.strip()
    with open(dest / "PROVENANCE.md", "w") as f:
        f.write("# Provenance\n\nExported by `presentations/v5_sensitivity_talk_20261007/export_overleaf.py` from the analysis "
                f"repository `fccee_lblgamma_study` at commit `{commit}`" + (" with uncommitted changes in the talk directory" if dirty else "")
                + ".\n\n`main.tex` is generated (`make_talk.py` fills the numbers from frozen study outputs); edits made on Overleaf "
                "must be ported back to `talk_template.tex` or they are lost on the next export.\n\n"
                "| Figure | Source in the analysis repository | SHA-256 (16) |\n|---|---|---|\n")
        for n, s, h in rows:
            f.write(f"| `{n}` | `{s}` | `{h}` |\n")
        if missing:
            f.write("\nMissing (drawn as placeholders): " + ", ".join(f"`{m}`" for m in missing) + "\n")
    if not (dest / "README.md").exists():
        (dest / "README.md").write_text("# Λb→Λγ at FCC-ee: selection and α_γ sensitivity (talk)\n\n"
                                        "Beamer source for Overleaf: `main.tex` + `figures/`. Compile with pdfLaTeX. "
                                        "See `PROVENANCE.md` for where every number and figure comes from.\n")
    print(f"{dest}: main.tex, {len(rows)} figures" + (f", missing {missing}" if missing else ""))


if __name__ == "__main__":
    main()
