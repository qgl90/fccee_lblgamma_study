# bmumugamma public page maintenance

The working page lives at https://upgrade2rquaglia.web.cern.ch/bmumugamma_fccee/
and is served from `/eos/user/r/rquaglia/www/workshare/bmumugamma_fccee/`
(`index.html` + `plots/*.png`).

## Rule

Update `index.html` and regenerate the figures **at every milestone**
(completed production, new scenario, background measurement, comparison
result). The page must only show numbers that resolve to frozen study
outputs in this repository (branch `rquaglia/bs2mumugamma-v5`) or to
committed campaign configurations.

## Regenerating figures

```bash
env -u PYTHONPATH -u PYTHONHOME myenv/bin/python \
  tools/bmumugamma_page/make_page_figures.py
```

Sections (can be selected with positional args, e.g. `... eff gg`):

- `peaks`: mass peaks from frozen Stage 1 chunks
  (`outputs/studies/*_q2scan_100k`, `outputs/studies/bs2gammagamma_v5_peaks_100k`).
- `eff`: per-q² efficiency + threshold scan. Uses the gen/reco caches
  `/tmp/{bs,bd}_100k.npz` if present; otherwise reparses the 100 chunks per
  mode (slow, ~15 min/mode).
- `expect`: SM-scaled expectation overlays; uses `/tmp/exp_{bs,bd}.npy`
  caches (rebuilt if missing, same cost).

Plots are written directly to the EOS `plots/` dir; `index.html` tables and
the status log are edited by hand (keep the dated `YYYY-MM-DD` entries and
the "PHSP shapes" caveats consistent with the repo notes).

## What not to put on the page

- No number that cannot be traced to a frozen output or a committed config.
- No background claim beyond what central-sample processing has produced
  (current status: 1 fake/10k pilot; full Zbb campaign in flight).
- LHCb projections only via the stated sqrt(L) scaling assumption with the
  reference linked.
