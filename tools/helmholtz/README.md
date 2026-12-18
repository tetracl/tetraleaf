# tools/helmholtz

The Helmholtz work's measurement scripts (root `CLAUDE.md`; `tetraleaf-validate/CLAUDE.md`, "Reports
and scripts"). Python 3.9 and the standard library; Bash 3.2.

**Here: the living tools**, the ones a current rule or a later task reruns:

| Tool | What reruns it |
| --- | --- |
| `common.py` | every report script's parsers (`python3 tools/helmholtz/common.py selftest`; CHA.10a) |
| `ch9-1-runs.sh`, `ch9-1-matrix.txt`, `ch9-1-tables.py`, `ch9-1c-tables.py` | the FMM3D campaign (CH9.1; CH9.1d; `tools/fmm3d/README.md`) |
| `cha-5d-ab.py`, `cha-5d-lines.txt` | the A/B of two builds' outputs (CHA.5d, used since by CHA.5e, CHA.6a, CHA.6b) |
| `ch2-1d3c2-runs.sh`, `ch2-1d3c2-tables.py` | the quiet gate to copy into a new runs script (CH2.1d3c2) |
| `cha-7d3-runs.sh`, `cha-7d3-fit.py`, `cha-7d3-tables.py`, `cha-7d2-fit.py`, `cha-7d2-tables.py` | the refit of `HelmholtzCosts` when a default it reads changes (`tetraleaf-exec/CLAUDE.md`) |
| `ch4-7b1b-runs.sh`, `ch4-7b1b-fit.py`, `ch4-7a-runs.sh` | the refit of `TableBuildCosts` |
| `ch6-1e-runs.sh` | `verify` after a change to the waves' quadrature rule (`tetraleaf-tables/CLAUDE.md`) |
| `ch4-3b1-fit.py` | the fit of the diagonal form's time rule (`operator_diagonal.rs`) |

**`tasks/`: one task's scripts**, `<id>-runs.sh` and `<id>-tables.py` (and fits, campaigns, line
files), kept so that each report's reproduction line runs as written. A new task puts its scripts there
(`sys.path.insert(0, str(Path(__file__).resolve().parents[1]))` for `common`). Moved there at Helmholtz
CHA.10 (group I), every path in the records rewritten; `.github/scripts/repo-checks.py` checks that each
`tools/helmholtz/…` path the repository names exists.
