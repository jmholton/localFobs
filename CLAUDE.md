# localFobs: notes for an AI assistant working in this repo

localFobs makes an absolute-scale density map of one selection (chains, ligands, optionally waters) from a refined
crystal structure. The map is the selection's own Fcalc plus the unweighted Fo − Fc inside an envelope around it.
It is in e/Å³ with F000 kept, and the vacuum level is 0 in P1 mode. Input is a PDB-REDO entry (fetched by ID) or
refmac / phenix.refine output (model + mtz). Output is CCP4 maps (whole cell and a box), an mtz of the final map,
the selected atoms and a JSON summary.

`README.md` is the user's document: the options, the outputs and how it works. Read it before explaining or
changing behaviour. `TESTED.md` has the results on real data.

## Who uses it
Users are crystallographers who may know python well and shell less. Prefer python examples
(`localFobs.run(...)`) to shell pipelines, and keep the README readable for them. Nothing here needs phenix, a
cluster or shell scripts.

## Install, run, test
- Python ≥ 3.9 with `gemmi` (≥ 0.7) and `numpy`: `pip install -e .[test]`.
- Run: `python -m localFobs 1u7r --chain A --p1`, or `localFobs.run('1u7r', chain='A', p1=True)`. Output goes to
  `./localFobs_out/`, downloads to `./pdbredo/`.
- Many entries: `python run_csv.py examples/proteins-pre.csv --p1` (a CSV with `name` and `selection` columns).
- Offline tests (synthetic crystal with a known answer, `tests/synth.py`): `python -m pytest -m "not network" tests`.
- With internet: `python -m localFobs.selftest 1u7r A` (a real entry plus a synthetic truth test; a few minutes).
- CI (`.github/workflows/tests.yml`) runs the offline tests on Linux, macOS and Windows with python 3.9, 3.11 and 3.13,
  and the self-test, on every push and weekly.

## Layout
- `localFobs/core.py`: everything, in one module. `run()` is the whole procedure, as numbered steps; read its
  docstring for the options. `envelope_mask()` makes the weight.
- `localFobs/__main__.py`: the command line (every `run()` option). `localFobs/selftest.py`: the self-test.
- `run_csv.py`: runs a spreadsheet of entries, one row per entry, and goes on past failures.
- `tests/`: pytest suite. `docs/make_figure.py` draws `docs/how_it_works.png` for the README.
- `examples/proteins-pre.csv`: 75 test entries.

## Conventions
- Code must run anywhere with no settings: no personal or machine paths, no cluster assumptions. Settings come from
  arguments, then optional environment variables, then built-in defaults. An unset variable never stops a run.
- Environment: only `$CLIBD_MON` / `$GEMMI_MONLIB` (a CCP4 monomer library, optional). Without one, the needed
  monomer files are downloaded into `pdbredo/monomers/`. A file that is in the library but won't read is retried,
  then raises: never continue with silently missing hydrogens.
- Keep the public API in `localFobs/__init__.py` and the CLI options in step with `run()`'s keyword arguments, and
  document new options in the README's tables.
- Add an offline test for each new behaviour; tests must not need the internet unless marked `network`.
- Changing a default changes everyone's maps: say so in the README and TESTED.md, and give the old behaviour an option.
- Defaults and why:
  - The whole crystal in its own space group; `p1=True` gives one copy in P1 with vacuum 0.
  - `envelope='fast'` (Tc_maskify-style pseudo-atoms, seconds); `'probe'` rolls a probe (slower, fills crevices).
    Probe 1.1 Å and shrink 0.9 Å, as in bulk-solvent masks; hydrogens are left out of the envelope.
  - `mask_occupancy='full'`: the envelope counts every atom at occupancy 1. Fcalc already carries the occupancy,
    so weighting Fo − Fc by it as well would count it twice.
  - `region='solvent'` is the inverse: everything outside the envelope, with the bulk-solvent model.
  - The free set is left out of Fo − Fc.

## Pitfalls (learned the hard way)
- **PDB-REDO:**
  - FREE = 0 is the free set.
  - FC_ALL includes riding hydrogens that the deposited cif lacks, so H are added back to match it (gemmi, with the
    monomer files and `ener_lib.cif`).
  - TLS entries store residual B only. U_TLS is added when that matches FC_ALL better (R_fit). A single TLS group can
    have no group table.
  - FC_ALL is damped at the high-resolution edge.
  - Some low-resolution reflections are missing (beamstop).
- **Absolute scale:** one joint fit, FC_ALL = k(h)(F_atoms + k_sol e^(−B_sol s²/4) F_mask), over all reflections.
  Without a model column the scale is fitted to Fobs.
- **phenix.refine mtz:**
  - F-obs is the original data; F-obs-filtered is what was refined against.
  - F-model / PHIF-model is the total model on the Fobs scale.
  - R-free-flags may be 0..19 copied from the input (free = 0), or 0/1.
- **Altlocs:** numpy turns gemmi's no-altloc `'\0'` into `''`, even in object-array comparisons. Use `_altlocs()` /
  `_is_alt()`. An atom with no altloc is in every conformer.
- **Missing reflections matter for the solvent level:** the solvent-region map fills reflections missing from the
  mtz with the bulk-solvent model. Without them the level sinks toward the cell mean.
- **Special positions:** PDB convention puts such atoms at occupancy 1/multiplicity. With
  `mask_occupancy='weighted'` the envelope counts the atom once at that occupancy, so it is half present on a 2-fold.
  The default `'full'` uses occupancy 1.

## Local notes
`CLAUDE.local.md` (git-ignored) holds the maintainer's run history and machine-specific notes, if present. Keep
personal paths, machine names and run logs there, never in committed files.
