# localFobs

[![tests](https://github.com/jmholton/localFobs/actions/workflows/tests.yml/badge.svg)](https://github.com/jmholton/localFobs/actions/workflows/tests.yml)

Edited electron-density maps from crystallographic data, on the absolute scale (electrons/Å³) with vacuum at 0:
- the model's own density (Fcalc, with F000) plus the observed difference density (Fo − Fc) kept near the model;
- far-away Fo − Fc features (solvent, unmodelled neighbours) squashed out, if you want;
- written as CCP4 map files and as an mtz of the map's structure factors (a "local Fobs").

Input: a refined model and its data, either a PDB-REDO entry (fetched for you) or your own refmac or phenix.refine
output. By default the output keeps the crystal's symmetry. For SampleWorks-style maps of one molecule with no
symmetry mates, ask for P1 (`p1=True`).

![How localFobs builds its map](docs/how_it_works.png)

*How it works, on one molecule of 1u7r (1.15 Å).* (a) The crystal's observed density holds the chosen molecule,
its neighbours and waters. (b) Subtracting every atom's Fcalc leaves Fo − Fc over the whole cell. (c) The envelope
is 1 inside the chosen molecule and 0 outside. (d) Multiplying by it keeps Fo − Fc only near the molecule. (e) The
molecule's own Fcalc, with F000, has nothing around it (vacuum = 0). (f) Their sum is the final map. Details are in
[How it works](#how-it-works); `docs/make_figure.py` draws the figure.

## Install (Python only, no shell scripting needed)

You need Python ≥ 3.9 with two packages, `gemmi` (crystallography) and `numpy`. Straight from GitHub:

```bash
pip install git+https://github.com/jmholton/localFobs
```

or from a copy of this folder:

```bash
pip install -e .
```

or just `pip install gemmi numpy` and run the code from this folder.

You don't need phenix or shell scripts, and CCP4 is optional, but use it if you have it.
- **Hydrogens:** PDB-REDO refines with riding hydrogens but deposits the model without them. localFobs puts them
  back using the CCP4 monomer library's residue descriptions.
  - **With CCP4:** CCP4's setup script sets `$CLIBD_MON`, and localFobs uses that library. This is the expected
    setup, and it needs no internet.
  - **Without CCP4:** the few files each entry needs are downloaded automatically from
    github.com/MonomerLibrary/monomers into `pdbredo/monomers/`: a 4 MB link list once, then a few kB per residue
    type.
  - **If a file can't be read:** if a residue's file is in the library but won't read (a network disk that hiccups),
    the read is retried. If it still fails, the run stops with an error rather than quietly leaving that residue's H
    out.
  - **H already in the model:** a model that already has H (phenix usually writes them) keeps its own.
- **Check the install:**

  ```bash
  python -m localFobs.selftest 1u7r A
  ```

  This runs basic checks and a synthetic test with a known answer, and prints PASS / FAIL / INFO lines. It needs
  internet for PDB-REDO and takes a few minutes.

## Quick start

```python
import localFobs

res = localFobs.run('1u7r')                        # the whole crystal, its own space group
res = localFobs.run('1u7r', chain='A', p1=True)    # one molecule, no symmetry mates, P1 (for SampleWorks)
res = localFobs.run(cif='model_001.pdb', mtz='model_001.mtz')   # phenix.refine output

final = res['maps']['final']                       # numpy float array (nu, nv, nw), axes along a, b, c, e/Å³
print(res['files'])                                # what was written to ./localFobs_out/
```

The same from the command line:

```bash
python -m localFobs 1u7r --chain A --p1
```
```bash
python -m localFobs --cif model_001.pdb --mtz model_001.mtz
```

`python -m localFobs -h` lists every option.

## Coming from the END/RAPID pipeline

| before | localFobs |
|---|---|
| fetch .cif and .mtz from PDB-REDO | done for you (`pdbredo/<id>/`) |
| `phenix.refine` to make an .eff, then `END_RAPID.com` for an absolute-scale map | Fobs put on the absolute Fcalc scale directly from the refinement program's own model Fcalc; no refinement run |
| `mapmask ... border 10` | `box_margin=10` (the default) also writes `*_box.ccp4` around the selection |
| `phenix.map_box ... selection=... selection_radius=10 mask_atoms=True` | `chain='X', p1=True`; the envelope removes everything that is not this molecule: solvent, neighbours, symmetry mates |
| file names `<pdb_ID>_<Resolution>A` | `<id>[_<chain>][_P1]_<resolution>A_final.ccp4` |

What changes in the map:
- **END 2FoFc:** keeps the solvent and the neighbouring molecules within the 10 Å radius.
- **localFobs:** keeps only the selected atoms' density: their Fcalc plus the observed difference density close to
  them.

## Options

All are keyword arguments of `localFobs.run` and options of the command line (`waters` → `--waters`, and so on).

**Input**

| option | default | what it does |
|---|---|---|
| `pdb_id` | — | fetch `<id>_final.cif` and `.mtz` from PDB-REDO |
| `cif`, `mtz` | — | your own files instead: model as mmCIF or PDB; mtz from refmac / PDB-REDO or phenix.refine |
| `fobs_label`, `sigf_label` | found | Fobs and its sigma. Tried in order: FP, F-obs-filtered (phenix), F-obs, FOBS, F |
| `fcalc_label`, `phicalc_label` | found | the refinement program's total model (atoms + bulk solvent, on the Fobs scale): FC_ALL / PHIC_ALL (refmac), F-model / PHIF-model (phenix). Used for the absolute scale. If the mtz has none, the scale is fitted to Fobs itself |
| `free_label`, `free_value` | found | free flags (FREE, R-free-flags, FreeR_flag) and the value of the free set (0 for 0..N−1 flags, else the less common of two values) |

**What to keep**

| option | default | what it does |
|---|---|---|
| `chain` | every chain | `'A'`, `'A,B'`; `'chain A'` from the spreadsheet also works |
| `p1` | `False` | `False`: the whole crystal, every symmetry copy, in the crystal's space group. `True`: one copy of the selection only, in P1 |
| `waters` | `'none'` | `'chain'`: the waters filed under the chains; `'all'`: every water; `'near'`: every water (from any symmetry copy) within `water_dist` Å |
| `water_dist` | `3.5` | distance for `waters='near'` |
| `ligands` | `True` | keep the non-protein residues filed under the chains (`--no-ligands` to drop them) |
| `region` | `'molecule'` | `'solvent'`: the inverse. Everything outside the selection's envelope: the observed density minus the selected atoms (see "The solvent region" below). Not with `p1=True` |

**Editing**

| option | default | what it does |
|---|---|---|
| `squash` | `True` | keep Fo − Fc only inside the envelope; `False` (`--no-squash`) keeps all of it, far-away features included |
| `fofc_scale` | `1.0` | multiplies the kept Fo − Fc |
| `fcalc_scale` | `1.0` | multiplies the added-back density |
| `free` | `'exclude'` | leave the free-set reflections out of Fo − Fc (`'include'` to use them) |

**Envelope** (the weight on Fo − Fc; see "How it works")

| option | default | what it does |
|---|---|---|
| `envelope` | `'fast'` | `'fast'`: smooth pseudo-atoms in the style of Tc_maskify (seconds). `'probe'`: the solvent-excluded surface with the probe rolled, which also fills crevices narrower than the probe (minutes on a big cell) |
| `probe` | `1.1` | solvent probe radius, Å (as in bulk-solvent masks) |
| `shrink` | `0.9` | shrink radius, Å. A lone atom's envelope ends near vdW + probe − shrink (1.9 Å for carbon) |
| `mask_b_add` | `0` | Å² added to every atom's B for the envelope: a softer, wider edge |
| `mask_hydrogens` | `False` | include H atoms in the envelope (bulk-solvent masks leave them out) |
| `mask_lo`, `mask_hi` | `0`, `1` | weight = clip((P − lo)/(hi − lo), 0, 1); the defaults use the probability P itself |
| `mask_occupancy` | `'full'` | `'full'`: every atom counts as if at occupancy 1, so every alternate conformer and every partial or zero-occupancy atom is inside. `'weighted'`: the modelled occupancies, with altlocs as mutually exclusive alternatives. The added-back Fcalc keeps the real occupancies either way |

**Added-back density** (default: Fcalc of the selected atoms of the refined model)

| option | default | what it does |
|---|---|---|
| `addback_model` | — | add back the Fcalc of this coordinate file instead (same cell). The envelope then follows its atoms |
| `addback_map` | — | add back this CCP4 map instead. It must have vacuum at 0 (e.g. an Fcalc map from coordinates) and the same cell. With `region='solvent'` it replaces the solvent model (a solvent map on the absolute scale, e.g. from MD) |
| `fcalc_dmin` | data d_min | resolution of the added-back Fcalc |

**Output**

| option | default | what it does |
|---|---|---|
| `outdir` | `localFobs_out` | where everything goes |
| `box_margin` | `10` | also write the maps in a box this many Å around the selection (`*_box.ccp4`); `0` = whole cell only. With `p1=True` the box holds the one molecule in vacuum (see below) |
| `write_all` | `True` | also write the Fo − Fc, weight and added-back maps (`--final-only` turns this off) |
| `mtz_out` | `True` | `<prefix>_localFobs.mtz`, or give a path, or `False` (`--no-mtz`) |
| `f_out`, `sigf_out`, `phi_out`, `free_out` | `FP`, `SIGFP`, `PHIFP`, `FREE` | the output mtz's labels |
| `with_f000` | `True` | write the 0 0 0 reflection (the map's electrons) first in the mtz (`--no-f000` to leave it out) |
| `sample_rate` | `3.0` | grid spacing = d_min / sample_rate |

**Model preparation**

| option | default | what it does |
|---|---|---|
| `hydrogens` | `'auto'` | keep the H in the file; if there are none, add riding H. `'yes'` requires them, `'no'` adds none |
| `tls` | `'auto'` | add the cif's TLS to its residual B-factors when that matches the program's model Fcalc better (`'add'`, `'no'`) |
| `fc_source` | `'gemmi'` | model subtracted in Fo − Fc: our own Fcalc (default), or `'refmac'` = the mtz's model column |

To run every entry in a spreadsheet (columns `name` and `selection`, like `examples/proteins-pre.csv`), with any of
the options above:

```bash
python run_csv.py examples/proteins-pre.csv --p1
```

It writes one row per entry to `localFobs_out/results.tsv`. Failures, such as an entry missing from PDB-REDO, are
recorded there and the run continues. `--rows 0-4` runs only the first five rows.

## What you get (in `localFobs_out/`)

File names start with `<id>[_<chains>][_P1][_solvent]_<resolution>A`, e.g. `1u7r_1.15A`, `1u7r_A_P1_1.15A` or
`1u7r_solvent_1.15A`.

| file | content |
|---|---|
| `..._final.ccp4` | **the map** over one whole unit cell, e/Å³, vacuum 0: fcalc_scale × added-back density + fofc_scale × weight × (Fo − Fc) |
| `..._final_box.ccp4` | the same in a box `box_margin` Å around the selection; with `p1=True`, the one molecule in vacuum (see below) |
| `..._localFobs.mtz` | the final map's structure factors (amplitude, phase, approximate sigma, the input's free flags), complete to d_min, with F000 |
| `..._fcalc(_box).ccp4` | the added-back density alone |
| `..._fofc(_box).ccp4` | the whole-cell Fo − Fc map before the envelope |
| `..._weight(_box).ccp4` | the envelope: 1 inside, 0 far outside |
| `..._selection.cif` | the selected atoms (with H, and waters if kept) |
| `..._summary.json` | every number: columns used, scale, R factors, electron counts, envelope, vacuum level |

The maps' headers carry the crystal's space group (or P1 with `p1=True`). The whole-cell maps are periodic, so a
molecule that crosses the cell edge shows up in pieces at the faces. The `_box` maps are centred on the selection.

**The P1 box: one molecule in vacuum.** With `p1=True` the `_box` maps are not cut out of the periodic whole-cell
map.
- **Why:** molecules in a crystal interleave, so one molecule is often longer than a cell edge. That holds for 41
  of the 75 test entries, and 60 of 75 with the 10 Å margin added. A box cut from the periodic map would then hold
  the molecule's own lattice image, or cut the molecule off.
- **How it is built**, on the cell's own grid:
  - the added-back Fcalc of this one molecule, with F000, computed in a P1 cell the size of the box;
  - this molecule's envelope;
  - the measured Fo − Fc read from the crystal map at the same grid points.
- **The result:** the whole molecule, its observed difference density, and 0 everywhere else.
- **How it is written:** in the model's own frame, like `mapmask` or `phenix.map_box` with the origin kept. The
  header has the crystal cell and grid sampling, and a start index, so the box lies on top of the original
  coordinates. It may extend past one cell along an axis.
- **Reading it:** tools that read the box as given (ChimeraX, `mrcfile`, `localFobs.core.read_box_map`) see it as
  is. Tools that wrap maps into one unit cell would fold it back.

In the default symmetric mode the box is cut from the whole-cell map and shows the crystal around the selection, as
`mapmask border` does.

**The solvent region** (`region='solvent'`, `--region solvent`) is the inverse of the selection: the voxels the
model's atoms can do nothing about.
- **Weight:** 1 − the selection's envelope, with every symmetry copy. The selection is set by `chain`, `waters` and
  `ligands`, as usual. By default that is every chain with its ligands, so the ordered waters count as solvent.
  With `waters='all'` they count as model.
- **Map:** weight × (the observed density − the selected atoms). On the absolute scale, that is
  - Fo − Fc;
  - plus the atoms not selected (by default the waters);
  - plus the bulk-solvent model, the same one subtracted in Fo − Fc. Its F000 is k_sol × the solvent volume.
    Reflections missing from the mtz (such as those behind the beamstop) come from the bulk model, as the atoms'
    Fcalc does. Without the low-order terms the solvent level would sink toward the cell's mean: on 2i6h, 5 missing
    reflections lower it from 0.39 to 0.27 e/Å³.
- **Inside the selection** the map is 0.
- **Summary:** `solvent_mean` / `solvent_rms` give the density where the weight is 1.
- **Checks:** on the self-test's synthetic data (flat bulk solvent, 0.40 e/Å³), that level comes out within 0.002
  of the truth for 1u7r and 2i6h.
- **Your own solvent model:** `addback_map` replaces the atoms-not-selected + bulk part with it.

About the mtz: the map is the measured Fo − Fc only inside the envelope, so its structure factors are complete,
including reflections that were never measured. SIGFP is fofc_scale × σ(Fobs)/k of the matching input reflection,
an approximation (the envelope mixes neighbouring reflections); it is empty where nothing was measured. The free
flags are copied from the matching input reflection.

## How it works

1. **Read** the model and the data. Column labels are found automatically for refmac / PDB-REDO and phenix.refine
   files, or given by you.
2. **Rebuild the model the refinement program used.**
   - **Riding hydrogens:** PDB-REDO deposits its model without the H refmac used. A model with H keeps them.
   - **The TLS part of the B-factors:** for TLS-refined PDB-REDO entries the cif holds only the residual B / ANISOU.
     Both versions, with and without the TLS from the cif's own TLS tables, are compared with the program's model
     Fcalc, and the closer one is kept. phenix writes total B-factors, so its files are left alone.
3. **Absolute scale.** gemmi computes the model's structure factors in electrons, with crystal symmetry.
   - The program's total model Fcalc (FC_ALL or F-model) sits on the Fobs scale, so fitting
     Fcalc_total = k(h) × (F_atoms + k_sol exp(−B_sol s²/4) F_mask) over all reflections gives the scale k(h): an
     overall factor times an anisotropic Gaussian. That model is noise-free, so the fit is stable even at 2.8 Å.
   - Without a model column, k(h) and the bulk solvent are fitted to Fobs directly.
   - Fobs / k is then on the absolute scale.
4. **Unweighted Fo − Fc** coefficients (no m, no D): (Fo/k − |Fmodel|) exp(iφ_model), with Fmodel = our F_atoms +
   the bulk solvent at low resolution (used only at d > 3 Å, tapered from 5 Å). So the atoms subtracted here are
   the atoms added back. Free-set reflections are left out; unmeasured ones are zero.
5. **The Fo − Fc map** over the whole unit cell, in e/Å³, from the coefficients and every symmetry operator.
6. **The envelope**: the probability that a point is inside the selected atoms (and, by default, their symmetry
   copies), like the bulk-solvent mask of refinement programs but soft. Heavy atoms by default; vdW radii C 1.70,
   N 1.55, O 1.52, S 1.80 Å. Both methods put a lone atom's 0.5 point near vdW + probe − shrink (1.9 Å for carbon).
   - **Combining atoms (both methods).** Atom i leaves solvent 1 − p_i(x). Atoms are independent, so
     P = 1 − Π_i (1 − p_i).
   - **Occupancy (`mask_occupancy`).** By default (`'full'`) every atom counts as if at occupancy 1, so every
     alternate conformer, partial ligand and zero-occupancy atom is inside. The envelope marks the voxels the model
     could do anything about. The added-back Fcalc already carries the occupancies, so weighting the Fo − Fc by
     occupancy as well would count them twice.
   - **`'weighted'` instead uses the modelled occupancies.** Atom i is present with probability occ_i. Alternate
     conformers are not independent, since only one is there at a time, and an atom with no altloc is in all of
     them. So P_L is computed for each altloc letter L (shared atoms + L's atoms), and the letters are mixed by
     their local occupancy Q_L: P = Σ_L Q_L P_L + (1 − Σ_L Q_L) P_shared. Atoms with no altloc but partial occupancy
     (a partial ligand) are one more such set. A ligand at occupancy 0.6 then gets weight 0.6.
   - **`envelope='fast'` (default)**, the recipe of J. Holton's Tc_maskify. Each atom's solvent is
     exp(−w_i ρ_i(x)), where ρ_i is a smooth pseudo-atom (technetium's form factor) at B = B₀ + the atom's B.
     B₀ makes a B = 0 atom leave 1 % solvent at its centre, as Tc_maskify did; w_i puts the 0.5 point at
     vdW + probe − shrink. The log-solvent is then a sum of atom densities, which gemmi computes in C++ in seconds.
     Mobile atoms get a softer, wider edge. No probe is rolled: a gap fills as far as its neighbours' tails add up.
   - **`envelope='probe'`**, the solvent-excluded surface made probabilistic. Each atom is a sphere of radius
     vdW + probe, the region a solvent probe's centre cannot enter. Its position is Gaussian with σ² = B/8π² per
     axis, so p_i is the sphere blurred by that Gaussian (an exact formula). Then the probe rolls back: solvent = the
     maximum of (1 − P) within the shrink radius of each point, and envelope = 1 − solvent. Crevices too narrow for
     the probe stay inside the envelope. This takes minutes on a big cell.
   - **How they differ.** On 1u7r and 2i6h the two correlate at 0.97–0.99. In the edge band (weight 0.05–0.95)
     they differ by 0.10 on average. The probe envelope is fuller between molecules: its mean weight over the
     crystal is 0.03–0.04 higher.
7. **The added-back density:** the Fcalc of the selected atoms with F000 (so vacuum is 0), to the data resolution,
   with every symmetry copy (or one copy with `p1=True`). Or another model's Fcalc, or your own vacuum-0 map.
8. **Final map** = fcalc_scale × added-back density + fofc_scale × envelope × (Fo − Fc). With `squash=False` the
   envelope is 1 everywhere. With `region='solvent'`, the final map is (1 − envelope) × (fcalc_scale × solvent model
   + fofc_scale × (Fo − Fc)), where the solvent model is the atoms not selected + the bulk solvent.
9. **Output:** the CCP4 maps, then the mtz from the final map's Fourier transform.

## Things to know

- **Hydrogens.** Without H, the model added back lacks about 13 % of the electrons that refmac's model had (1u7r:
  1330 H on 1232 heavy atoms). Ligands the monomer library doesn't know get no H; the summary names them.
- **TLS.** For many PDB-REDO entries the cif's B-factors are the TLS residuals only. Read as they are, the atoms are
  too sharp: 2df6 disagrees with refmac's model by R 0.22 and 20° in phase. With the TLS added it is 0.04. The
  summary's `scale.tls_used` says which version was kept.
- **When our Fcalc and the program's disagree.** `scale.R_fit` in the summary compares the two at d ≤ 3 Å. It is
  0.02–0.05 for most PDB-REDO entries; the program warns above 0.06. A high value means something in the model file
  doesn't match what the refinement program used, so treat that entry's map with more care.
- **PDB-REDO's FC_ALL is damped at the highest resolution.** For 1u7r at 1.15 Å, |FC_ALL| falls 14 % below the
  model's own Fcalc in the last shell, while Fo does not. We don't know why. That is why the default subtracts our
  own atoms' Fcalc: the subtracted atoms and the added-back atoms are then identical.
- **Vacuum.** Outside the envelope the final map is only the added-back Fcalc's tails and its resolution ripple.
  For 1u7r the mean there is 0.0001 e/Å³ and the rms 0.011. The summary reports both (`vacuum_mean`,
  `vacuum_rms`).
- **The envelope assumes the model accounts for the density.** Density outside it, such as an unmodelled side chain
  or conformer, is mostly removed. In the self-test's synthetic case (1u7r, 5 % of side chains deleted), model +
  the whole Fo − Fc brings back 38 % of their density, and the default envelope keeps 14 % (weight 0.34 there;
  the probe envelope keeps 13 %, weight 0.30).
  To let such density show, widen the envelope (larger `probe` − `shrink`, or `mask_b_add`), or turn `squash` off.
  The removed density is not lost: it is in the solvent-region map (`region='solvent'`).
- **What "observed" means here.** Inside the envelope, the final map is the observed density with everything else
  removed: other molecules and bulk solvent. Outside it, only the selection's own Fcalc tails remain.

## Tests

- `python -m pytest -m "not network"`: tests that need no internet. They build a small synthetic crystal with a known
  answer (`tests/synth.py`) and check the maths, the envelope (including altlocs, partial occupancy and crevices),
  the scale, the symmetric and P1 runs, the vacuum-0 box, the solvent region, phenix.refine labels, data without a
  model column, the mtz, and the command line.
- `python -m localFobs.selftest 1u7r A`: a check on a real PDB-REDO entry (needs internet). Its synthetic test
  includes the solvent region against a known bulk solvent.
- Both run on GitHub Actions for every push: Linux, macOS and Windows, Python 3.9-3.13.
- Results on real data (75 PDB-REDO entries and more): `TESTED.md`.

## License

MIT (see `LICENSE`).
