# Tests (2-6 Dec 2026)

## Version 0.5.1 (5 Dec): a monomer file that fails to read is an error

- **What changed:** if a residue's monomer file is in the library but can't be read, the read is now retried
  (`read_monomers`). If it still fails, the run stops. In 0.5.0 that residue just got no riding H.
- **Offline suite:** 34 tests pass. The new test fakes a read that fails once (it is retried) and one that always
  fails (an error). A residue with no file at all is still left out quietly.
- **CCP4 library:** CCP4 9's monomer library adds the same 3463 riding H to 6cyh as the downloaded files did
  [measured].
- **Cluster re-run (5-6 Dec), with CCP4's library instead of downloaded files:**
  - The 75 entries ran 75/75 in both P1 and symmetric mode. Every number matches 0.5.0 exactly: riding H, R, R_fit,
    electrons, weight, squashed Fo-Fc, vacuum level and map maximum (maximum difference 0) [measured].
  - The battery under python 3.11 / gemmi 0.7.5: 195 tasks, 0 errors. The summary is the same as 0.5.0's [measured]:
    - the only failing check is still 9mzb's low recovery;
    - 60 P1 box checks pass;
    - the solvent levels are the same;
    - the 2q3g envelope_soft vacuum level is still 0.0146.
  - The battery under python 3.9 / gemmi 0.7.3: 195 tasks, 0 errors. All 312 numbers it shares with python 3.11
    are equal [measured].
  - The runs were slow: P1 median 361 s per entry, against 25 s in 0.5.0. The cause is the cluster, not this
    version. After a reboot, only two nodes were taking jobs, and every process on them was waiting on the network
    file system: python using 0-7 min of CPU over 20-80 min, and the same for unrelated CCP4 jobs on those nodes [measured].

## Version 0.5.0 (4 Dec): full-occupancy envelope, and the solvent region

- `mask_occupancy='full'` (new default) builds the envelope as if every atom were at occupancy 1: all conformers,
  partial and zero-occupancy atoms. `'weighted'` is the 0.4 behaviour.
- `region='solvent'` is the inverse: (1 − envelope) × (observed density − the selected atoms).

Local checks [measured]:
- **Offline suite:** 33 tests pass. New tests:
  - the full-occupancy envelope equals the same atoms written at occupancy 1;
  - the solvent region on the synthetic crystal: level 0.4 e/Å³ (its bulk), zero inside the selection, and the
    waters left out of the selection stay in it.
- **Self-test, 1u7r:** ALL PASSED. Its synthetic test now also checks the solvent region against its truth.
- **Full vs weighted envelope** (whole crystal; `tests_local/check_v050.py`):

  | | altloc atoms | partial, no altloc | mean weight, full / weighted | points where full − weighted > 0.05 | largest difference |
  |---|---|---|---|---|---|
  | 1u7r | 30 | 28 | 0.689 / 0.678 | 5.9 % | 0.62 |
  | 2i6h | 609 | 2 | 0.596 / 0.576 | 10.0 % | 0.66 |

- **Synthetic test, full vs weighted occupancy:**
  - 1u7r: the same (err ratio 0.705 / 0.704, recovered 0.142 / 0.142).
  - 2i6h: err ratio 0.674 / 0.665, recovered 0.109 / 0.102, weight at the deleted atoms 0.30 / 0.26. The fuller
    envelope keeps a little more of both signal and noise.
- **Solvent region, synthetic (truth: flat bulk 0.40 e/Å³, B 50):**

  | | level where the weight is 1, ours / truth | correlation with the truth | rms error / rms truth |
  |---|---|---|---|
  | 1u7r | 0.397 / 0.400 | 0.949 | 0.25 |
  | 2i6h | 0.399 / 0.400 | 0.978 | 0.16 |

  The truth includes every reflection to d_min. The bulk model has to fill the reflections the mtz lacks: 2i6h
  lacks 5 low-resolution ones. Before that fill, the real 2i6h level was 0.27 e/Å³; with it, 0.39 (k_sol 0.396).
- **Solvent region, real data:** the level where the weight is 1:
  - 1u7r: 0.431 ± 0.061 e/Å³ (k_sol 0.455), on 3.2 % of the cell;
  - 2i6h: 0.390 ± 0.058 (k_sol 0.396), on 14.5 % of the cell.

  With waters in the selection (`waters='all'`), these are 0.425 and 0.391.
Cluster re-run with 0.5.0 [measured]:
- **The 75 entries:** 75/75 in P1 and 75/75 with symmetry. R, R_free, R_fit and the electron counts are
  identical to 0.4.0 in both modes. The envelope is wider:
  - mean weight +0.002 in P1 and +0.011 with symmetry (median); at most +0.07 (7avg, 7p6m, 5sop: alternate
    conformers);
  - Fo-Fc kept: +12 e per entry in P1, +60 e with symmetry (medians; up to +125 and +1067).
  - Vacuum level unchanged: |mean| ≤ 0.0006 e/Å³.
- **Battery:** 195 tasks under each of two pythons (3.11 / gemmi 0.7.5 / numpy 2.4; 3.9 / gemmi 0.7.3 /
  numpy 1.26), with no errors. The two agree on all 312 numbers compared.
  - **Synthetic tests:** as in 0.4 except for 9mzb's low recovery (as before). The err ratio is 0.618-0.874 and
    the weight at the deleted atoms 0.32-0.58 (0.4: 0.31-0.58).
  - **Box checks:** the P1 box checks pass on all 60, and the box checks on all 75 entries.
  - **Solvent region, synthetic (12 entries):** the level is within 0.002 of the truth, with correlation
    0.91-0.999.
  - **Solvent region, real data:** the level where the weight is 1:

    | | solvent level | with `waters='all'` | k_sol |
    |---|---|---|---|
    | 1u7r | 0.431 ± 0.061 | 0.425 ± 0.056 | 0.455 |
    | 2q3g | 0.418 ± 0.076 | 0.402 ± 0.059 | 0.393 |
    | 3t94 | 0.401 ± 0.053 | 0.403 ± 0.052 | 0.409 |
    | 5sop | 0.352 ± 0.089 | 0.358 ± 0.083 | 0.371 |

  - **Over threshold (one value):** the vacuum level of 2q3g with the soft envelope (probe 1.4, shrink 0.6,
    B + 20) and symmetry: 0.015 e/Å³ (0.4: 0.003). There the envelope covers 90 % of the cell. What is left
    below 0.001 is small pockets between copies that still hold the tails of nearby atoms [inferred].
- **First attempt:** the cluster's file system gave I/O errors during the first attempt.
  - 3 rows and 2 battery tasks failed. These were re-run.
  - Twice, a standard residue's monomer file (ASN, PHE) failed to read. The run went on without those riding H
    and noted "not in the library": 73-80 fewer H, R_work +0.001. The re-runs are the numbers above.
  - Times from that attempt are not meaningful: the same rows took 3-10 s when re-run.

## Version 0.4.0 (4 Dec): a fast default envelope

The default envelope is now `envelope='fast'`, the recipe of Tc_maskify. Each atom's solvent is
exp(−w ρ_Tc(x; B₀ + B)): gemmi puts the pseudo-atoms on the grid, and there is no dilation. B₀ gives 1 % solvent at
the centre of a B = 0 atom, and w puts the 0.5 point at vdW + probe − shrink. Occupancy, altloc and symmetry are
handled as in the probe envelope (shared code). The 0.3 envelope stays as `envelope='probe'`.

Speed and memory, one cluster node, whole runs [measured]:

| entry | mode | 0.3 | 0.3.1 (probe) | 0.4.0 (fast) |
|---|---|---|---|---|
| 3t94 E | P1 + box | 3610 s, 12.9 GB | 186 s, 7.9 GB | 23 s, 1.5 GB |
| 3t94 E | symmetric | 2531 s, 15.8 GB | 290 s, 9.2 GB | 25 s, 1.3 GB |
| 6rp1 C | P1 + box | 3356 s, 17.4 GB | 186 s, 10.4 GB | 22 s, 1.6 GB |
| 3h87 C | P1 + box | 1664 s, 8.1 GB | 86 s, 4.7 GB | 11 s, 0.8 GB |
| 3dt2 A | P1 + box | - | 174 s, 3.8 GB | 12 s, 0.8 GB |
| 2i6h B | P1 + box | 518 s, 2.0 GB | 45 s, 1.3 GB | 4 s, 0.3 GB |
| 2i6h B | symmetric | 412 s, 3.4 GB | 50 s, 1.5 GB | 4 s, 0.2 GB |

Fast vs probe envelope, local [measured]:

| | 1u7r sym | 1u7r P1 | 2i6h sym | 2i6h P1 |
|---|---|---|---|---|
| envelope time, fast / probe | 1.9 / 10.1 s | 1.5 / 7.3 s | 1.8 / 45.7 s | 0.6 / 21.7 s |
| mean weight, fast / probe | 0.678 / 0.716 | 0.173 / 0.176 | 0.576 / 0.608 | 0.072 / 0.074 |
| correlation | 0.966 | 0.990 | 0.981 | 0.992 |
| mean abs. difference in the edge band (0.05-0.95) | 0.104 | 0.102 | 0.099 | 0.094 |
| fast - probe in the edge band, 5 / 50 / 95 % | -0.27 / -0.01 / 0.16 | -0.23 / 0.04 / 0.18 | -0.26 / 0.01 / 0.15 | -0.22 / 0.03 / 0.15 |

The probe envelope fills crevices narrower than the probe, between molecules too. That is where the fast one is
lower, by at most 0.5.

Synthetic truth test, P1, free set included [measured]:

| | err ratio | slope | weight at deleted | recovered (unmasked) |
|---|---|---|---|---|
| 1u7r fast | 0.704 | 0.965 | 0.34 | 0.142 (0.381) |
| 1u7r probe | 0.707 | 0.965 | 0.30 | 0.129 (0.381) |
| 2i6h fast | 0.665 | 0.980 | 0.26 | 0.102 (0.364) |
| 2i6h probe | 0.666 | 0.981 | 0.20 | 0.079 (0.364) |

Other checks:
- **Self-test, 1u7r:** ALL PASSED in 59 s. Its new lone-carbon checks compare the fast envelope with its formula at
  0, 1.85 and 2.96 A; the difference is 0.0000.
- **Offline suite:** 29 tests in 8.5 s. The altloc, partial-occupancy, symmetry and special-position tests now run
  with both methods. New: the fast envelope's 0.5 point is at 1.9 A for B 0, 20 and 80, and 1 % solvent sits at a
  B = 0 centre.
- **GitHub Actions:** all 10 jobs passed (Linux, macOS, Windows; Python 3.9-3.13; the 1u7r self-test).

Re-run with 0.4.0 on the cluster, compared with the same runs under 0.3 (probe envelope) [measured]:
- **The 75 entries:** 75/75 ran in each mode, as with 0.3.
  - R_work, R_free, R_fit, the electrons in the selection and the electrons added back are identical to 0.3. These
    don't depend on the envelope.
  - Mean weight: P1 median 0.069 (0.3: 0.070); symmetric 0.505 (0.3: 0.515). The per-entry change is −0.04 to
    +0.04.
  - Vacuum: mean |mean| ≤ 0.0007 e/Å³. The rms is slightly lower than with 0.3 on every entry: P1 median 0.0041
    (0.3: 0.0044), symmetric 0.0102 (0.0114).
  - Time per entry, P1: median 36 s (0.3: 51 s), total 98 min (128 min). Symmetric: median 51 s (129 s), total
    149 min (250 min). The slowest are 4gmu in P1 at 601 s and 2yl0 symmetric at 552 s; under 0.3 the slowest
    took 774 s and 929 s.
- **The battery:** 183 tasks (179 + the `envelope_probe` option on 4 entries) under each of two pythons, 0 errors,
  276 numbers identical between the two.
  - 92 option runs: all finite, electrons added back within 0.0003, vacuum |mean| ≤ 0.0031.
  - P1 box checks: all pass, both the 60 in the self-test runs and those on all 75 spreadsheet entries, as with 0.3.
  - Grid sample rate 3 vs 4: unchanged (0.055-0.066).
  - The only failing check is still 9mzb's low recovery by the whole Fo − Fc (0.038). It fails the same way with
    0.3, because that entry's Fo − Fc holds almost none of the deleted side chains.
- **Synthetic truth test, 12 entries,** fast (0.4.0) vs probe (0.3), default settings with the free set included:

  | | err ratio | weight at deleted | recovered |
  |---|---|---|---|
  | 11 entries (all but 9mzb) | 0.615-0.721 vs 0.604-0.728; per entry −0.008 to +0.011 | 0.31-0.58 vs 0.26-0.57 | 0.116-0.253 vs 0.100-0.252 |
  | 9mzb | 0.874 vs 0.821 | 0.46 vs 0.30 | 0.030 vs 0.028 |

  - The fast envelope sits wider at the deleted atoms and brings back as much or more of them on every entry.
  - On 9mzb that extra width only keeps noise.
  - With the free set excluded, the numbers move the same way.
  - The wide setting (probe 1.4, shrink 0.6, B + 20) widens the fast envelope more than the probe one: weight
    0.65-0.80 (0.50-0.72); recovered +0.01 to +0.06; err ratio +0.006 to +0.020 on the 11 entries and +0.06 on
    9mzb.

## Version 0.3.1 (3 Dec): faster envelope, same numbers

Changes, all in the envelope:
- **The dilation is evaluated only at the output grid points.** On a coarse grid the envelope is built on a finer
  one; 0.3 dilated every fine point and then kept one in 8.
- **It works on cache-sized tiles of a padded copy, using strided views instead of `np.roll`.** It skips tiles
  whose neighbourhood is flat (spread < 1e-12): vacuum, or deep inside the molecule.
- **Symmetric mode sums over the operators instead of expanding the atoms.** Every grid the envelope is built from
  is a sum over atoms, so the model's own atoms are accumulated and gemmi sums the grid over the symmetry
  operators. An atom on a special position is weighted by its distinct copies / operators.
- Whole-grid arithmetic is done in place, and the atom accumulation is cheaper (squared distances, shared
  exponentials).

Same results [measured]:
- **Envelope against 0.3, on 1u7r and 2i6h:** with no symmetry (P1 runs, all mask options) the largest difference
  is 1e-15. In symmetric mode it is 1.8e-7, from gemmi's single-precision symmetry sum.
- **Self-test, 1u7r:** ALL PASSED with the same numbers as 0.3.
- **Offline suite:** 24 tests, including three new ones:
  - the tiled, strided dilation equals the whole-grid dilation done with rolls, bit for bit;
  - the symmetric envelope equals the one from all copies written out in P1 (to 1e-5);
  - an atom on a 2-fold axis counts once.

Time and peak memory, one cluster node, 0.3 vs 0.3.1 [measured]:

| entry | mode | 0.3 | 0.3.1 |
|---|---|---|---|
| 3t94 E | P1 + box | 3610 s, 12.9 GB | 186 s, 7.9 GB |
| 3t94 E | symmetric | 2531 s, 15.8 GB | 290 s, 9.2 GB |
| 6rp1 C | P1 + box | 3356 s, 17.4 GB | 186 s, 10.4 GB |
| 3h87 C | P1 + box | 1664 s, 8.1 GB | 86 s, 4.7 GB |
| 2i6h B | P1 + box | 518 s, 2.0 GB | 45 s, 1.3 GB |
| 2i6h B | symmetric | 412 s, 3.4 GB | 50 s, 1.5 GB |

3dt2 A takes 174 s (P1) and 126 s (symmetric) with 0.3.1. The 0.3 battery results below carry over, because the
maps differ by at most 1.8e-7 in the weight [inferred; the battery was not re-run].

## Version 0.3 (3 Dec)

**Offline test suite** (`tests/`, also on GitHub Actions): 21 tests on a synthetic crystal, all pass (plus one
network test that runs the self-test on 1u7r). Among them is the "one molecule in P1, cut out a vacuum = 0 box" use,
with a box wider than the cell: the box holds every atom, has no density at the positions of the molecule's lattice
images, is at 0 where the envelope is ~0, and its Fcalc holds one molecule's electrons.

**The P1 box is now non-periodic.** Up to 0.2 the box was cut out of the whole-cell P1 map. A molecule plus a 10 A
margin is wider than the cell in 60 of the 75 spreadsheet entries, so those boxes wrapped around and contained the
molecule's periodic images (and, with a cut to one cell, lost atoms off the edge). In 0.3 the box maps are computed
for the one copy in a vacuum box of their own: Fcalc and envelope from the atoms, Fo-Fc read from the crystal map
modulo the cell. The box is written in the model's frame (crystal cell, start index), so it overlays the coordinates.

Changes in 0.3:
- crystal symmetry by default, with P1 / one molecule an option;
- the solvent-excluded envelope (probe / shrink) replaces the Tc and "surface" masks;
- phenix.refine input, with settable input labels, and a fallback scale when there is no model column;
- an mtz output with settable labels and F000;
- squash on/off, and fcalc / fofc scale factors;
- add-back from another model or from a vacuum-0 map.

**Self-test, 1u7r A**: ALL PASSED.
- Default (symmetric) mode:
  - the Fo-Fc and final maps have the crystal symmetry (max deviation 0);
  - vacuum mean 0.0000 e/A^3;
  - the added-back map holds 4 copies of the selection to 3e-4;
  - the mtz F000 equals the final map's electrons, and the map rebuilt from the mtz correlates 1.0000 with the final
    map.
- P1 mode: the final map has no crystal symmetry, and its Fcalc integrates to one copy's electrons (3e-4).
- P1 box (1.67 x 1.17 x 0.93 cells): written in the model frame; every atom inside; Fcalc at the 668 lattice-image
  atom positions inside the box is 0.002 of that at the atoms; vacuum 0.0000; the box's Fcalc integrates to one
  molecule's electrons (3e-4).
- Lone carbon, B 20: the envelope matches the analytic profile to 1e-4 with probe = shrink = 0. With probe 1.1 and
  shrink 0.9 it is within 0.015 of p(d + 0.9; 1.7 + 1.1), since the dilation uses interpolated points on spheres,
  on a grid of 0.45 A or finer. The first version, which took the maximum over grid points, was 0.10 off at the edge
  on a 0.38 A grid; on 9mzb's coarse grid the interpolated version was still 0.107 off before the fine grid.
- Synthetic case: scale exact; map error inside the envelope 0.71-0.72 of the model's; slope 0.96. Deleted side
  chains: 0.36-0.38 come back unmasked, 0.12-0.13 with the default envelope (weight 0.30 there).

**Option matrix**: 15 cases, all ran with finite maps.
- Inputs: a phenix.refine output (a 1aho re-refinement, PDB and mmCIF model; its 4690 H were kept, and it has 22
  altloc letters A-V) and PDB-REDO 1u7r.
- Columns were found automatically: F-obs-filtered / SIGF-obs-filtered / F-model / PHIF-model / R-free-flags
  (phenix), FP / SIGFP / FC_ALL / PHIC_ALL / FREE (PDB-REDO).
- Every option was run once:
  - P1 one chain;
  - no squash;
  - scale factors (0.5 x Fcalc halves the vacuum rms: 0.0093 vs 0.0186);
  - soft envelope (probe 1.4, shrink 0.6, B+20, H included);
  - no probe/shrink;
  - waters all;
  - an mtz with Fobs only (fallback scale: R 0.159 against 0.145 with the F-model scale);
  - labels given (F-obs instead of F-obs-filtered);
  - output labels (F / SIGF / PHI / FreeR_flag, no F000);
  - add-back of a map (the default run's own Fcalc map: identical result);
  - add-back of another model file.
- Vacuum mean 0.0000-0.0004 e/A^3 in every squashed case.
- The 1aho run's R against our model (0.145 / 0.158) is above phenix's own (0.092 / 0.108). That run was refined
  with a non-standard bulk-solvent model, which a flat bulk mask cannot reproduce.
- Time: 10-110 s per case. The many-altloc 1aho model with mask_b_add 20 took 314 s, because the envelope loops over
  every altloc letter.

**On a Linux cluster node** (python 3.11, gemmi 0.7.5, numpy 2.4, no CCP4 library): the self-test gave ALL PASSED,
with the same numbers as on the laptop.

**The 75 spreadsheet entries with 0.3**, symmetric and P1 (python 3.11):
- 75/75 ran in each mode;
- R ours equals the 0.1 table below to 1e-4 (the envelope changes only the Fo-Fc weight);
- vacuum mean 0.0000 e/A^3 in every entry; vacuum rms 0.0044 (P1) and 0.0114 (symmetric) e/A^3, median;
- time: median 51-79 s, at most 774-830 s.

**Cluster battery with 0.3**: 179 tasks under each of two environments (python 3.11.15 + gemmi 0.7.5 + numpy 2.4.6;
python 3.9.23 + gemmi 0.7.3 + numpy 1.26.4), no errors, and all 264 compared numbers identical between the two.
- **P1 box on all 75 entries**: every check passes (model frame, every atom inside, vacuum, one molecule's
  electrons). 61 boxes are wider than the cell in at least one direction (60 from the atoms + margin; one more after
  rounding the box up to an FFT-friendly size), and 51 contain lattice-image atom
  positions; the Fcalc at those positions is at most 0.0067 of that at the atoms.
- **Synthetic test, 12 entries** (three envelopes: default with the free set excluded or included, and wide = probe
  1.4 shrink 0.6 B+20):
  - scale recovered exactly;
  - map error inside the envelope 0.60-0.83 of the model's (wide 0.62-0.92);
  - slope 0.94-1.01;
  - deleted side chains: weight there 0.26-0.57 (wide 0.50-0.72); brought back 0.03-0.25 (wide 0.04-0.31), against
    0.04-0.42 with the whole Fo-Fc.
  - The self-test checks pass on all 12, the lone-atom envelope and the P1 box included. The one failing check is
    9mzb's again: the whole Fo-Fc brings back only 0.03-0.04 of the deleted density (see 0.1 below; not explained).
- **Options, 22 x 4 entries**: all finite; the added-back map holds n_ops copies of the selection to 3e-4; vacuum
  |mean| at most 0.0024 e/A^3.
- **Grid** sample_rate 3 vs 4: 5.5-6.6 %, the same as for Fcalc alone (interpolation), as in 0.1.
- **Time** (0.3; see 0.3.1 above for the faster envelope): slower than 0.1, because the envelope is built on a
  0.45 A grid. The box task took a median 448 s and at
  most 5431 s; the largest entry, 3t94 (a 14,305-H chain in a big cell), took 1.9-2.6 h per option and 5 h for the
  synthetic test.

## Version 0.2

**Version 0.2 (3 Dec):** the mask is now the surface probability (van der Waals spheres blurred by each atom's B,
weighted by occupancy). It was checked locally: the self-test on 1u7r passes, and the synthetic case was run with
each mask option on 1u7r and 5jud (table below). The cluster battery and the 75-entry run below are from version 0.1,
which had the Tc_maskify mask (tc_b 50, weight stretched 0.1-0.9). The mask changes only the weight on Fo-Fc, so
the scale, R and electron-count results carry over.

Version 0.1's mask also counted the atoms without altlocs as one more conformer in entries that have altlocs: numpy
turns gemmi's no-altloc '\0' into ''. That made the weight too high around alternate conformers. Fixed in 0.2, for
`mask='tc'` too.

| synthetic case (5 % of side chains deleted) | 1u7r: weight at deleted / recovered | 5jud: weight / recovered |
|---|---|---|
| no mask (model + whole Fo-Fc) | - / 0.38 | - / 0.33 |
| surface (default) | 0.15 / 0.07 | 0.25 / 0.08 |
| surface, mask_pad 0.5 | 0.31 / 0.14 | 0.48 / 0.16 |
| surface, mask_pad 1.0 | 0.55 / 0.23 | 0.74 / 0.24 |
| tc, tc_b 50 | 0.28 / 0.12 | 0.44 / 0.15 |
| tc, tc_b 100 | 0.77 / 0.32 | 0.86 / 0.29 |

The synthetic case is run without H, so its surface mask is tighter than in a normal run, which adds riding H.

## Self-test (`python -m localFobs.selftest <id> <chain>`)

Checks on a real entry:
- symmetry expansion round trip, F -> map -> F (exact to 3e-7 in P 21 21 21, P 31 2 1, P 61, P 41, I 4);
- the expanded Fo-Fc has the crystal symmetry, and the final map does not;
- a lone carbon atom's mask matches the analytic inside-probability at its centre, 1.5 A and 3 A (to 1e-4);
- riding H were added;
- the molecule's Fcalc integrates to its electrons;
- every map is finite, and the boxed map was written.

Synthetic truth test:
- truth = the entry's protein; data = |Fcalc(truth) + bulk| times a known anisotropic scale;
- "refined" model = the truth shaken 0.25 A rms with 5 % of its side chains deleted;
- localFobs must recover the scale exactly, move the map toward the truth inside the mask, and keep the absolute scale (slope 1).

## Cluster battery (version 0.1): 72 tasks under each of two environments, all ran
- python 3.11.15 + gemmi 0.7.5 + numpy 2.4.6;
- python 3.9.23 + gemmi 0.7.3 + numpy 1.26.4;
- no CCP4 monomer library: the needed residue files were fetched on demand, 5 MB for all 75 entries;
- the two environments gave identical numbers.

Synthetic test on 12 entries (0.89-2.8 A; P1, P 21 21 21, P 21 3, P 41, P 31 2 1, P 61, P 63, P 63 2 2, P 65 2 2, C 2, I 4, P 42 21 2):
- **Scale:** recovered exactly (k_fit / k_true = 1.0000).
- **Map error** inside the mask: 0.60-0.75 of the model's alone.
- **Absolute-scale slope:** 0.95-1.01.
- **Deleted side chains:** model + the whole Fo-Fc brings back 0.35-0.42 of their density. After the default mask (tc_b 50) it is 0.07-0.28, because the mask weight at those atoms is only 0.14-0.63. At tc_b 100 it is 0.22-0.37. The deletion (1.6-2.1 % of the electrons) is larger than in any real test chain but one: 61 of the 75 have no truncated side chain, and only 3t94 E lacks more than 1.1 % (3.1 %). The density is nearly complete too. Within 5 Å of the molecule, the default mask removes 29 % (median) of the significant positive Fo-Fc but about as much negative. The unpaired excess is 0.31 % of the molecule's electrons, all of it 2.4 Å or more from the protein, where unmodelled waters also sit.
- **Exception:** 9mzb (2.8 A, median B 98) brings back only 0.04, unmasked too, although the scale, map-error and slope checks pass. Not explained.

Option matrix, 14 options x 4 entries (1u7r, 2q3g with 3 altlocs, 3t94 chain E, 5sop with a ligand missing from the library):
- every map is finite;
- the Fcalc map integrates to the molecule's electrons;
- waters `chain` / `near` and `ligands` add what they should;
- `hydrogens=no` gives 0 H, the rest give the full H count;
- `box_margin=0` drops the boxed files.

Grid convergence, sample_rate 3 vs 4 at the molecule's atoms: 5-7 % relative difference, the same as for the molecule's Fcalc alone. So it is trilinear interpolation on the coarser grid, not the method. R is unchanged.

## The 75 entries in examples/proteins-pre.csv (version 0.1)

Run without a CCP4 library (monomer files fetched on demand), with python 3.11 / gemmi 0.7.5:
- all 75 ran, at most 74 s each;
- riding H added to all 75;
- TLS added for 17;
- R ours - R refmac: median 0.005.

Columns:
- **R ours**: R-work of Fo/k against the subtracted model (our atoms + H + TLS choice, refmac's bulk).
- **R refmac**: R-work of FP against PDB-REDO's FC_ALL.
- **R_fit**: our Fcalc of the deposited model against FC_ALL at d <= 3 A.

"check" = R_fit > 0.06 or R ours more than 0.02 above refmac's.
- Something in the deposited model differs from what refmac used. Not explained for 2igt, 3hyn, 5d7f, 5imv, 8vq1, 9mzb and 6dur.
- Three ligands get no H (not in the library): RYI (5sop), WY6 (7frd), A1AQS (9bn8).
- PDB-REDO mtz files can lack a few of the lowest-resolution reflections (beamstop): 7 for 9mzb, 3 for 2df6. In a solvent-free model those carry a large share of the power, 34 % for 9mzb. Only the Fo-Fc part lacks them; the added-back Fcalc is complete.

| entry | chain | d_min | TLS | H | R ours | R refmac | R_fit | note |
|---|---|---|---|---|---|---|---|---|
| 1cjr | A | 2.170 | - | 869 | 0.2124 | 0.2037 | 0.0289 |  |
| 1ckb | A | 1.904 | - | 516 | 0.1865 | 0.1841 | 0.0164 |  |
| 1ddv | A | 1.899 | - | 870 | 0.2064 | 0.1991 | 0.0414 |  |
| 1u7r | A | 1.150 | - | 1330 | 0.1313 | 0.1286 | 0.0319 |  |
| 1u7s | A | 1.400 | in B | 1284 | 0.1864 | 0.1851 | 0.0335 |  |
| 1vme | B | 1.803 | in B | 6809 | 0.1488 | 0.1445 | 0.0352 |  |
| 2a26 | A | 1.152 | - | 1400 | 0.1577 | 0.1563 | 0.0269 |  |
| 2bwd | A | 1.150 | - | 2844 | 0.1198 | 0.1152 | 0.0313 |  |
| 2df6 | A | 1.300 | added | 1142 | 0.1721 | 0.1686 | 0.0388 |  |
| 2e7z | A | 1.260 | added | 7654 | 0.1439 | 0.1363 | 0.0542 |  |
| 2i6h | B | 1.751 | in B | 3060 | 0.1677 | 0.1578 | 0.0641 | check |
| 2igt | A | 1.892 | in B | 8239 | 0.1924 | 0.1461 | 0.1841 | check |
| 2izr | A | 1.301 | - | 2672 | 0.1316 | 0.1279 | 0.0306 |  |
| 2o1a | A | 1.601 | in B | 1119 | 0.1755 | 0.1619 | 0.0678 | check |
| 2p97 | A | 1.650 | in B | 3513 | 0.1637 | 0.1564 | 0.0517 |  |
| 2q3g | A | 1.110 | - | 1482 | 0.1296 | 0.1220 | 0.0344 |  |
| 2qcv | A | 1.900 | added | 2716 | 0.1536 | 0.1471 | 0.0427 |  |
| 2xlw | A | 1.165 | - | 1213 | 0.1641 | 0.1597 | 0.0274 |  |
| 2yl0 | A | 0.900 | - | 1237 | 0.1379 | 0.1360 | 0.0373 |  |
| 2ynt | B | 1.598 | - | 5311 | 0.1669 | 0.1646 | 0.0310 |  |
| 3azy | A | 1.649 | added | 7553 | 0.1311 | 0.1254 | 0.0254 |  |
| 3dt2 | A | 1.498 | in B | 5206 | 0.1439 | 0.1404 | 0.0312 |  |
| 3h87 | C | 1.491 | added | 3483 | 0.1433 | 0.1342 | 0.0378 |  |
| 3hvv | A | 1.750 | in B | 1309 | 0.1517 | 0.1484 | 0.0391 |  |
| 3hyn | A | 1.200 | - | 1693 | 0.1421 | 0.1124 | 0.0902 | check |
| 3i7m | A | 1.456 | added | 1171 | 0.1694 | 0.1605 | 0.0601 | check |
| 3iac | A | 2.224 | in B | 11220 | 0.1507 | 0.1421 | 0.0520 |  |
| 3l4p | A | 1.450 | added | 7374 | 0.1137 | 0.1100 | 0.0283 |  |
| 3ohe | A | 1.200 | added | 2583 | 0.1265 | 0.1228 | 0.0281 |  |
| 3t94 | E | 1.452 | - | 14305 | 0.1443 | 0.1408 | 0.0249 |  |
| 3ugc | A | 1.340 | - | 2384 | 0.1329 | 0.1296 | 0.0272 |  |
| 3v3s | A | 1.900 | in B | 4394 | 0.1528 | 0.1487 | 0.0235 |  |
| 4gmu | A | 1.201 | in B | 5156 | 0.1708 | 0.1691 | 0.0331 |  |
| 4npu | B | 1.501 | in B | 1660 | 0.1916 | 0.1886 | 0.0352 |  |
| 4ole | B | 2.520 | in B | 4004 | 0.1774 | 0.1636 | 0.0632 | check |
| 5a71 | A | 0.910 | - | 4958 | 0.1228 | 0.1221 | 0.0224 |  |
| 5d7f | B | 1.300 | added | 1786 | 0.2014 | 0.1633 | 0.0388 | check |
| 5g51 | A | 1.450 | added | 1410 | 0.1534 | 0.1438 | 0.0415 |  |
| 5i09 | A | 1.439 | in B | 3053 | 0.1598 | 0.1569 | 0.0405 |  |
| 5imv | A | 1.050 | - | 1410 | 0.1629 | 0.1290 | 0.1176 | check |
| 5jud | A | 2.590 | in B | 2205 | 0.1893 | 0.1799 | 0.0299 |  |
| 5mc8 | A | 1.180 | - | 3245 | 0.1482 | 0.1437 | 0.0441 |  |
| 5mhx | A | 1.500 | added | 3852 | 0.1045 | 0.0970 | 0.0345 |  |
| 5nvj | A | 1.181 | - | 949 | 0.1821 | 0.1822 | 0.0640 | check |
| 5rbr | A | 0.899 | - | 3269 | 0.1327 | 0.1198 | 0.0649 | check |
| 5sop | A | 1.050 | - | 3698 | 0.1588 | 0.1495 | 0.0389 |  |
| 5suj | B | 2.356 | in B | 6066 | 0.1913 | 0.1785 | 0.0416 |  |
| 5v2m | A | 1.989 | in B | 2626 | 0.1799 | 0.1755 | 0.0243 |  |
| 6b8t | A | 1.850 | in B | 2900 | 0.1538 | 0.1490 | 0.0510 |  |
| 6b8x | A | 1.740 | in B | 3021 | 0.1608 | 0.1460 | 0.0984 | check |
| 6cyh | A | 1.486 | in B | 3463 | 0.1543 | 0.1481 | 0.0363 |  |
| 6dur | A | 1.800 | in B | 8297 | 0.1881 | 0.1951 | 0.1005 | check |
| 6i42 | A | 1.379 | - | 1453 | 0.1521 | 0.1353 | 0.0349 |  |
| 6jf2 | B | 2.000 | in B | 2210 | 0.1761 | 0.1656 | 0.0402 |  |
| 6ni5 | B | 1.300 | added | 4998 | 0.1374 | 0.1326 | 0.0533 |  |
| 6ni6 | A | 1.201 | added | 4589 | 0.1614 | 0.1606 | 0.0324 |  |
| 6qqf | A | 1.950 | in B | 1104 | 0.1591 | 0.1537 | 0.0265 |  |
| 6rp1 | C | 1.490 | - | 6579 | 0.1359 | 0.1353 | 0.0275 |  |
| 6s7n | A | 1.200 | added | 1008 | 0.1512 | 0.1492 | 0.0312 |  |
| 6yvm | A | 1.250 | - | 2512 | 0.1300 | 0.1213 | 0.0455 |  |
| 7abt | A | 1.309 | - | 1386 | 0.2006 | 0.1930 | 0.0566 |  |
| 7avg | A | 1.000 | - | 1272 | 0.1308 | 0.1236 | 0.0190 |  |
| 7ec8 | A | 1.347 | - | 4181 | 0.1663 | 0.1560 | 0.0469 |  |
| 7frd | A | 1.000 | - | 3331 | 0.1597 | 0.1553 | 0.0335 |  |
| 7p6m | A | 0.890 | - | 1262 | 0.1772 | 0.1815 | 0.0247 |  |
| 7r7w | A | 1.171 | - | 3141 | 0.1367 | 0.1267 | 0.0490 |  |
| 7z0e | P | 1.220 | - | 3530 | 0.1639 | 0.1620 | 0.0212 |  |
| 8a4a | A | 2.520 | in B | 3126 | 0.2013 | 0.1961 | 0.0686 | check |
| 8vpw | A | 1.300 | added | 2051 | 0.1361 | 0.1231 | 0.0474 |  |
| 8vq1 | A | 1.300 | - | 2029 | 0.1810 | 0.1341 | 0.0580 | check |
| 8z76 | C | 1.800 | in B | 10859 | 0.1710 | 0.1666 | 0.0357 |  |
| 9b22 | B | 1.300 | added | 3369 | 0.1650 | 0.1616 | 0.0367 |  |
| 9bn8 | A | 1.350 | added | 3466 | 0.1264 | 0.1191 | 0.0306 |  |
| 9mzb | A | 2.799 | in B | 1283 | 0.2761 | 0.2860 | 0.1683 | check |
| 9n55 | A | 1.653 | in B | 1463 | 0.2078 | 0.2063 | 0.0704 | check |

TLS: `added` = the cif's TLS added to its residual B-factors; `in B` = has TLS but the cif's B already matched FC_ALL better; `-` = no TLS.
