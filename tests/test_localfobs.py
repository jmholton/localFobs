"""Tests that need no internet: the maths, the envelope, and complete runs on a small synthetic crystal
(tests/synth.py).  The one test that fetches a PDB-REDO entry is marked `network`:  pytest -m network"""
import math
import os

import numpy as np
import gemmi
import pytest

import localFobs
from localFobs import core, selftest
from localFobs.__main__ import main as cli_main

from synth import make_files, CELL, SG

FAST = dict(hydrogens='no', tls='no', verbose=False)


def checks_pass(checks):
    bad = [(n, v) for n, v, p in checks if p is False]
    assert not bad, bad


@pytest.fixture(scope='module')
def files(tmp_path_factory):
    return make_files(str(tmp_path_factory.mktemp('synth')))


@pytest.fixture(scope='module')
def sym_run(files, tmp_path_factory):
    cif, mtz, T, kt = files
    return core.run(cif=cif, mtz=mtz, outdir=str(tmp_path_factory.mktemp('sym')), **FAST)


@pytest.fixture(scope='module')
def p1_run(files, tmp_path_factory):
    cif, mtz, T, kt = files
    return core.run(cif=cif, mtz=mtz, chain='A', p1=True, box_margin=10.0,
                    outdir=str(tmp_path_factory.mktemp('p1')), **FAST)


# ------------------------------------------------------------------------------------------------ the maths

def test_erf_matches_math_erf():
    x = np.linspace(-6, 6, 2001)
    assert np.abs(core._erf(x) - np.array([math.erf(v) for v in x])).max() < 2e-7


@pytest.mark.parametrize('R,B', [(1.7, 5.0), (1.7, 30.0), (2.8, 80.0)])
def test_blurred_sphere_keeps_its_volume(R, B):
    """p(d) is a ball convolved with a Gaussian, so it integrates to the ball's volume."""
    d = np.linspace(0, R + 12 * np.sqrt(B / (8 * np.pi ** 2)), 20001)
    p = core.p_inside_sphere(d, R, np.sqrt(B / (8 * np.pi ** 2)))
    y = 4 * np.pi * d * d * p
    vol = float(((y[1:] + y[:-1]) / 2 * np.diff(d)).sum())
    assert abs(vol / (4 / 3 * np.pi * R ** 3) - 1) < 1e-4


def test_sharp_sphere_is_a_step():
    p = core.p_inside_sphere(np.array([0.0, 1.0, 1.6, 1.8, 3.0]), 1.7, 0.01)
    assert np.allclose(p, [1, 1, 1, 0, 0], atol=1e-6)


def test_parse_chains():
    assert core.parse_chains(None) is None
    assert core.parse_chains('all') is None
    assert core.parse_chains('chain A') == ['A']
    assert core.parse_chains('A,B') == ['A', 'B']


def test_match_reflections_finds_every_equivalent():
    cell, sg = gemmi.UnitCell(*CELL), gemmi.SpaceGroup(SG)
    asu = gemmi.make_miller_array(cell, sg, 3.0, 0, True)
    ops = sg.operations()
    p1 = gemmi.make_miller_array(cell, gemmi.SpaceGroup('P 1'), 3.0, 0, True)
    p1 = p1[[not ops.is_systematically_absent(list(map(int, h))) for h in p1]]   # absent ones have no partner
    row = core.match_reflections(p1, asu, sg)
    assert (row >= 0).all()
    ra = gemmi.ReciprocalAsu(sg)
    for h, r in zip(p1[::37], row[::37]):
        assert tuple(ra.to_asu(list(map(int, h)), ops)[0]) == tuple(asu[r])


# ------------------------------------------------------------------------------------------------ the envelope

@pytest.mark.parametrize('n', [75, 32])          # 0.40 A grid, and a 0.94 A grid (2.8 A data)
def test_lone_atom_envelope_matches_the_formula(n):
    cell = gemmi.UnitCell(30, 30, 30, 90, 90, 90)
    checks_pass(selftest.lone_atom_checks(cell, (n, n, n)))


def _one_site_structure(alts):
    st = gemmi.Structure()
    st.cell = gemmi.UnitCell(30, 30, 30, 90, 90, 90)
    st.spacegroup_hm = 'P 1'
    m, ch = gemmi.Model('1'), gemmi.Chain('A')
    for i, (alt, occ, xyz) in enumerate(alts):
        r = gemmi.Residue()
        r.name, r.seqid = 'GLY', gemmi.SeqId(i + 1, ' ')
        a = gemmi.Atom()
        a.name, a.element, a.b_iso, a.occ, a.altloc, a.pos = 'CA', gemmi.Element('C'), 10.0, occ, alt, gemmi.Position(*xyz)
        r.add_atom(a)
        ch.add_residue(r)
    m.add_chain(ch)
    st.add_model(m)
    return st


def _value_at(w, st, xyz):
    g = gemmi.FloatGrid(np.ascontiguousarray(w, np.float32), st.cell, gemmi.SpaceGroup('P 1'))
    return g.interpolate_value(gemmi.Position(*xyz))


def test_altloc_conformers_are_weighted_by_occupancy():
    st = _one_site_structure([('A', 0.7, (10, 15, 15)), ('B', 0.3, (20, 15, 15)), ('\0', 1.0, (15, 5, 15))])
    w, info = core.envelope_mask(st, (60, 60, 60), probe=0.0, shrink=0.0)
    p0 = float(core.p_inside_sphere(0.0, 1.7, np.sqrt(10 / (8 * np.pi ** 2))))
    assert abs(_value_at(w, st, (10, 15, 15)) - 0.7 * p0) < 0.01
    assert abs(_value_at(w, st, (20, 15, 15)) - 0.3 * p0) < 0.01
    assert abs(_value_at(w, st, (15, 5, 15)) - p0) < 0.01       # no altloc: in every conformer
    assert info['conformer_sets'] == ['A', 'B']


def test_partial_occupancy_without_altloc():
    st = _one_site_structure([('\0', 0.4, (15, 15, 15))])
    w, info = core.envelope_mask(st, (60, 60, 60), probe=0.0, shrink=0.0)
    p0 = float(core.p_inside_sphere(0.0, 1.7, np.sqrt(10 / (8 * np.pi ** 2))))
    assert abs(_value_at(w, st, (15, 15, 15)) - 0.4 * p0) < 0.01


def test_crevice_narrower_than_the_probe_stays_filled():
    """Two atoms 5 A apart: the midpoint is outside both vdW spheres, but a 1.4 A probe cannot get there."""
    st = _one_site_structure([('\0', 1.0, (12.5, 15, 15)), ('\0', 1.0, (17.5, 15, 15))])
    w_vdw, _ = core.envelope_mask(st, (90, 90, 90), probe=0.0, shrink=0.0)
    w_ses, _ = core.envelope_mask(st, (90, 90, 90), probe=1.4, shrink=1.4)
    assert _value_at(w_vdw, st, (15, 15, 15)) < 0.05
    assert _value_at(w_ses, st, (15, 15, 15)) > 0.9


# ------------------------------------------------------------------------------------------------ whole runs

def test_scale_is_recovered(sym_run, files):
    kt = files[3]
    hkl = sym_run['reflections']['hkl']
    ratio = sym_run['reflections']['k'] / np.array([kt[tuple(h)] for h in hkl])
    assert abs(np.median(ratio) - 1) < 0.02


def test_symmetric_run(sym_run):
    s = sym_run['summary']
    cell = gemmi.UnitCell(*s['cell'])
    assert s['labels']['fobs'] == 'FP' and s['labels']['fcalc'] == 'FC_ALL'
    assert s['output_spacegroup'] == SG
    assert selftest._symmetry_dev(sym_run['maps']['final'], cell, SG) < 1e-3
    assert abs(s['vacuum_mean']) < 0.01
    assert all(np.isfinite(v).all() for v in sym_run['maps'].values())


def test_mtz_holds_the_final_map(sym_run):
    s = sym_run['summary']
    cell, size = gemmi.UnitCell(*s['cell']), tuple(s['grid'])
    mtzf = [f for f in sym_run['files'] if f.endswith('_localFobs.mtz')][0]
    mz = gemmi.read_mtz_file(mtzf)
    assert [c.label for c in mz.columns][3:] == ['FP', 'SIGFP', 'PHIFP', 'FREE']
    assert mz.make_miller_array()[0].tolist() == [0, 0, 0]
    e = sym_run['maps']['final'].sum() * cell.volume / np.prod(size)
    assert abs(mz.column_with_label('FP')[0] / e - 1) < 1e-3
    back = np.array(mz.transform_f_phi_to_map('FP', 'PHIFP', exact_size=list(size)), copy=True)
    assert np.corrcoef(back.ravel(), sym_run['maps']['final'].ravel())[0, 1] > 0.99


def test_p1_box_is_vacuum_zero(p1_run):
    """The SampleWorks use: one molecule in P1, cut out a box with vacuum at 0."""
    s = p1_run['summary']
    assert s['output_spacegroup'] == 'P 1'
    assert max(s['box']['span_cells']) > 1        # molecule + 10 A is longer than the cell along a
    checks = selftest.box_checks(p1_run, 'P1 box')
    checks_pass(checks)
    assert [c for c in checks if 'no lattice image' in c[0]][0][0].split('Fcalc at ')[1].split()[0] != '0'
    rel = abs(s['electrons_addback_map'] - s['electrons_selection_one_copy']) / s['electrons_selection_one_copy']
    assert rel < 0.002
    assert selftest._symmetry_dev(p1_run['maps']['final'], gemmi.UnitCell(*s['cell']), SG) > 0.1


def test_phenix_labels(tmp_path):
    cif, mtz, T, kt = make_files(str(tmp_path / 'in'), phenix_labels=True)
    r = core.run(cif=cif, mtz=mtz, outdir=str(tmp_path / 'out'), mtz_out=False, write_all=False, **FAST)
    lab = r['summary']['labels']
    assert (lab['fobs'], lab['fcalc'], lab['free']) == ('F-obs-filtered', 'F-model', 'R-free-flags')
    assert 0.03 < r['summary']['n_free'] / r['summary']['n_reflections'] < 0.08     # free = 1 of 0/1 flags


def test_no_model_column(tmp_path, files):
    cif, mtz, T, kt = make_files(str(tmp_path / 'in'), fobs_only=True)
    r = core.run(cif=cif, mtz=mtz, outdir=str(tmp_path / 'out'), mtz_out=False, write_all=False, **FAST)
    assert r['summary']['labels']['fcalc'] is None
    hkl = r['reflections']['hkl']
    ratio = r['reflections']['k'] / np.array([kt[tuple(h)] for h in hkl])
    assert abs(np.median(ratio) - 1) < 0.1


def test_squash_off_and_scale_factors(files, tmp_path, sym_run):
    cif, mtz, T, kt = files
    off = core.run(cif=cif, mtz=mtz, squash=False, outdir=str(tmp_path / 'off'), mtz_out=False, **FAST)
    assert (off['maps']['weight'] == 1).all()
    assert np.allclose(off['maps']['final'], off['maps']['fcalc'] + off['maps']['fofc'])
    sc = core.run(cif=cif, mtz=mtz, fofc_scale=2.0, fcalc_scale=0.5, outdir=str(tmp_path / 'sc'), mtz_out=False, **FAST)
    m = sc['maps']
    assert np.allclose(m['final'], 0.5 * m['fcalc'] + 2.0 * m['weight'] * m['fofc'], atol=1e-6)


def test_add_back_a_map_or_a_model(files, tmp_path, sym_run):
    cif, mtz, T, kt = files
    fc = [f for f in sym_run['files'] if f.endswith('_fcalc.ccp4')][0]
    r = core.run(cif=cif, mtz=mtz, addback_map=fc, outdir=str(tmp_path / 'map'), mtz_out=False, **FAST)
    assert np.corrcoef(r['maps']['fcalc'].ravel(), sym_run['maps']['fcalc'].ravel())[0, 1] > 0.9999
    r = core.run(cif=cif, mtz=mtz, addback_model=cif, outdir=str(tmp_path / 'model'), mtz_out=False, **FAST)
    assert np.allclose(r['maps']['final'], sym_run['maps']['final'], atol=1e-5)


def test_command_line(files, tmp_path):
    cif, mtz, T, kt = files
    out = str(tmp_path / 'cli')
    cli_main(['--cif', cif, '--mtz', mtz, '--chain', 'A', '--p1', '--hydrogens', 'no', '--tls', 'no',
              '--outdir', out, '--final-only', '--f-out', 'F', '--phi-out', 'PHI', '--no-f000'])
    names = os.listdir(out)
    assert any(n.endswith('_final_box.ccp4') for n in names)
    mz = gemmi.read_mtz_file(os.path.join(out, [n for n in names if n.endswith('.mtz')][0]))
    assert 'F' in mz.column_labels() and mz.make_miller_array()[0].tolist() != [0, 0, 0]


# ------------------------------------------------------------------------------------------------ real data

@pytest.mark.network
def test_selftest_on_pdbredo_1u7r(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert selftest.main(['1u7r', 'A']) == 0
