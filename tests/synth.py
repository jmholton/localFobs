"""A small synthetic crystal for the tests (no internet, a few seconds per run).

An 8-residue peptide (with an alternate conformation on one serine), a sulfate at partial occupancy and two waters in
P 21 21 21.  The cell is shorter than the peptide plus a 10 A margin, so a P1 box has to be cut to one cell.  The data
are |Fcalc(truth) + flat bulk solvent| times a known anisotropic scale (1 % noise); the refined model is the truth
shaken by 0.1 A, and its FC_ALL is made the same way."""
import os

import numpy as np
import gemmi

from localFobs import core

CELL = (30.0, 26.0, 22.0, 90, 90, 90)
SG = 'P 21 21 21'
DMIN = 2.0
BETA = np.array([np.log(1.7), 2e-3, 1e-3, -1e-3, 2e-4, 0, 0])     # k(h) = exp(X beta)


def _atom(name, el, xyz, b=15.0, occ=1.0, alt='\0'):
    a = gemmi.Atom()
    a.name, a.element, a.b_iso, a.occ, a.altloc = name, gemmi.Element(el), b, occ, alt
    a.pos = gemmi.Position(*xyz)
    return a


def truth_structure():
    st = gemmi.Structure()
    st.cell = gemmi.UnitCell(*CELL)
    st.spacegroup_hm = SG
    model = gemmi.Model('1')
    ch = gemmi.Chain('A')
    centre = np.array(CELL[:3]) / 2
    names = ['ALA', 'GLY', 'SER', 'ALA', 'VAL', 'ALA', 'GLY', 'ALA']
    for i, rn in enumerate(names):
        s = (-1) ** i
        ca = centre + np.array([3.3 * (i - 3.5), 0.9 * s, 0.0])
        r = gemmi.Residue()
        r.name, r.seqid = rn, gemmi.SeqId(i + 1, ' ')
        r.entity_type = gemmi.EntityType.Polymer
        r.add_atom(_atom('N', 'N', ca + [-1.2, -0.6 * s, 0.2]))
        r.add_atom(_atom('CA', 'C', ca))
        r.add_atom(_atom('C', 'C', ca + [1.3, 0.5 * s, -0.2]))
        r.add_atom(_atom('O', 'O', ca + [1.6, 1.6 * s, -0.5]))
        if rn != 'GLY':
            r.add_atom(_atom('CB', 'C', ca + [-0.3, 1.3 * s, 1.0], b=20))
        if rn == 'SER':                                   # two conformers of OG
            r.add_atom(_atom('OG', 'O', ca + [0.6, 2.2 * s, 1.8], b=25, occ=0.6, alt='A'))
            r.add_atom(_atom('OG', 'O', ca + [-1.4, 1.9 * s, 1.9], b=25, occ=0.4, alt='B'))
        if rn == 'VAL':
            r.add_atom(_atom('CG1', 'C', ca + [0.4, 2.5 * s, 1.6], b=22))
            r.add_atom(_atom('CG2', 'C', ca + [-1.7, 1.6 * s, 1.8], b=22))
        ch.add_residue(r)
    so4 = gemmi.Residue()
    so4.name, so4.seqid, so4.het_flag = 'SO4', gemmi.SeqId(101, ' '), 'H'
    so4.entity_type = gemmi.EntityType.NonPolymer
    p = centre + [0.0, -4.5, 2.5]
    so4.add_atom(_atom('S', 'S', p, b=30, occ=0.6))
    for k, d in enumerate([[1.5, 0, 0], [-0.5, 1.4, 0], [-0.5, -0.7, 1.2], [-0.5, -0.7, -1.2]]):
        so4.add_atom(_atom('O%d' % (k + 1), 'O', p + d, b=30, occ=0.6))
    ch.add_residue(so4)
    for k, d in enumerate([[2.0, 4.0, -2.5], [-5.0, -3.0, -2.5]]):
        w = gemmi.Residue()
        w.name, w.seqid, w.het_flag = 'HOH', gemmi.SeqId(201 + k, ' '), 'H'
        w.entity_type = gemmi.EntityType.Water
        w.add_atom(_atom('O', 'O', centre + d, b=25))
        ch.add_residue(w)
    model.add_chain(ch)
    st.add_model(model)
    st.setup_entities()
    return st


def k_true(hkl):
    h, k, l = (hkl[:, i].astype(float) for i in range(3))
    X = np.stack([np.ones_like(h), -h * h, -k * k, -l * l, -2 * h * k, -2 * h * l, -2 * k * l], 1)
    return np.exp(X @ BETA)


def make_files(folder, phenix_labels=False, fobs_only=False, seed=0):
    """Write model.cif and data.mtz into folder; returns (cif, mtz, truth structure, k_true per reflection)."""
    rng = np.random.default_rng(seed)
    T = truth_structure()
    M = T.clone()
    for ch in M[0]:
        for r in ch:
            for a in r:
                d = rng.normal(0, 0.1 / np.sqrt(3), 3)
                a.pos = gemmi.Position(a.pos.x + d[0], a.pos.y + d[1], a.pos.z + d[2])
    cell, sg = gemmi.UnitCell(*CELL), gemmi.SpaceGroup(SG)
    hkl = gemmi.make_miller_array(cell, sg, DMIN, 0, True).astype(np.int32)
    inv_d2 = cell.calculate_1_d2_array(hkl)

    def total(st):
        return (core.model_fcalc(st, hkl, DMIN)
                + 0.4 * np.exp(-50.0 * inv_d2 / 4) * core.mask_fcalc(st, hkl, DMIN)[0])

    kt = k_true(hkl)
    FP = kt * np.abs(total(T)) * (1 + 0.01 * rng.standard_normal(len(hkl)))
    SIG = 0.01 * FP + 0.005 * FP.mean()
    FC = kt * total(M)
    os.makedirs(folder, exist_ok=True)
    cif = os.path.join(folder, 'model.cif')
    M.make_mmcif_document().write_file(cif)
    if phenix_labels:
        labels = [('R-free-flags', 'I'), ('F-obs-filtered', 'F'), ('SIGF-obs-filtered', 'Q'), ('F-model', 'F'),
                  ('PHIF-model', 'P')]
        flags = (rng.random(len(hkl)) < 0.05).astype(float)              # phenix 0/1, free = 1
    else:
        labels = [('FREE', 'I'), ('FP', 'F'), ('SIGFP', 'Q'), ('FC_ALL', 'F'), ('PHIC_ALL', 'P')]
        flags = rng.integers(0, 20, len(hkl)).astype(float)               # CCP4 0..19, free = 0
    cols = [flags, FP, SIG, np.abs(FC), np.degrees(np.angle(FC))]
    if fobs_only:
        labels, cols = labels[:3], cols[:3]
    mtz = gemmi.Mtz(with_base=True)
    mtz.spacegroup = sg
    mtz.add_dataset('synthetic')
    mtz.set_cell_for_all(cell)
    for lab, typ in labels:
        mtz.add_column(lab, typ)
    mtz.set_data(np.column_stack([hkl] + cols).astype(np.float32))
    path = os.path.join(folder, 'data.mtz')
    mtz.write_to_file(path)
    return cif, path, T, dict(zip(map(tuple, hkl), kt))
