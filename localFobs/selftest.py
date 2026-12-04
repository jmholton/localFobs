"""Self-tests for localFobs.  Run:  python -m localFobs.selftest 1u7r A     (needs internet for PDB-REDO)

1. basic checks on a real entry.
   - Default (crystal symmetry): the Fo-Fc and final maps have the crystal symmetry, vacuum is 0, the added-back
     map integrates to the electrons of all copies, and the mtz's structure factors give back the final map.
   - One chain in P1: the final map has no crystal symmetry, and the added-back map integrates to one copy's
     electrons.  The boxed map (the "P1, then cut out a vacuum = 0 box" use) holds every atom, equals the whole-cell
     map point for point, is at 0 where the envelope is ~0, and holds all the electrons.
   - A lone atom's envelope matches the analytic profile, with and without probe / shrink.
   - Every map is finite, and the boxed map is written.
2. a synthetic test with a known answer: the entry's protein (waters and ligands removed) is the "truth"; data =
   |Fcalc(truth) + flat bulk solvent| times a known anisotropic scale; the "refined" model is the truth shaken by
   0.25 A rms with 5 % of its side chains deleted, and FC_ALL is made from it the same way.  localFobs (one chain,
   P1) must recover the scale, move the map toward the truth inside the envelope, and keep the absolute scale.
"""
import os
import sys

import numpy as np
import gemmi

from . import core as sm

SIDECHAIN_KEEP = {'N', 'CA', 'C', 'O', 'OXT', 'CB'}


def _grid(arr, cell, sg='P 1'):
    return gemmi.FloatGrid(np.ascontiguousarray(arr, dtype=np.float32), cell, gemmi.SpaceGroup(sg))


def _symmetry_dev(arr, cell, sg):
    g = _grid(arr, cell, sg)
    a0 = np.array(g, copy=True)
    g.symmetrize_avg()
    return float(np.abs(np.array(g) - a0).max() / a0.std())


def box_checks(res, label='P1'):
    """The "one molecule in P1, cut out a vacuum = 0 box" use.  The boxed final map must
    - be written as computed, in the model's frame (start index and sampling of the cell's grid),
    - hold every atom of the molecule (none cut off),
    - hold no lattice image of the molecule (a molecule can be longer than a cell edge, so a box cut from the
      periodic map would show its own image): Fcalc at image-atom positions inside the box ~0,
    - be at vacuum (0) wherever the envelope is ~0,
    - and its added-back Fcalc must integrate to one molecule's electrons."""
    s = res['summary']
    cell, size = gemmi.UnitCell(*s['cell']), np.array(s['grid'])
    vox = cell.volume / np.prod(size)
    bm, info = res.get('box_maps'), s.get('box', {})
    box = [f for f in res['files'] if f.endswith('final_box.ccp4')]
    if not box or bm is None:
        return [('%s: boxed final map written' % label, 0.0, False)]
    arr, start, sampling, hcell = sm.read_box_map(box[0])
    ok = (list(start) == info['first_index'] and list(sampling) == list(size) and arr.shape == bm['final'].shape
          and np.allclose(arr, bm['final'], atol=1e-4) and np.allclose(hcell.parameters, cell.parameters, atol=1e-3))
    checks = [('%s: box map written in the model frame (start %s, %s cells wide)'
               % (label, start, '/'.join('%.2f' % x for x in info['span_cells'])), float(ok), ok)]
    i0, m = np.array(info['first_index']), np.array(info['size'])
    F, fv = np.array(cell.frac.mat), np.array(cell.frac.vec.tolist())
    frac = np.array([a.pos.tolist() for ch in res['molecule'][0] for r in ch for a in r if not a.is_hydrogen()]) @ F.T + fv

    def at(points_frac, grid):
        g = np.rint(points_frac * size).astype(int) - i0
        inside = np.all((g >= 0) & (g < m), axis=1)
        return inside, grid[g[inside, 0], g[inside, 1], g[inside, 2]] if inside.any() else np.zeros(0)

    inside, rho_atoms = at(frac, bm['fcalc'])
    checks.append(('%s: every atom of the molecule inside the box (fraction)' % label, float(inside.mean()),
                   bool(inside.all())))
    img = []
    for t in np.array(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1])).reshape(3, -1).T:
        if t.any():
            ins, v = at(frac + t, bm['fcalc'])
            img.append(v)
    img = np.concatenate(img)
    ratio = float(np.abs(img).mean() / rho_atoms.mean()) if len(img) else 0.0
    checks.append(('%s: no lattice image in the box (Fcalc at %d image atoms / at the atoms)' % (label, len(img)),
                   ratio, ratio < 0.02))
    vac = bm['weight'] < 1e-3
    vm = float(abs(bm['final'][vac].mean())) if vac.any() else 1.0
    checks.append(('%s: vacuum in the box (|mean| where the envelope is ~0, e/A^3)' % label, vm, vm < 0.01))
    if not s['addback'].startswith('map'):
        rel = abs(bm['fcalc'].sum() * vox - s['electrons_selection_one_copy']) / s['electrons_selection_one_copy']
        checks.append(("%s: the box's Fcalc integrates to one molecule's electrons (relative error)" % label,
                       rel, rel < 0.002))
    return checks


def lone_atom_checks(cell, size):
    """A carbon at B 20 on a grid node: the envelope against the analytic profile."""
    st = gemmi.Structure(); st.cell = cell; st.spacegroup_hm = 'P 1'
    m = gemmi.Model('1'); ch = gemmi.Chain('A'); r = gemmi.Residue(); r.name = 'GLY'; r.seqid = gemmi.SeqId(1, ' ')
    at = gemmi.Atom(); at.name = 'CA'; at.element = gemmi.Element('C'); at.occ = 1.0; at.b_iso = 20
    at.pos = cell.orthogonalize(gemmi.Fractional(*[round(0.3 * n) / n for n in size]))    # on a grid node
    r.add_atom(at); ch.add_residue(r); m.add_chain(ch); st.add_model(m); st.setup_cell_images()
    sig = np.sqrt(20 / (8 * np.pi ** 2))
    step = cell.a / size[0]
    checks = []
    # the fast envelope: 1 - exp(-w rho(d; B)) with the 0.5 point at vdW + probe - shrink = 1.9 A
    w, _ = sm.envelope_mask(st, size, method='fast')
    gw = _grid(w, cell)
    B = float(sm._pseudo_b0([1.9])[0]) + 20
    wt = np.log(2) / float(sm._pseudo_rho(1.9, B))
    for target in (0.0, 1.9, 3.0):
        nn = int(round(target / step))
        p = cell.orthogonalize(gemmi.Fractional(*[round(0.3 * n) / n + (nn / size[0] if i == 0 else 0)
                                                  for i, n in enumerate(size)]))
        r = p.dist(at.pos)
        dev = abs(gw.interpolate_value(p) - (1 - np.exp(-wt * float(sm._pseudo_rho(r, B)))))
        checks.append(('lone C atom, fast envelope: %.2f A away vs formula (difference)' % r, dev, dev < 1e-3))
    # without probe and shrink: the blurred vdW sphere itself, exact
    w, _ = sm.envelope_mask(st, size, probe=0.0, shrink=0.0, method='probe')
    gw = _grid(w, cell)
    for target in (0.0, 1.5, 3.0):
        nn = int(round(target / step))
        p = cell.orthogonalize(gemmi.Fractional(*[round(0.3 * n) / n + (nn / size[0] if i == 0 else 0)
                                                  for i, n in enumerate(size)]))
        r = p.dist(at.pos)
        dev = abs(gw.interpolate_value(p) - float(sm.p_inside_sphere(r, 1.7, sig)))
        checks.append(('lone C atom, no probe/shrink: envelope %.2f A away vs analytic (difference)' % r, dev, dev < 1e-3))
    # with the default probe 1.1 / shrink 0.9: p(d + shrink; vdW + probe), up to interpolation on the grid
    w, _ = sm.envelope_mask(st, size, method='probe')
    gw = _grid(w, cell)
    for target in (1.0, 2.0, 3.0):
        nn = int(round(target / step))
        p = cell.orthogonalize(gemmi.Fractional(*[round(0.3 * n) / n + (nn / size[0] if i == 0 else 0)
                                                  for i, n in enumerate(size)]))
        r = p.dist(at.pos)
        dev = abs(gw.interpolate_value(p) - float(sm.p_inside_sphere(r + 0.9, 1.7 + 1.1, sig)))
        checks.append(('lone C atom, probe 1.1 shrink 0.9: envelope %.2f A away vs analytic (difference)' % r,
                       dev, dev < 0.06))
    return checks


def basic_checks(pdb_id='1u7r', chain='A', workdir='selftest_out', download_dir='pdbredo'):
    checks = []
    # the default: the whole crystal, with symmetry
    res = sm.run(pdb_id, outdir=os.path.join(workdir, 'basic'), download_dir=download_dir, verbose=False)
    s = res['summary']
    cell, size, sgname = gemmi.UnitCell(*s['cell']), tuple(s['grid']), s['spacegroup']
    sg = gemmi.SpaceGroup(sgname)
    vox = cell.volume / np.prod(size)
    # symmetry expansion round trip: F at the mtz's own hkl -> whole-cell map -> F at the same hkl
    hkl = res['reflections']['hkl']
    F = sm.model_fcalc(res['_structure'], hkl, s['d_min'])
    m, _ = sm.difference_map(cell, sg, hkl, F)
    back = gemmi.transform_map_to_f_phi(_grid(m, cell, sgname)).get_value_by_hkl(hkl)
    rt = float(np.abs(back - F).sum() / np.abs(F).sum())
    checks.append(('symmetry expansion round trip F -> map -> F (relative error)', rt, rt < 1e-4))
    dev = _symmetry_dev(res['maps']['fofc'], cell, sgname)
    checks.append(('Fo-Fc map has the crystal symmetry (max deviation / rms)', dev, dev < 1e-3))
    dev = _symmetry_dev(res['maps']['final'], cell, sgname)
    checks.append(('default final map has the crystal symmetry (max deviation / rms)', dev, dev < 1e-3))
    vm = abs(s['vacuum_mean'])
    checks.append(('vacuum level of the final map (|mean| outside the envelope, e/A^3)', vm, vm < 0.01))
    nops = len(sg.operations())
    rel = abs(s['electrons_addback_map'] - nops * s['electrons_selection_one_copy']) / (nops * s['electrons_selection_one_copy'])
    checks.append(('added-back map integrates to %d copies of the selection (relative error)' % nops, rel, rel < 0.005))
    mtzf = [f for f in res['files'] if f.endswith('_localFobs.mtz')]
    if mtzf:
        mz = gemmi.read_mtz_file(mtzf[0])
        first = mz.make_miller_array()[0].tolist()
        f000 = float(mz.column_with_label('FP')[0]) if first == [0, 0, 0] else 0.0
        rel = abs(f000 - res['maps']['final'].sum() * vox) / abs(res['maps']['final'].sum() * vox)
        checks.append(('mtz F000 = electrons in the final map (relative error)', rel, rel < 1e-3))
        back = np.array(mz.transform_f_phi_to_map('FP', 'PHIFP', exact_size=list(size)), copy=True)
        cc = float(np.corrcoef(back.ravel(), res['maps']['final'].ravel())[0, 1])
        checks.append(('map from the mtz vs the final map (correlation; the mtz stops at d_min)', cc, cc > 0.99))
    nh = s['hydrogens']['n']
    checks.append(('hydrogens in the model (%s)' % s['hydrogens']['note'][:60], float(nh), nh > 0))
    fin = all(np.isfinite(v).all() for v in res['maps'].values())
    checks.append(('all maps finite', float(fin), fin))
    # one chain, no symmetry mates, P1
    res1 = sm.run(pdb_id, chain=chain, p1=True, outdir=os.path.join(workdir, 'basic_p1'), download_dir=download_dir,
                  verbose=False)
    s1 = res1['summary']
    if sgname != 'P 1':
        dev = _symmetry_dev(res1['maps']['final'], cell, sgname)
        checks.append(('P1 final map has NO crystal symmetry (one molecule; deviation / rms)', dev, dev > 0.1))
    rel = abs(s1['electrons_addback_map'] - s1['electrons_selection_one_copy']) / s1['electrons_selection_one_copy']
    checks.append(("P1: the molecule's Fcalc map integrates to its electrons (relative error)", rel, rel < 0.002))
    checks += box_checks(res1, 'P1 box')
    checks += lone_atom_checks(cell, size)
    return checks, res


def synthetic_test(pdb_id='1u7r', chain='A', shake=0.25, delete_frac=0.05, seed=0, free='include',
                   workdir='selftest_out', download_dir='pdbredo', k_sol=0.40, B_sol=50.0, probe=1.1, shrink=0.9,
                   mask_b_add=0.0, envelope='fast', mask_occupancy='full', solvent=False):
    """A known answer: data made from the model T (its chains only, B as read) with a flat bulk solvent (k_sol,
    B_sol), refined model M = T shaken by `shake` A with a fraction of the chosen chain's side chains deleted.  Checks
    the scale, the map of `chain` against T's, and how much of the deleted side chains comes back.  With solvent=True
    also the solvent region (region='solvent') against its truth, (1 - envelope) x (T's atoms - M's + T's bulk)."""
    rng = np.random.default_rng(seed)
    cif, mtz_path = sm.fetch_pdbredo(pdb_id, download_dir)
    data = sm.read_reflections(mtz_path)
    hkl, cell, sg, dmin = data['hkl'], data['cell'], data['sg'], data['dmin']
    inv_d2 = cell.calculate_1_d2_array(hkl)
    T = gemmi.read_structure(cif)
    T.setup_entities()
    T.remove_ligands_and_waters()
    T.remove_hydrogens()
    T.remove_empty_chains()
    T.spacegroup_hm = sg.hm
    # the "refined" model: shaken, with some side chains deleted (in the chosen chain)
    M = T.clone()
    deleted = []
    for ch in M[0]:
        for res in ch:
            if ch.name == chain and rng.random() < delete_frac and any(a.name not in SIDECHAIN_KEEP for a in res):
                for i in reversed(range(len(res))):
                    if res[i].name not in SIDECHAIN_KEEP:
                        deleted.append(gemmi.Position(res[i].pos))
                        del res[i]
            for a in res:
                d = rng.normal(0, shake / np.sqrt(3), 3)
                a.pos = gemmi.Position(a.pos.x + d[0], a.pos.y + d[1], a.pos.z + d[2])
    # data and FC_ALL with a known scale k_true(h)
    beta = np.array([np.log(1.7), 2e-4, 1e-4, -1e-4, 2e-5, 0, 0])
    h, k, l = (hkl[:, i].astype(float) for i in range(3))
    X = np.stack([np.ones_like(h), -h * h, -k * k, -l * l, -2 * h * k, -2 * h * l, -2 * k * l], 1)
    k_true = np.exp(X @ beta)

    def total(st):
        Fa = sm.model_fcalc(st, hkl, dmin)
        Fm, _ = sm.mask_fcalc(st, hkl, dmin)
        return Fa + k_sol * np.exp(-B_sol * inv_d2 / 4) * Fm

    F_true, F_model = total(T), total(M)
    FP = k_true * np.abs(F_true)
    FC = k_true * F_model
    free_flags = rng.integers(0, 20, len(hkl))
    os.makedirs(os.path.join(workdir, 'synthetic'), exist_ok=True)
    cif_m = os.path.join(workdir, 'synthetic', '%s_refined.cif' % pdb_id)
    mtz_m = os.path.join(workdir, 'synthetic', '%s_data.mtz' % pdb_id)
    M.make_mmcif_document().write_file(cif_m)
    out = gemmi.Mtz(with_base=True)
    out.spacegroup = sg
    out.add_dataset('synthetic')
    out.set_cell_for_all(cell)
    for lab, typ in (('FREE', 'I'), ('FP', 'F'), ('SIGFP', 'Q'), ('FC_ALL', 'F'), ('PHIC_ALL', 'P')):
        out.add_column(lab, typ)
    arr = np.column_stack([hkl, free_flags, FP, 0.02 * FP + 0.01 * FP.mean(), np.abs(FC), np.degrees(np.angle(FC))])
    out.set_data(arr.astype(np.float32))
    out.write_to_file(mtz_m)

    res = sm.run(cif=cif_m, mtz=mtz_m, chain=chain, p1=True, outdir=os.path.join(workdir, 'synthetic'),
                 hydrogens='no', tls='no', free=free, verbose=False, write_all=False, mtz_out=False,
                 download_dir=download_dir, envelope=envelope, probe=probe, shrink=shrink, mask_b_add=mask_b_add,
                 mask_occupancy=mask_occupancy)
    s = res['summary']
    size = tuple(s['grid'])
    ratio = res['reflections']['k'] / k_true
    # truth and model maps of the molecule on the same grid
    T1, _ = sm.select_molecule(T, chain, p1=True)
    truth, _ = sm.molecule_fcalc_map(T1, size, dmin)
    model = res['maps']['fcalc']
    final = res['maps']['final']
    inside = res['maps']['weight'] > 0.5
    err_model = np.sqrt(((model - truth)[inside] ** 2).mean())
    err_final = np.sqrt(((final - truth)[inside] ** 2).mean())
    slope = float(np.polyfit(truth[inside], final[inside], 1)[0])
    gt, gm, gf = _grid(truth, cell), _grid(model, cell), _grid(final, cell)
    vt = np.array([gt.interpolate_value(p) for p in deleted])
    vm = np.array([gm.interpolate_value(p) for p in deleted])
    vf = np.array([gf.interpolate_value(p) for p in deleted])
    recovered = float(((vf - vm).mean()) / ((vt - vm).mean())) if len(deleted) else float('nan')
    gw = _grid(res['maps']['weight'], cell)
    w_del = float(np.mean([gw.interpolate_value(p) for p in deleted])) if deleted else float('nan')
    # the same, unsquashed: model Fcalc + the whole Fo-Fc map (what the mask lets through at most)
    gu = _grid(model + res['maps']['fofc'], cell)
    vu = np.array([gu.interpolate_value(p) for p in deleted])
    recovered_open = float(((vu - vm).mean()) / ((vt - vm).mean())) if len(deleted) else float('nan')
    err_open = np.sqrt(((model + res['maps']['fofc'] - truth)[inside] ** 2).mean())
    # signal of the deleted atoms against the map error: with high B / low resolution there is nothing to recover
    snr = float((vt - vm).mean() / err_model) if len(deleted) else 0.0
    info = dict(weight_at_deleted=w_del, recovered=recovered, recovered_unmasked=recovered_open, deleted_snr=snr,
                err_ratio=err_final / err_model, err_ratio_unmasked=err_open / err_model, slope=slope, probe=probe,
                shrink=shrink, mask_b_add=mask_b_add, envelope=envelope, mask_occupancy=mask_occupancy)
    label = '%s envelope probe %g shrink %g B+%g, occupancy %s' % (envelope, probe, shrink, mask_b_add, mask_occupancy)
    checks = [
        ('scale recovered: median k_fit / k_true', float(np.median(ratio)), abs(np.median(ratio) - 1) < 0.02),
        ('scale recovered: 5-95 % range of k_fit / k_true', float(np.percentile(ratio, 95) - np.percentile(ratio, 5)),
         np.percentile(ratio, 95) - np.percentile(ratio, 5) < 0.05),
        ('map error inside the mask, final / model alone (< 1 = closer to the truth)', err_final / err_model,
         err_final < err_model),
        ('final vs truth slope inside the mask (absolute scale: 1)', slope, abs(slope - 1) < 0.1),
        (('' if snr >= 1 else 'INFO ') + 'deleted side chains: density brought back by model + whole Fo-Fc '
         '(%d atoms; ~0.4 is typical%s)' % (len(deleted), '' if snr >= 1 else '; signal/error %.1f too weak to test' % snr),
         recovered_open, (recovered_open > 0.2) if snr >= 1 else None),
        ('INFO deleted side chains: brought back after the mask (%s; mask weight there %.2f)' % (label, w_del),
         recovered, None),
    ]
    if solvent:
        checks += _solvent_checks(cif_m, mtz_m, T, M, cell, sg, dmin, k_sol, B_sol, info,
                                  os.path.join(workdir, 'synthetic_solvent'), download_dir, free=free, hydrogens='no',
                                  tls='no', envelope=envelope, probe=probe, shrink=shrink, mask_b_add=mask_b_add,
                                  mask_occupancy=mask_occupancy)
    res['synthetic'] = info
    return checks, res


def _solvent_checks(cif_m, mtz_m, T, M, cell, sg, dmin, k_sol, B_sol, info, outdir, download_dir, **kw):
    """region='solvent' on the synthetic data: everything outside the model's envelope, against its truth
    (1 - envelope) x (T's atoms - M's atoms + T's bulk solvent, F000 = k_sol x T's solvent volume), with every
    reflection to d_min (the data lack what the real mtz lacks, e.g. the beamstop's).  The deleted side chains are
    outside M's envelope, so they belong to the truth too."""
    rs = sm.run(cif=cif_m, mtz=mtz_m, region='solvent', outdir=outdir, verbose=False, write_all=False, mtz_out=False,
                download_dir=download_dir, **kw)
    ss, m = rs['summary'], rs['maps']
    size = tuple(ss['grid'])
    rho_T, _ = sm.molecule_fcalc_map(T, size, dmin, sg=sg)
    rho_M, _ = sm.molecule_fcalc_map(M, size, dmin, sg=sg)
    hkl_all = gemmi.make_miller_array(cell, sg, dmin, 0, True).astype(np.int32)   # the truth has every reflection
    Fm_T, frac_T = sm.mask_fcalc(T, hkl_all, dmin)
    bulk, _ = sm.difference_map(cell, sg, hkl_all,
                                k_sol * np.exp(-B_sol * cell.calculate_1_d2_array(hkl_all) / 4) * Fm_T)
    truth = m['weight'] * (rho_T - rho_M + bulk + k_sol * frac_T)
    del rho_T, rho_M, bulk
    one = m['weight'] > 0.999
    level = float(m['final'][one].mean() - truth[one].mean())
    cc = float(np.corrcoef(m['final'].ravel(), truth.ravel())[0, 1])
    rel = float(np.sqrt(((m['final'] - truth) ** 2).mean() / (truth ** 2).mean()))
    info.update(solvent_mean=ss['solvent_mean'], solvent_truth_mean=float(truth[one].mean()), solvent_level_err=level,
                solvent_cc=cc, solvent_rel_rms_err=rel, solvent_fraction_weight_1=ss['solvent_fraction_weight_1'])
    return [
        ('solvent region: density where the solvent weight is 1, minus the truth (e/A^3; truth %.3f)'
         % truth[one].mean(), level, abs(level) < 0.02),
        ('solvent region: map vs its truth (correlation)', cc, cc > 0.8),
        ('INFO solvent region: rms error / rms truth', rel, None),
    ]


def _report(title, checks):
    print('== ' + title)
    ok = True
    for name, value, passed in checks:
        if passed is None:
            print('  %-4s %-82s %.4f' % ('INFO', name[5:], value))
            continue
        print('  %-4s %-82s %.4f' % ('PASS' if passed else 'FAIL', name, value))
        ok &= bool(passed)
    return ok


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    pdb_id = argv[0] if argv else '1u7r'
    chain = argv[1] if len(argv) > 1 else 'A'
    ok = _report('basic checks, %s chain %s' % (pdb_id, chain), basic_checks(pdb_id, chain)[0])
    for free in ('include', 'exclude'):
        ok &= _report('synthetic truth test, %s chain %s, free set %sd%s' % (
            pdb_id, chain, free, ', and the solvent region' if free == 'include' else ''),
                      synthetic_test(pdb_id, chain, free=free, solvent=free == 'include')[0])
    print('ALL PASSED' if ok else 'SOME CHECKS FAILED')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
