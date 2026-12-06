"""localFobs: edited, absolute-scale electron density (vacuum = 0) and its structure factors, from a refined model
and its data (PDB-REDO or phenix.refine files).

What it does, in order (J. Holton's squish/Tc_maskify recipe):

 1. Read the model (cif / pdb) and the data mtz.  Column labels are found automatically (refmac / PDB-REDO: FP,
    SIGFP, FREE, FC_ALL, PHIC_ALL; phenix.refine: F-obs-filtered, SIGF-obs-filtered, R-free-flags, F-model,
    PHIF-model) or given by the user.
 2. Put Fobs on the absolute Fcalc scale (electrons).  The program's total model Fcalc (FC_ALL or F-model: atoms +
    bulk solvent, scaled to Fobs) is fitted as
        Fcalc_total = k(h) (F_atoms + k_sol exp(-B_sol s^2/4) F_mask)
    over all reflections, with F_atoms our own gemmi structure factors after putting back what the program used but
    the file lacks (riding H; the TLS part of the B-factors), and k(h) an overall scale times an anisotropic Gaussian.
    Then Fo_abs = Fobs / k(h).  Without a model column, k(h) and the bulk are fitted to Fobs itself.
 3. Unweighted difference coefficients (no m, no D): dF = (Fo_abs - |Fmodel|) exp(i phi_model), with
    Fmodel = our F_atoms + the bulk solvent at low resolution.  Free-set reflections are left out by default.
 4. Fourier transform with the crystal symmetry: an absolute Fo-Fc map in e/A^3 over the whole cell (F000 = 0).
 5. The weight: the probability that a point is inside the solvent-excluded envelope of the selected atoms (and, by
    default, their symmetry copies).  Each atom is a sphere of radius vdW + probe whose centre is Gaussian with
    sigma^2 = B / 8 pi^2, present with probability occ; the region no solvent probe can reach is then shrunk back by
    the shrink radius, as in bulk-solvent masks (probe 1.1, shrink 0.9 A by default).
 6. The added-back density: Fcalc of the selected atoms (crystal symmetry by default, or one copy in P1), with F000,
    to the data resolution; or Fcalc of another coordinate file; or a user map with vacuum at 0.
 7. Output map = fcalc_scale * added-back density + fofc_scale * weight * (Fo-Fc).  Vacuum is 0.
    Written as CCP4 maps (whole cell, optionally boxed) and as an mtz of the map's structure factors.

Use from python:
    import localFobs
    res = localFobs.run('1u7r')                      # downloads from PDB-REDO, writes ./localFobs_out
    res = localFobs.run('1u7r', chain='A', p1=True)  # one molecule, no symmetry mates, P1
Use from the command line:
    python -m localFobs 1u7r
    python -m localFobs 1u7r --chain A --p1
"""
import itertools
import json
import os
import shutil
import time
import urllib.error
import urllib.request

import numpy as np
import gemmi

__version__ = '0.5.1'
# 0.2: probability mask (vdW + B + occupancy) replaced the Tc pseudo-atoms.
# 0.3: crystal symmetry by default (P1 one-molecule optional); solvent-excluded envelope (probe / shrink);
#      phenix.refine files; settable input / output labels; mtz output; squash on/off; scale factors;
#      add-back from another model or a vacuum-0 map.

PDBREDO_URL = 'https://pdb-redo.eu/db/{id}/{id}_final.{ext}'
P1 = gemmi.SpaceGroup('P 1')


# ---------------------------------------------------------------------------------------------------- input files

def fetch_pdbredo(pdb_id, dest='pdbredo'):
    """Download <id>_final.cif and <id>_final.mtz from PDB-REDO into dest/<id>/ (skipped if already there).
    Returns (cif_path, mtz_path)."""
    pdb_id = pdb_id.lower()
    folder = os.path.join(dest, pdb_id)
    os.makedirs(folder, exist_ok=True)
    paths = []
    for ext in ('cif', 'mtz'):
        path = os.path.join(folder, '%s_final.%s' % (pdb_id, ext))
        if not (os.path.exists(path) and os.path.getsize(path) > 0):
            url = PDBREDO_URL.format(id=pdb_id, ext=ext)
            part = path + '.part'
            with urllib.request.urlopen(url, timeout=300) as r, open(part, 'wb') as f:
                shutil.copyfileobj(r, f)
            os.replace(part, path)
        paths.append(path)
    return tuple(paths)


# column labels tried in order when not given: refmac / PDB-REDO first, then phenix.refine (_001.mtz), then others
FOBS_LABELS = ['FP', 'F-obs-filtered', 'F-obs', 'FOBS', 'F', 'FO']
SIGF_LABELS = {'FP': 'SIGFP', 'F-obs-filtered': 'SIGF-obs-filtered', 'F-obs': 'SIGF-obs', 'FOBS': 'SIGFOBS',
               'F': 'SIGF', 'FO': 'SIGFO'}
FCALC_LABELS = [('FC_ALL', 'PHIC_ALL'), ('F-model', 'PHIF-model'), ('FC', 'PHIC'), ('FMODEL', 'PHIFMODEL')]
FREE_LABELS = ['FREE', 'R-free-flags', 'FreeR_flag', 'FREER', 'FreeRflag']


def _pick(labels, candidates, given, what, path, required=True):
    if given:
        if given not in labels:
            raise KeyError('%s column %s not in %s (columns: %s)' % (what, given, path, ' '.join(labels)))
        return given
    for c in candidates:
        if c in labels:
            return c
    if required:
        raise KeyError('no %s column found in %s (tried %s; columns: %s); give one'
                       % (what, path, ' '.join(candidates), ' '.join(labels)))
    return None


def read_reflections(mtz_path, fobs_label=None, sigf_label=None, fcalc_label=None, phicalc_label=None,
                     free_label=None, free_value=None):
    """Miller indices, Fobs, sigF, the program's total-model Fcalc (complex; None if the mtz has none) and a free-set
    boolean, from a refmac / PDB-REDO or phenix.refine mtz.  Labels not given are found automatically.
    Free set: free_value if given; else flags 0..N-1 (CCP4 / PDB-REDO, and phenix copies of them) -> 0;
    two values (phenix 0/1) -> the less common one."""
    mtz = gemmi.read_mtz_file(mtz_path)
    labels = mtz.column_labels()
    fo = _pick(labels, FOBS_LABELS, fobs_label, 'Fobs', mtz_path)
    sig = _pick(labels, [SIGF_LABELS.get(fo, 'SIG' + fo)], sigf_label, 'sigma(Fobs)', mtz_path, required=False)
    if fcalc_label:
        fc = _pick(labels, [], fcalc_label, 'model Fcalc', mtz_path)
        phic = _pick(labels, [], phicalc_label or 'PH' + fcalc_label, 'model phase', mtz_path)
    else:
        fc, phic = next(((a, b) for a, b in FCALC_LABELS if a in labels and b in labels), (None, None))
    free = _pick(labels, FREE_LABELS, free_label, 'free flag', mtz_path, required=False)
    hkl = mtz.make_miller_array().astype(np.int32)
    Fo = np.array(mtz.column_with_label(fo), dtype=float)
    Fc = None
    if fc:
        Fc = (np.array(mtz.column_with_label(fc), dtype=float)
              * np.exp(1j * np.radians(np.array(mtz.column_with_label(phic), dtype=float))))
    isfree = np.zeros(len(hkl), bool)
    flags = np.full(len(hkl), np.nan)
    if free is not None:
        flags = np.array(mtz.column_with_label(free), dtype=float)
        ok = np.isfinite(flags)
        vals, counts = np.unique(flags[ok].astype(int), return_counts=True)
        if free_value is not None:
            isfree = ok & (flags == free_value)
        elif len(vals) > 2:                       # CCP4 / PDB-REDO flags 0..N-1: the free set is 0
            isfree = ok & (flags == 0)
        elif len(vals) == 2:                      # two values (phenix 0/1 style): the less common one
            isfree = ok & (flags == vals[np.argmin(counts)])
    sigF = np.array(mtz.column_with_label(sig), dtype=float) if sig else np.full(len(hkl), np.nan)
    return dict(mtz=mtz, hkl=hkl, Fo=Fo, sigF=sigF, Fc=Fc, isfree=isfree, flags=flags,
                labels=dict(fobs=fo, sigf=sig, fcalc=fc, phicalc=phic, free=free),
                cell=mtz.cell, sg=mtz.spacegroup, dmin=mtz.resolution_high())


# ---------------------------------------------------------------------------------------------------- the molecule

def _is_water(res):
    return res.is_water() or res.entity_type == gemmi.EntityType.Water


def parse_chains(chain):
    """None / 'all' / '' -> None (every chain); 'A' or 'chain A' or 'A,B' -> ['A'] / ['A', 'B']."""
    if chain is None:
        return None
    if isinstance(chain, (list, tuple)):
        return list(chain)
    c = chain.strip()
    if c.lower().startswith('chain'):
        c = c[5:]
    c = c.replace(',', ' ').split()
    return None if not c or [x.lower() for x in c] == ['all'] else c


def select_molecule(st, chain=None, waters='none', ligands=False, water_dist=3.5, p1=False):
    """The selected atoms as a new structure: the polymer residues of `chain` (auth chain ID; 'A,B' for several;
    None = every chain), optionally with waters='chain' (the waters filed under those chains), waters='all' (every
    water in the model), waters='near' (every water, from any symmetry image, within water_dist A of the selected
    atoms, moved to that image), and ligands=True (non-polymer, non-water residues filed under those chains).
    The cell is kept; the space group is the crystal's, or P 1 with p1=True."""
    if waters not in ('none', 'chain', 'all', 'near'):
        raise ValueError("waters must be 'none', 'chain', 'all' or 'near'")
    st.setup_entities()
    model = st[0]
    names = parse_chains(chain)
    chains = [ch for ch in model if names is None or ch.name in names]
    if not chains:
        raise KeyError('chain %s not found (chains: %s)' % (chain, ' '.join(sorted({c.name for c in model}))))
    out = []
    nwat = nlig = 0
    for ch in chains:
        oc = gemmi.Chain(ch.name)
        for res in ch:
            if _is_water(res):
                if waters in ('chain', 'all'):
                    oc.add_residue(res); nwat += 1
            elif res.entity_type == gemmi.EntityType.Polymer:
                oc.add_residue(res)
            elif ligands:
                oc.add_residue(res); nlig += 1
        if len(oc):
            out.append(oc)
    if waters == 'all' and names is not None:       # waters filed under chains that were not selected
        for ch in model:
            if ch.name not in names:
                oc = gemmi.Chain(ch.name)
                for res in ch:
                    if _is_water(res):
                        oc.add_residue(res); nwat += 1
                if len(oc):
                    out.append(oc)
    if sum(c.count_atom_sites() for c in out) == 0:
        raise ValueError('chain %s has no polymer atoms' % chain)
    if waters == 'near':
        wc = gemmi.Chain('W' if all(c.name != 'W' for c in out) else 'w')
        nwat = _add_near_waters(st, out, wc, water_dist)
        if len(wc):
            out.append(wc)
    new = gemmi.Structure()
    new.cell = st.cell
    new.spacegroup_hm = 'P 1' if p1 else st.spacegroup_hm
    m = gemmi.Model('1')
    for c in out:
        m.add_chain(c)
    new.add_model(m)
    new.setup_cell_images()
    return new, dict(chains=[c.name for c in chains], n_waters=nwat, n_ligands=nlig)


def _add_near_waters(st, chains, out_chain, dist):
    """Append to out_chain each water (any symmetry image) within dist A of the atoms of `chains`."""
    model = st[0]
    ns = gemmi.NeighborSearch(model, st.cell, max(dist, 5.0)).populate()
    found = {}
    for res in (r for c in chains for r in c):
        for at in res:
            for mark in ns.find_atoms(at.pos, '\0', radius=dist):
                cra = mark.to_cra(model)
                if not _is_water(cra.residue):
                    continue
                pos = st.cell.find_nearest_pbc_position(at.pos, cra.atom.pos, mark.image_idx)
                key = (cra.chain.name, str(cra.residue.seqid), cra.atom.name, cra.atom.altloc,
                       round(pos.x, 1), round(pos.y, 1), round(pos.z, 1))
                if key not in found:
                    found[key] = (cra.residue, cra.atom, pos)
    # group atoms of the same water image into one residue
    byres = {}
    for key, (res, atom, pos) in found.items():
        rkey = (key[0], key[1]) + key[4:]
        byres.setdefault(rkey, (res, []))[1].append((atom, pos))
    seq = max([r.seqid.num for r in out_chain] + [0])
    for i, (res, atoms) in enumerate(byres.values()):
        r = gemmi.Residue()
        r.name, r.het_flag, r.entity_type = res.name, 'H', gemmi.EntityType.Water
        r.seqid = gemmi.SeqId(seq + 1 + i, ' ')
        for atom, pos in atoms:
            a = atom.clone()
            a.pos = pos
            r.add_atom(a)
        out_chain.add_residue(r)
    return len(byres)


MONLIB_URL = 'https://raw.githubusercontent.com/MonomerLibrary/monomers/master/'
_WINDOWS_RESERVED = {'CON', 'PRN', 'AUX', 'NUL'} | {'COM%d' % i for i in range(1, 10)} | {'LPT%d' % i for i in range(1, 10)}


def find_monomer_library(monlib=None):
    """A complete CCP4 monomer library folder, if there is one: the argument, else $CLIBD_MON or $GEMMI_MONLIB."""
    for p in (monlib, os.environ.get('CLIBD_MON'), os.environ.get('GEMMI_MONLIB')):
        if p and os.path.isfile(os.path.join(p, 'list', 'mon_lib_list.cif')):
            return p
    return None


def _monomer_path(name):
    fn = name + ('_' + name if name.upper() in _WINDOWS_RESERVED else '') + '.cif'
    return '%s/%s' % (name[0].lower(), fn)


def fetch_monomers(names, dest):
    """Download only the monomer-library files needed (the link list, 4 MB, and the energy-type list once, then one
    small file per residue type) from github.com/MonomerLibrary/monomers into dest, laid out like the full library.  Residue types the
    library does not have are remembered (dest/missing.txt) and skipped.  Returns dest."""
    os.makedirs(os.path.join(dest, 'list'), exist_ok=True)
    missing_file = os.path.join(dest, 'missing.txt')
    known_missing = set(open(missing_file).read().split()) if os.path.exists(missing_file) else set()
    wanted = ([('list/mon_lib_list.cif', None), ('ener_lib.cif', None)]
              + [(_monomer_path(n), n) for n in names if n not in known_missing])
    for rel, name in wanted:
        path = os.path.join(dest, *rel.split('/'))
        if os.path.exists(path) and os.path.getsize(path) > 0:
            continue
        os.makedirs(os.path.dirname(path), exist_ok=True)
        try:
            with urllib.request.urlopen(MONLIB_URL + rel, timeout=300) as r:
                data = r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404 and name is not None:
                with open(missing_file, 'a') as f:
                    f.write(name + '\n')
                continue
            raise
        part = '%s.part%d' % (path, os.getpid())     # parallel runs may fetch the same file
        with open(part, 'wb') as f:
            f.write(data)
        os.replace(part, path)
    return dest


def monomer_dir_for(st, monlib=None, cache='pdbredo/monomers'):
    """Monomer library for this structure: a complete local one if found, else the needed files fetched to cache."""
    full = find_monomer_library(monlib)
    if full:
        return full, 'local library %s' % full
    names = sorted({r.name for ch in st[0] for r in ch})
    return fetch_monomers(names, cache), 'monomer files fetched to %s' % cache


def read_monomers(monlib_dir, names, tries=3, wait=5.0):
    """gemmi's monomer library for these residue names.  A name with no file in the library is left out (an
    unusual ligand).  A name whose file is there must be read: a failed read (a flaky network file system) would
    otherwise drop that residue's riding H without a word.  The read is tried again, then it is an error."""
    for attempt in range(tries):
        try:
            monlib = gemmi.read_monomer_lib(monlib_dir, names, ignore_missing=True)
        except TypeError:
            monlib = gemmi.read_monomer_lib(monlib_dir, names)
        lost = [n for n in names if n not in monlib.monomers
                and os.path.isfile(os.path.join(monlib_dir, *_monomer_path(n).split('/')))]
        if not lost:
            return monlib
        if attempt + 1 < tries:
            time.sleep(wait)
    raise RuntimeError('monomer files for %s are in %s but could not be read' % (' '.join(lost), monlib_dir))


def add_hydrogens(st, monlib_dir):
    """Add riding hydrogens in place (gemmi + monomer library; waters keep none).  PDB-REDO refines with
    riding H but deposits the model without them, so refmac's FC_ALL contains H that the file does not.
    Residues missing from the library (unusual ligands) are set aside and put back without H.
    Returns (number of H, list of residue names left without H)."""
    names = sorted({r.name for ch in st[0] for r in ch})
    monlib = read_monomers(monlib_dir, names)
    missing = sorted(n for n in names if n not in monlib.monomers)
    held = []
    if missing:
        for ch in st[0]:
            for i in reversed(range(len(ch))):
                if ch[i].name in missing:
                    held.append((ch.name, ch[i].clone()))
                    del ch[i]
        st.remove_empty_chains()
    gemmi.prepare_topology(st, monlib, h_change=gemmi.HydrogenChange.ReAddButWater, warnings=None,
                           ignore_unknown_links=True)
    for chname, res in held:
        c = gemmi.Chain(chname)
        c.add_residue(res)
        st[0].add_chain(c)
    return sum(1 for ch in st[0] for r in ch for a in r if a.is_hydrogen()), missing


def read_tls(cif_path):
    """TLS groups from an mmCIF (_pdbx_refine_tls / _pdbx_refine_tls_group, refmac-style residue ranges).
    Returns a list of (origin, T, L, S, ranges) with L in rad^2, S in rad*A, ranges [(chain, first, last), ...];
    a single group with no group table gets chain '*' (every non-water residue).  A PDB-format file gives []
    (phenix writes total B-factors there anyway)."""
    try:
        b = gemmi.cif.read(cif_path).sole_block()
    except Exception:
        return []
    tags = ['id', 'origin_x', 'origin_y', 'origin_z'] + ['%s[%d][%d]' % (m, i, j) for m, ij in
            (('T', ((1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3))), ('L', ((1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3))),
             ('S', ((1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (3, 3)))) for i, j in ij]
    tls = b.find('_pdbx_refine_tls.', tags)
    grp = b.find('_pdbx_refine_tls_group.', ['refine_tls_id', 'beg_auth_asym_id', 'beg_auth_seq_id', 'end_auth_asym_id',
                                              'end_auth_seq_id'])
    if not tls:
        return []
    deg = np.pi / 180
    groups = {}
    for r in tls:
        v = [gemmi.cif.as_number(r[i]) for i in range(1, len(tags))]
        if any(np.isnan(v)):
            continue
        sym = lambda a: np.array([[a[0], a[3], a[4]], [a[3], a[1], a[5]], [a[4], a[5], a[2]]])
        groups[r[0]] = (np.array(v[0:3]), sym(v[3:9]), sym(v[9:15]) * deg ** 2, np.array(v[15:24]).reshape(3, 3) * deg, [])
    for r in grp:
        if r[0] in groups and r[2] not in ('?', '.') and r[4] not in ('?', '.'):
            groups[r[0]][4].append((r[1], int(r[2]), int(r[4])))
    if not grp and len(groups) == 1:              # one group and no group table: the whole model (waters excluded)
        list(groups.values())[0][4].append(('*', -10 ** 9, 10 ** 9))
    return [g for g in groups.values() if g[4]]


def apply_tls(st, groups):
    """Add U_TLS = T + A L A^t + A S + S^t A^t (A from the atom's offset from the TLS origin) to every atom in each
    group's residue ranges; the atom's own ANISOU (or B_iso) is taken as the residual.  Returns atoms changed."""
    n = 0
    for origin, T, L, S, ranges in groups:
        for ch in st[0]:
            for cname, first, last in ranges:
                if cname not in (ch.name, '*'):
                    continue
                for res in ch:
                    if not first <= res.seqid.num <= last or (cname == '*' and _is_water(res)):
                        continue
                    for a in res:
                        x, y, z = np.array(a.pos.tolist()) - origin
                        A = np.array([[0, z, -y], [-z, 0, x], [y, -x, 0]])
                        U = T + A @ L @ A.T + A @ S + S.T @ A.T
                        if a.aniso.nonzero():
                            U = U + np.array(a.aniso.as_mat33().tolist())
                        else:
                            U = U + np.eye(3) * a.b_iso / (8 * np.pi ** 2)
                        a.aniso = gemmi.SMat33f(U[0, 0], U[1, 1], U[2, 2], U[0, 1], U[0, 2], U[1, 2])
                        a.b_iso = float(8 * np.pi ** 2 * np.trace(U) / 3)
                        n += 1
    return n


def electron_count(st):
    return sum(a.occ * a.element.atomic_number for ch in st[0] for r in ch for a in r)


# ---------------------------------------------------------------------------------------------------- reciprocal-space helpers

def model_fcalc(st, hkl, dmin, rate=1.5):
    """Absolute structure factors (electrons) of the whole model, crystal symmetry included, at hkl."""
    dc = gemmi.DensityCalculatorX()
    dc.d_min = dmin
    dc.rate = rate
    dc.set_refmac_compatible_blur(st[0])
    dc.grid.setup_from(st)
    dc.initialize_grid()
    dc.add_model_density_to_grid(st[0])
    dc.grid.symmetrize_sum()
    return gemmi.transform_map_to_f_phi(dc.grid).get_value_by_hkl(hkl, unblur=dc.blur).astype(complex)


def fit_scale(hkl, inv_d2, Fc_total, F_atoms, d_fit):
    """Fit |Fc_total| = k(h) |F_atoms| over reflections with d <= d_fit (log-linear least squares, two passes
    with 3-sigma outlier rejection).  Returns k for every reflection and a summary dict."""
    h, k, l = (hkl[:, i].astype(float) for i in range(3))
    X = np.stack([np.ones_like(h), -h * h, -k * k, -l * l, -2 * h * k, -2 * h * l, -2 * k * l], 1)
    a, b = np.abs(Fc_total), np.abs(F_atoms)
    use = (inv_d2 >= 1.0 / d_fit ** 2) & np.isfinite(a) & (a > 0) & (b > 0.05 * np.median(b[b > 0]))
    for _ in range(2):
        y = np.log(a[use] / b[use])
        w = np.sqrt(b[use] ** 2 / np.mean(b[use] ** 2))
        beta = np.linalg.lstsq(X[use] * w[:, None], y * w, rcond=None)[0]
        r = y - X[use] @ beta
        keep = np.abs(r) < 3 * r.std()
        idx = np.where(use)[0]
        use = np.zeros_like(use)
        use[idx[keep]] = True
    kscale = np.exp(X @ beta)
    # isotropic equivalent, for the report only
    Xi = np.stack([np.ones(use.sum()), -inv_d2[use] / 4.0], 1)
    biso = np.linalg.lstsq(Xi, np.log(a[use] / b[use]), rcond=None)[0]
    rfit = np.abs(a[use] / kscale[use] - b[use]).sum() / b[use].sum()
    return kscale, dict(k0=float(np.exp(beta[0])), beta=[float(x) for x in beta[1:]], k_iso=float(np.exp(biso[0])),
                        B_iso=float(biso[1]), d_fit=float(d_fit), n_fit=int(use.sum()), R_fit=float(rfit))


def mask_fcalc(st, hkl, dmin):
    """Structure factors of a flat bulk-solvent mask (1 in the solvent, 0 in the model; refmac radii), symmetry included."""
    grid = gemmi.FloatGrid()
    grid.setup_from(st, spacing=min(dmin / 4.0, 0.5))
    masker = gemmi.SolventMasker(gemmi.AtomicRadiiSet.Refmac)
    masker.put_mask_on_float_grid(grid, st[0])
    frac = float(np.array(grid).mean())
    return gemmi.transform_map_to_f_phi(grid).get_value_by_hkl(hkl).astype(complex), frac


def fit_bulk(inv_d2, target, F_atoms, F_mask, d_low=2.5):
    """k_sol, B_sol minimising sum |target - F_atoms - k_sol exp(-B_sol s^2/4) F_mask|^2 over d >= d_low
    (target = FC_ALL / k, refmac's own bulk on the absolute scale; noise-free, phases known)."""
    use = (inv_d2 <= 1.0 / d_low ** 2) & np.isfinite(target)
    T = (target - F_atoms)[use]
    best = None
    for B in np.arange(0.0, 151.0, 2.5):
        G = np.exp(-B * inv_d2[use] / 4.0) * F_mask[use]
        k = max(float(np.real(np.vdot(G, T)) / np.vdot(G, G).real), 0.0)
        r = float(np.abs(T - k * G).sum())
        if best is None or r < best[2]:
            best = (k, float(B), r)
    return best[0], best[1]


def fit_scale_bulk(hkl, inv_d2, Fc_total, F_atoms, F_mask, d_fit, cycles=6):
    """Joint fit of refmac's total model, FC_ALL = k(h) (F_atoms + k_sol exp(-B_sol s^2/4) F_mask), over all
    reflections (FC_ALL is noise-free).  Starts from the high-resolution atoms-only fit, then alternates bulk and
    scale.  Returns (k for every reflection, scale summary dict, k_sol, B_sol)."""
    k, sc = fit_scale(hkl, inv_d2, Fc_total, F_atoms, d_fit)
    for _ in range(cycles):
        k_sol, B_sol = fit_bulk(inv_d2, Fc_total / k, F_atoms, F_mask, d_low=0.01)
        Fm = F_atoms + k_sol * np.exp(-B_sol * inv_d2 / 4.0) * F_mask
        k, sc = fit_scale(hkl, inv_d2, Fc_total, Fm, d_fit=1e6)
    ok = np.isfinite(np.abs(Fc_total)) & (np.abs(Fm) > 0)
    sc['R_fit_all'] = float(np.abs(np.abs(Fc_total[ok]) / k[ok] - np.abs(Fm[ok])).sum() / np.abs(Fm[ok]).sum())
    return k, sc, k_sol, B_sol


def fit_scale_bulk_obs(hkl, inv_d2, Fo, use, F_atoms, F_mask, cycles=4):
    """For data without a model column: Fo = k(h) |F_atoms + k_sol exp(-B_sol s^2/4) F_mask| over the work
    reflections `use`, alternating the anisotropic scale (log-linear fit) and a (k_sol, B_sol) grid search on the
    amplitude R.  Returns (k for every reflection, scale summary dict, k_sol, B_sol)."""
    Fo_use = np.where(use, Fo, np.nan)
    k_sol, B_sol = 0.35, 50.0
    for _ in range(cycles):
        Fm = F_atoms + k_sol * np.exp(-B_sol * inv_d2 / 4.0) * F_mask
        k, sc = fit_scale(hkl, inv_d2, Fo_use, Fm, d_fit=1e6)
        best = None
        for B in np.arange(10.0, 151.0, 10.0):
            G = np.exp(-B * inv_d2[use] / 4.0) * F_mask[use]
            for ks in np.arange(0.0, 0.61, 0.05):
                r = np.abs(Fo[use] / k[use] - np.abs(F_atoms[use] + ks * G)).sum()
                if best is None or r < best[0]:
                    best = (r, ks, B)
        k_sol, B_sol = float(best[1]), float(best[2])
    Fm = F_atoms + k_sol * np.exp(-B_sol * inv_d2 / 4.0) * F_mask
    k, sc = fit_scale(hkl, inv_d2, Fo_use, Fm, d_fit=1e6)
    sc['R_fit_all'] = float(np.abs(Fo[use] / k[use] - np.abs(Fm[use])).sum() / (Fo[use] / k[use]).sum())
    return k, sc, k_sol, B_sol


def shell_table(inv_d2, cols, nshell=10):
    """Per-resolution-shell (equal counts) sums of each column in cols (dict name -> (num, den) arrays)."""
    order = np.argsort(inv_d2)
    rows = []
    for part in np.array_split(order, nshell):
        row = dict(d_low=float(1 / np.sqrt(inv_d2[part].min())), d_high=float(1 / np.sqrt(inv_d2[part].max())),
                   n=int(len(part)))
        for name, (num, den) in cols.items():
            nn, dd = num[part], den[part]
            ok = np.isfinite(nn) & np.isfinite(dd)
            row[name] = float(nn[ok].sum() / dd[ok].sum()) if ok.any() and dd[ok].sum() != 0 else None
        rows.append(row)
    return rows


def _grid_inv_d2(cell, shape_half):
    """1/d^2 on a half-l reciprocal grid of shape (nu, nv, nw//2 + 1)."""
    nu, nv, nl = shape_half
    h = np.fft.fftfreq(nu, 1.0 / nu)
    k = np.fft.fftfreq(nv, 1.0 / nv)
    l = np.arange(nl, dtype=float)
    M = np.array(cell.frac.mat)                      # x_frac = M x_cart, so s_cart = M^T h
    H, K, L = np.meshgrid(h, k, l, indexing='ij')
    s = H[..., None] * M[0] + K[..., None] * M[1] + L[..., None] * M[2]
    return (s * s).sum(-1)


# ---------------------------------------------------------------------------------------------------- real-space maps

def difference_map(cell, sg, hkl, dF, sample_rate=3.0):
    """Symmetry-expanded (P1, whole cell) map of the coefficients dF.  Returns (array, grid size)."""
    # get_f_phi_on_grid expands every reflection by all symmetry operators with their phase shifts.  Round trip
    # F(hkl) -> map -> F(hkl) is exact to 3e-7 on PDB-REDO mtz files in five space groups (selftest).
    asu = gemmi.ComplexAsuData(cell, sg, np.ascontiguousarray(hkl, dtype=np.int32),
                               np.ascontiguousarray(dF, dtype=np.complex64))
    size = asu.get_size_for_hkl(sample_rate=sample_rate)
    grid = gemmi.transform_f_phi_grid_to_map(asu.get_f_phi_on_grid(size, half_l=True))
    return np.array(grid, copy=True), tuple(size)


def molecule_fcalc_map(st1, size, dmin, sample_rate=3.0, sg=None):
    """Density of the atoms of st1 (F000 kept, so vacuum is 0) on a whole-cell grid of `size`, limited to resolution
    dmin; with the symmetry copies of space group sg (default: none, P1)."""
    dc = gemmi.DensityCalculatorX()
    dc.d_min = dmin
    dc.rate = sample_rate / 2.0
    dc.set_refmac_compatible_blur(st1[0])
    dc.grid.unit_cell = st1.cell
    dc.grid.spacegroup = sg or P1
    dc.grid.set_size(*size)
    dc.add_model_density_to_grid(st1[0])
    if sg is not None and sg.number != 1:
        dc.grid.symmetrize_sum()
    fgrid = gemmi.transform_map_to_f_phi(dc.grid, half_l=True)
    F = np.asarray(fgrid)                             # a view: edits change fgrid
    inv_d2 = _grid_inv_d2(st1.cell, F.shape)
    F *= np.exp(dc.blur * inv_d2 / 4.0)               # undo the blur (= dc.reciprocal_space_multiplier)
    F[inv_d2 > 1.0 / dmin ** 2] = 0
    f000 = complex(F[0, 0, 0])
    return np.array(gemmi.transform_f_phi_grid_to_map(fgrid), copy=True), f000.real


def p_inside_sphere(d, R, sigma):
    """Probability that a point at distance d from an atom's mean position is inside its sphere of radius R, when the
    atom's position is Gaussian with sigma per axis (sigma^2 = B / 8 pi^2): the ball convolved with the Gaussian."""
    d = np.asarray(d, float)
    s2 = np.sqrt(2.0) * sigma
    small = d < 1e-4 * sigma
    dd = np.where(small, 1.0, d)
    xm, xp = (R - dd) / s2, (R + dd) / s2
    em, ep = np.exp(-xm * xm), np.exp(-xp * xp)         # shared by erf and the second term
    p = 0.5 * (_erf(xm, em) + _erf(xp, ep)) - sigma / (dd * np.sqrt(2 * np.pi)) * (em - ep)
    x = R / sigma                                        # d -> 0: the chi(3) CDF at R / sigma
    p0 = _erf(x / np.sqrt(2.0)) - np.sqrt(2 / np.pi) * x * np.exp(-x * x / 2)
    return np.clip(np.where(small, p0, p), 0.0, 1.0)


def _erf(x, e=None):
    """erf for numpy arrays (Abramowitz & Stegun 7.1.26, |error| < 1.5e-7; numpy has no erf, scipy is not required).
    e = exp(-x^2) if the caller has it already."""
    x = np.asarray(x, float)
    t = 1.0 / (1.0 + 0.3275911 * np.abs(x))
    if e is None:
        e = np.exp(-x * x)
    y = 1.0 - t * (0.254829592 + t * (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429)))) * e
    return np.sign(x) * y


def atom_table(st, hydrogens=False, keep_zero=False):
    """The atoms of st as arrays for the envelope: Cartesian xyz, vdW radius, B, occupancy, altloc ('' = no altloc,
    i.e. present in every conformer).  Hydrogens only with hydrogens=True; atoms at zero occupancy are skipped
    unless keep_zero."""
    rows = []
    for ch in st[0]:
        for r in ch:
            for a in r:
                if (a.is_hydrogen() and not hydrogens) or (a.occ <= 0 and not keep_zero):
                    continue
                # gemmi's "no altloc" is '\0'; kept as '' in a plain list, because numpy strips '\0' to '' in string
                # arrays and even in comparisons of object arrays, so testing against '\0' in numpy silently fails
                rows.append((a.pos.x, a.pos.y, a.pos.z, a.element.vdw_r, a.b_iso, min(a.occ, 1.0),
                             '' if a.altloc in ('', '\0') else a.altloc))
    return dict(xyz=np.array([r[:3] for r in rows], float).reshape(-1, 3), vdw=np.array([r[3] for r in rows], float),
                b=np.array([r[4] for r in rows], float), occ=np.array([r[5] for r in rows], float),
                alt=[r[6] for r in rows])


def expand_symmetry(tab, cell, sg):
    """The atom table with every symmetry copy of space group sg (identity first), positions wrapped into the cell.
    An atom on a special position is kept once."""
    if sg is None or sg.number == 1 or len(tab['xyz']) == 0:
        return tab
    F, fv, O = np.array(cell.frac.mat), np.array(cell.frac.vec.tolist()), np.array(cell.orth.mat)
    f = tab['xyz'] @ F.T + fv
    copies, done = [], []
    for op in sg.operations():
        M = np.array(op.float_seitz())
        g = f @ M[:3, :3].T + M[:3, 3]
        g -= np.floor(g)
        new = np.ones(len(g), bool)
        for prev in done:                              # same atom, same place: a special position
            dd = (g - prev + 0.5) % 1.0 - 0.5
            new &= ~np.all(np.abs(dd) < 1e-4, axis=1)
        done.append(g)
        copies.append((g[new], np.where(new)[0]))
    idx = np.concatenate([c[1] for c in copies])
    g = np.concatenate([c[0] for c in copies])
    return dict(xyz=g @ O.T, vdw=tab['vdw'][idx], b=tab['b'][idx], occ=tab['occ'][idx],
                alt=[tab['alt'][i] for i in idx], src=idx)


def _symmetrize_sum(flat, size, cell, sg):
    """sum over the symmetry operators of a whole-cell grid (flat), f(x) -> sum_ops f(op^-1 x), as the density of
    all symmetry copies.  gemmi does it in single precision (relative error ~1e-7)."""
    g = gemmi.FloatGrid(np.ascontiguousarray(flat.reshape(size), dtype=np.float32), cell, sg)
    g.symmetrize_sum()
    return np.asarray(g).ravel().astype(float)           # reorder in single precision, then widen


def _accumulate(cell, size, xyz, R, sig, terms, sigma_cut=4.0, nterms=1):
    """For every atom i, p_i(x) = P(x inside its sphere of radius R_i, centre Gaussian with sigma sig_i) on the
    whole-cell grid (periodic).  terms(p, i) returns a list of nterms per-voxel values to add up; returns the summed
    grids (flat)."""
    n = np.array(size)
    N = int(np.prod(n))
    if len(xyz) == 0:
        return [np.zeros(N) for _ in range(nterms)]
    O = np.array(cell.orth.mat)
    Fm = np.array(cell.frac.mat)
    fv = np.array(cell.frac.vec.tolist())
    cut = np.minimum(R + sigma_cut * sig, 12.0)
    # integer grid offsets sorted by length, enough for the largest cutoff
    step = np.linalg.norm(O / n, axis=0)
    span = np.ceil((cut.max() + step.max()) * np.linalg.norm(Fm, axis=1) * n).astype(int)
    off = np.indices(2 * span + 1).reshape(3, -1).T - span
    off_len = np.linalg.norm((off / n) @ O.T, axis=1)
    order = np.argsort(off_len)
    off, off_len = off[order], off_len[order]
    off_cart = (off / n) @ O.T
    diag = np.linalg.norm(O / n @ np.ones(3))
    out = None
    idx_buf, val_buf = [], []

    def flush():
        nonlocal out, idx_buf, val_buf
        if not idx_buf:
            return
        idx = np.concatenate(idx_buf)
        if out is None:
            out = [np.zeros(N) for _ in range(len(val_buf[0]))]
        for k in range(len(out)):                      # one whole-grid temporary at a time (memory)
            out[k] += np.bincount(idx, weights=np.concatenate([v[k] for v in val_buf]), minlength=N)
        idx_buf, val_buf = [], []

    count = 0
    for i in range(len(xyz)):
        g = (Fm @ xyz[i] + fv) * n
        g0 = np.floor(g).astype(int)
        k = np.searchsorted(off_len, cut[i] + diag)
        v = off_cart[:k] - O @ ((g - g0) / n)          # grid point - atom, Cartesian
        d2 = np.einsum('ij,ij->i', v, v)
        keep = d2 < cut[i] * cut[i]
        d = np.sqrt(d2[keep])
        o = off[:k][keep] + g0
        p = p_inside_sphere(d, R[i], sig[i])
        o %= n
        idx_buf.append((o[:, 0] * n[1] + o[:, 1]) * n[2] + o[:, 2])
        val_buf.append(terms(p, i))
        count += len(d)
        if count > 2e7:
            flush()
            count = 0
    flush()
    return out


def _shift(arr, u, pad=0, step=(1, 1, 1), nout=None):
    """arr sampled at x + u (u in grid units, fractional allowed; trilinear), at every step-th point x.  arr is
    either periodic (pad=0) or the periodic grid already extended by `pad` points on each side (_pad_periodic);
    then each axis is a strided view, not a copy.  nout = the number of output points per axis."""
    out = arr
    for ax in range(3):
        k = int(np.floor(u[ax]))
        t = u[ax] - k
        if pad:
            n_out = nout[ax]
            sl = lambda j: out[(slice(None),) * ax + (slice(pad + j, pad + j + step[ax] * (n_out - 1) + 1, step[ax]),)]
            a = sl(k)
            out = a if t < 1e-9 else (1 - t) * a + t * sl(k + 1)
        else:
            a = np.roll(out, -k, axis=ax)
            out = a if t < 1e-9 else (1 - t) * a + t * np.roll(out, -k - 1, axis=ax)
    return out


def _pad_periodic(arr, pad):
    """The periodic grid arr extended by `pad` points on each side of every axis (wrapping)."""
    return np.pad(arr, pad, mode='wrap')


def _sphere_dirs(radius, h):
    """(r, unit directions) for the dilation: spheres of radius r and r/2, Fibonacci directions about one grid step
    (h) apart."""
    out = []
    for r in (radius, radius / 2):
        if r < 0.5 * h:
            continue
        ndir = max(26, int(np.ceil(4 * np.pi * r * r / (h * h))))
        i = np.arange(ndir) + 0.5
        z = 1 - 2 * i / ndir
        phi = np.pi * (1 + 5 ** 0.5) * i
        out.append((r, np.stack([np.sqrt(1 - z * z) * np.cos(phi), np.sqrt(1 - z * z) * np.sin(phi), z], 1)))
    return out


def _dilate(arr, cell, radius, step=(1, 1, 1), tile=32):
    """Grey dilation of a periodic whole-cell grid: the maximum over a ball of `radius` A around each point,
    taken over points on spheres of radius r and r/2 (Fibonacci directions about one grid step apart, values
    interpolated), so the reach is the radius itself and not the nearest grid point inside it.
    Evaluated only at every step-th grid point (the result is arr's grid subsampled by step)."""
    n = np.array(arr.shape)
    step = tuple(int(s) for s in step)
    nout = tuple(int(x) for x in -(-n // np.array(step)))
    Fm = np.array(cell.frac.mat)
    h = float(min(np.linalg.norm(np.array(cell.orth.mat) / n, axis=0)))
    dirs = _sphere_dirs(radius, h)
    out = np.array(arr[::step[0], ::step[1], ::step[2]], copy=True)
    if not dirs:
        return out
    shifts = [(Fm @ e) * n for r, d in dirs for e in d * r]
    pad = int(np.ceil(radius * np.linalg.norm(Fm, axis=1).max() * n.max())) + 2
    if (n <= 2 * pad).any():                           # a tiny grid: wrap with rolls instead
        for u in shifts:
            np.maximum(out, _shift(arr, u)[::step[0], ::step[1], ::step[2]], out=out)
        return out
    full = _pad_periodic(arr, pad)
    # tile by tile (cache-sized pieces); a tile whose neighbourhood is flat (vacuum, or deep inside the molecule)
    # cannot change by more than that flatness, so it is skipped
    for c0 in itertools.product(*[range(0, m, tile) for m in nout]):
        c1 = [min(c + tile, m) for c, m in zip(c0, nout)]
        nt = [b - a for a, b in zip(c0, c1)]
        sub = full[tuple(slice(a * s, a * s + s * (k - 1) + 2 * pad + 1) for a, s, k in zip(c0, step, nt))]
        if sub.max() - sub.min() < 1e-12:
            continue
        o = out[tuple(slice(a, b) for a, b in zip(c0, c1))]
        for u in shifts:
            np.maximum(o, _shift(sub, u, pad, step, nt), out=o)
    return out


def envelope_mask(st, size, sg=None, probe=1.1, shrink=0.9, b_add=0.0, hydrogens=False, lo=0.0, hi=1.0,
                  max_spacing=0.45, method='fast', occupancy='full'):
    """The envelope on the grid of `size`, by one of two methods:
      'fast'  (default) Tc_maskify-style: one smooth pseudo-atom per atom, summed in gemmi (seconds); no probe is
              rolled.  See _fast_envelope.
      'probe' the probabilistic solvent-excluded envelope: blurred spheres, then the probe rolled back by a grey
              dilation (minutes on a big cell).  See _envelope_on_grid.
    Both put a lone atom's 0.5 point near vdW + probe - shrink and treat occupancies, altlocs and symmetry alike.
    occupancy: 'full' (default) builds the envelope as if every atom were at occupancy 1 (all conformers present);
    'weighted' uses the modelled occupancies (see _envelope_atoms).
    For 'probe' on a coarse grid (low resolution) the shrink step would be smeared by interpolation, so the
    envelope is computed on a grid an integer number of times finer (spacing <= max_spacing A) and sampled back at
    this grid's points."""
    if method == 'fast':
        return _fast_envelope(st, size, sg, probe, shrink, b_add, hydrogens, lo, hi, occupancy)
    if method != 'probe':
        raise ValueError("envelope method must be 'fast' or 'probe', not %r" % (method,))
    h = np.array(st.cell.parameters[:3]) / np.array(size)
    f = np.maximum(1, np.ceil(h / max_spacing - 1e-9)).astype(int)
    if (f == 1).all():
        return _envelope_on_grid(st, size, sg, probe, shrink, b_add, hydrogens, lo, hi, occupancy=occupancy)
    w, info = _envelope_on_grid(st, tuple(int(x) for x in np.array(size) * f), sg, probe, shrink, b_add, hydrogens,
                                lo, hi, step=tuple(int(x) for x in f), occupancy=occupancy)
    info.update(fine_grid_factor=[int(x) for x in f])
    return w, info


def _envelope_on_grid(st, size, sg=None, probe=1.1, shrink=0.9, b_add=0.0, hydrogens=False, lo=0.0, hi=1.0,
                      step=(1, 1, 1), occupancy='full'):
    """Probability that each point of the whole-cell grid is inside the solvent-excluded envelope of the atoms of st
    (and of their symmetry copies, if sg is given).

    Each atom is a sphere of radius vdW + probe (the region a solvent probe's centre cannot reach) whose centre is
    Gaussian with sigma^2 = (B + b_add) / 8 pi^2 per axis, and is present with probability occ.  Atoms are
    independent:  P_sas = 1 - prod_i (1 - occ_i p_i(x)).
    Alternate conformers are mutually exclusive sets.  An atom with no altloc is in every conformer.  P_L uses the
    shared atoms plus conformer L's atoms (present, given L), and the conformers are mixed by L's local occupancy
    Q_L (occupancy-weighted share of L's atoms near x):  P = sum_L Q_L P_L + (1 - sum_L Q_L) P_shared.
    Atoms with no altloc but occupancy < 1 (partial ligands, partial residues) are handled the same way, as one more
    such set.  (With occupancy='full', the default, every atom is taken at occupancy 1 and there are no sets.)
    Then the probe is rolled back: solvent = grey dilation of (1 - P) by the shrink radius, P_env = 1 - solvent.
    For a lone atom this puts P_env = 0.5 at about vdW + probe - shrink (1.9 A for carbon with the defaults); in
    crevices too narrow for the probe the envelope stays filled.
    weight = clip((P_env - lo) / (hi - lo), 0, 1); by default weight = P_env.  Returns (weight, info), the weight
    at every step-th point of the grid (size / step points per axis)."""
    cell = st.cell
    E = _envelope_atoms(st, size, sg, hydrogens, occupancy)
    tab, wt, finish, S = E['tab'], E['wt'], E['finish'], E['shared']
    R = tab['vdw'] + probe
    sig = np.sqrt(np.maximum(tab['b'] + b_add, 1.0) / (8 * np.pi ** 2))
    occ = tab['occ']
    cap = 1 - 1e-12
    logS = finish(_accumulate(cell, size, tab['xyz'][S], R[S], sig[S],
                              lambda p, i: [wt[S[i]] * np.log1p(-np.minimum(occ[S[i]] * p, cap))])[0])

    def set_grids():
        for I in E['sets'].values():
            g = _accumulate(cell, size, tab['xyz'][I], R[I], sig[I],
                            lambda p, i: [wt[I[i]] * np.log1p(-np.minimum(p, cap)), wt[I[i]] * occ[I[i]] * p,
                                          wt[I[i]] * p], nterms=3)
            for k in range(3):
                g[k] = finish(g[k])
            yield g

    P = _mix_conformers(logS, set_grids()).reshape(size)
    if shrink > 0:
        np.subtract(1, P, out=P)
        P = 1 - _dilate(P, cell, shrink, step)
        if sg is not None and sg.number != 1:          # the dilation's directions are not symmetric: average
            g = gemmi.FloatGrid(np.ascontiguousarray(P, dtype=np.float32), cell, sg)
            g.symmetrize_avg()
            P = np.array(g, dtype=float)
    else:
        P = np.ascontiguousarray(P[::step[0], ::step[1], ::step[2]])
    weight = np.clip((P - lo) / (hi - lo), 0, 1)
    info = dict(method='probe', occupancy=occupancy, n_atoms=E['n_atoms'],
                n_atoms_with_symmetry=E['n_atoms_with_symmetry'], hydrogens=hydrogens, conformer_sets=list(E['sets']),
                probe=probe, shrink=shrink, b_add=b_add, lo=lo,
                hi=hi, weight_mean=float(weight.mean()), weight_at_1=float((weight > 0.999).mean()),
                weight_at_0=float((weight < 0.001).mean()))
    return weight, info


def _envelope_atoms(st, size, sg, hydrogens, occupancy='full'):
    """The atoms an envelope is built from, shared by both methods:
      tab     the model's own atoms (atom_table);
      wt      per-atom symmetry weight: every envelope grid is a sum over atoms, so the model's own atoms are summed
              and `finish` sums the grid over the symmetry operators (an atom on a special position, kept once per
              distinct copy, counts copies / operators); all 1 without symmetry;
      shared  atoms with no altloc and full occupancy (in every conformer);
      sets    the mutually exclusive sets: one per altloc letter, plus the partial-occupancy atoms with no altloc.
    occupancy='full' (default): every atom as if at occupancy 1, every conformer and zero-occupancy atoms included,
    so all atoms are shared and there are no sets (the region the model can do something about).  'weighted': as
    modelled."""
    if occupancy not in ('full', 'weighted'):
        raise ValueError("occupancy must be 'full' or 'weighted', not %r" % (occupancy,))
    cell = st.cell
    tab0 = atom_table(st, hydrogens, keep_zero=occupancy == 'full')
    if occupancy == 'full':
        tab0['occ'] = np.ones(len(tab0['occ']))
        tab0['alt'] = [''] * len(tab0['alt'])
    tab = expand_symmetry(tab0, cell, sg)
    if 'src' in tab:
        n_ops = len(list(sg.operations()))
        wt = np.bincount(tab['src'], minlength=len(tab0['xyz'])) / n_ops
        finish = lambda a: _symmetrize_sum(a, size, cell, sg)
    else:
        wt, finish = np.ones(len(tab0['xyz'])), lambda a: a
    alt, occ = tab0['alt'], tab0['occ']
    blank = np.array([a == '' for a in alt], bool)
    sets = {L: np.where([a == L for a in alt])[0] for L in sorted(set(alt) - {''})}
    if (blank & (occ < 0.999)).any():
        sets['partial (no altloc)'] = np.where(blank & (occ < 0.999))[0]
    return dict(tab=tab0, wt=wt, finish=finish, shared=np.where(blank & (occ >= 0.999))[0], sets=sets,
                n_atoms=len(tab0['xyz']), n_atoms_with_symmetry=len(tab['xyz']))


def _mix_conformers(logS, set_grids):
    """P(x) inside, from log(1 - P) of the shared atoms (logS) and, per conformer set, [logL, num, den] (the set's own
    log(1 - P_L) and its occupancy-weighted and unweighted kernels; set_grids yields them one set at a time):
      P = sum_L Q_L P_L + (1 - sum_L Q_L) P_shared,  P_L = 1 - exp(logS + logL),  Q_L = num / den,
    renormalised where sum_L Q_L > 1.  Works in place (on a big cell's fine grid each array is ~1 GB)."""
    P = Qsum = None
    for g in set_grids:
        logL, Q, den = g                                 # Q = num / den where den > 1e-9, else 0
        g.clear()
        np.divide(Q, np.maximum(den, 1e-9), out=Q)
        Q[~(den > 1e-9)] = 0
        del den
        PL = logL                                        # P_L = -expm1(logS + logL)
        del logL
        PL += logS
        np.expm1(PL, out=PL)
        np.negative(PL, out=PL)
        PL *= Q
        if P is None:
            P, Qsum = PL, Q
        else:
            P += PL
            Qsum += Q
        del PL, Q
    P_shared = logS                                      # -expm1(logS)
    del logS
    np.expm1(P_shared, out=P_shared)
    np.negative(P_shared, out=P_shared)
    if P is not None:
        over = Qsum > 1
        if over.any():                                   # occupancies over 1 locally: renormalise
            np.divide(P, np.maximum(Qsum, 1), out=P, where=over)
            np.minimum(Qsum, 1, out=Qsum)
        del over
        np.subtract(1, Qsum, out=Qsum)                   # P += (1 - Qsum) P_shared
        Qsum *= P_shared
        P += Qsum
        del Qsum, P_shared
    else:
        P = P_shared
    np.clip(P, 0, 1, out=P)
    return P


# The fast envelope: Tc_maskify's pseudo-atoms.  log(solvent) is a sum of smooth atom-centred densities, which gemmi
# puts on the grid in C++, so there is no per-atom python loop and no dilation.
PSEUDO_ELEMENT = 'Tc'                                    # as in Tc_maskify: a smooth, heavy form factor


def _pseudo_rho(r, B):
    """Density of one pseudo-atom (IT92 form factor of PSEUDO_ELEMENT) at B, a distance r (A) from its centre."""
    c = gemmi.Element(PSEUDO_ELEMENT).it92
    r2 = np.asarray(r, dtype=float) ** 2
    B = np.asarray(B, dtype=float)
    out = c.c * (4 * np.pi / B) ** 1.5 * np.exp(-4 * np.pi ** 2 * r2 / B)
    for a, b in zip(c.a, c.b):
        out = out + a * (4 * np.pi / (b + B)) ** 1.5 * np.exp(-4 * np.pi ** 2 * r2 / (b + B))
    return out


def _pseudo_b0(r50):
    """The pseudo-atom B at which a lone atom at B = 0 leaves 1 % solvent at its centre and 50 % at r50 (Tc_maskify
    fixed 1 % at the centre): rho(r50) / rho(0) = ln 2 / ln 100.  Solved by bisection for each distinct r50."""
    u, inv = np.unique(np.round(np.asarray(r50, float), 4), return_inverse=True)
    target = np.log(2) / np.log(100)
    lo, hi = np.full(len(u), 0.5), np.full(len(u), 5000.0)
    for _ in range(60):
        mid = np.sqrt(lo * hi)
        low = _pseudo_rho(u, mid) / _pseudo_rho(0.0, mid) < target
        lo, hi = np.where(low, mid, lo), np.where(low, hi, mid)
    return np.sqrt(lo * hi)[inv]


def _pseudo_density(cell, size, xyz, B, weights):
    """sum_i weights_i rho(x - x_i; B_i) on the whole-cell P1 grid of `size` (gemmi, real space), flat."""
    st = gemmi.Structure()
    st.cell = cell
    st.spacegroup_hm = 'P 1'
    m, ch = gemmi.Model('1'), gemmi.Chain('T')
    el = gemmi.Element(PSEUDO_ELEMENT)
    for k, (x, b, w) in enumerate(zip(xyz, B, weights)):
        if w == 0:
            continue
        r = gemmi.Residue()
        r.name, r.seqid = 'PSE', gemmi.SeqId(k + 1, ' ')
        a = gemmi.Atom()
        a.name, a.element, a.pos, a.occ, a.b_iso = 'X', el, gemmi.Position(*x), float(w), float(b)
        r.add_atom(a)
        ch.add_residue(r)
    m.add_chain(ch)
    st.add_model(m)
    st.setup_cell_images()
    dc = gemmi.DensityCalculatorX()
    dc.grid.unit_cell = cell
    dc.grid.spacegroup = P1
    dc.grid.set_size(*size)
    dc.blur = 0.0
    if len(ch):
        dc.add_model_density_to_grid(st[0])
    return np.array(dc.grid, dtype=float).ravel()


def _fast_envelope(st, size, sg=None, probe=1.1, shrink=0.9, b_add=0.0, hydrogens=False, lo=0.0, hi=1.0,
                   occupancy='full'):
    """The fast envelope, Tc_maskify's recipe with the probe envelope's parameters.
    Each atom is a smooth pseudo-atom: its solvent is exp(-w_i rho(x - x_i; B_i)), so a lone atom leaves solvent
    1/2 at r50 = vdW + probe - shrink (the probe envelope's 0.5 point; 1.9 A for carbon) and, at B = 0, 1 % at its
    centre (Tc_maskify's choice).  B_i = B0(r50) + the atom's B + b_add widens the edge for mobile atoms; w_i keeps
    the 0.5 point at r50.  Atoms are combined as in the probe envelope (independent atoms: log(1 - P) adds up;
    with occupancy='weighted', altloc letters and partial-occupancy atoms as mutually exclusive sets mixed by local
    occupancy; with 'full', the default, every atom at occupancy 1).
    No probe is rolled: a crevice fills only as far as its neighbours' tails add up, so narrow gaps between two
    atoms stay more open than in the probe envelope, while pockets surrounded by many atoms fill.
    Returns (weight, info) as envelope_mask."""
    cell = st.cell
    E = _envelope_atoms(st, size, sg, hydrogens, occupancy)
    tab, wt, finish, S = E['tab'], E['wt'], E['finish'], E['shared']
    r50 =np.maximum(tab['vdw'] + probe - shrink, 0.5)
    B = _pseudo_b0(r50) + np.maximum(tab['b'], 0.0) + b_add
    B = np.maximum(B, 1.0)
    w = np.log(2) / _pseudo_rho(r50, B) * wt
    occ = tab['occ']
    dens = lambda I, v: finish(_pseudo_density(cell, size, tab['xyz'][I], B[I], v))
    logS = dens(S, w[S])
    np.negative(logS, out=logS)

    def set_grids():
        for I in E['sets'].values():
            den = dens(I, w[I])                          # the set's own -log(1 - P_L), also its kernel
            yield [np.negative(den), dens(I, occ[I] * w[I]), den]

    P = _mix_conformers(logS, set_grids()).reshape(size)
    weight = np.clip((P - lo) / (hi - lo), 0, 1)
    info = dict(method='fast', occupancy=occupancy, n_atoms=E['n_atoms'],
                n_atoms_with_symmetry=E['n_atoms_with_symmetry'], hydrogens=hydrogens, conformer_sets=list(E['sets']),
                probe=probe, shrink=shrink, b_add=b_add, lo=lo,
                hi=hi, pseudo_b0_carbon=float(_pseudo_b0([max(1.7 + probe - shrink, 0.5)])[0]),
                weight_mean=float(weight.mean()), weight_at_1=float((weight > 0.999).mean()),
                weight_at_0=float((weight < 0.001).mean()))
    return weight, info


def resample_map(path, cell, size):
    """A CCP4 map (any grid, whole cell or a box) interpolated (trilinear, periodic) onto a whole-cell grid of `size`
    for `cell`.  Points the map does not cover are 0 (vacuum).  The map's cell must match."""
    m = gemmi.read_ccp4_map(path)
    m.setup(float('nan'))
    c = m.grid.unit_cell
    if (max(abs(a / b - 1) for a, b in zip(c.parameters[:3], cell.parameters[:3])) > 0.005
            or max(abs(a - b) for a, b in zip(c.parameters[3:], cell.parameters[3:])) > 0.5):
        raise ValueError('map %s cell %s does not match the data cell %s' % (path, c.parameters, cell.parameters))
    src = np.nan_to_num(np.array(m.grid), nan=0.0)
    ns = np.array(src.shape)
    u = np.indices(size).reshape(3, -1).T / np.array(size, float) * ns
    i0 = np.floor(u).astype(int)
    t = u - i0
    out = np.zeros(len(u))
    for dx in (0, 1):
        for dy in (0, 1):
            for dz in (0, 1):
                w = (t[:, 0] if dx else 1 - t[:, 0]) * (t[:, 1] if dy else 1 - t[:, 1]) * (t[:, 2] if dz else 1 - t[:, 2])
                out += w * src[(i0[:, 0] + dx) % ns[0], (i0[:, 1] + dy) % ns[1], (i0[:, 2] + dz) % ns[2]]
    return out.reshape(size)


def _fft_size(n):
    """The smallest even number >= n with no prime factor above 5."""
    m = int(n) + (int(n) % 2)
    while True:
        k = m
        for p in (2, 3, 5):
            while k % p == 0:
                k //= p
        if k == 1:
            return m
        m += 2


def _moved(st, cell_box, shift):
    """A P1 copy of st in the box cell, positions shifted by -shift (Cartesian)."""
    s = st.clone()
    s.cell = cell_box
    s.spacegroup_hm = 'P 1'
    for ch in s[0]:
        for r in ch:
            for a in r:
                a.pos = gemmi.Position(a.pos.x - shift.x, a.pos.y - shift.y, a.pos.z - shift.z)
    s.setup_cell_images()
    return s


def p1_box_maps(sel, env_model, fcalc_model, fofc, cell, size, margin, fcd, sample_rate, envelope_kw, squash,
                fcalc_scale, fofc_scale, addback_map=None):
    """One molecule in vacuum: the box around sel (margin A) on the crystal cell's own grid, NOT cut from the periodic
    P1 map.  A molecule can be longer than a cell edge (molecules interleave), so a box cut from the periodic map
    would hold the molecule's own lattice image (or cut the molecule off).  Here
      - the added-back Fcalc is computed for this one copy in a P1 cell the size of the box (F000 kept, vacuum 0;
        the margin keeps its periodic images out of reach),
      - the envelope is this one copy's,
      - Fo-Fc is the crystal map read at the same grid points.
    Returns (maps dict, info dict with the box's first grid index and size on the cell's grid)."""
    n = np.array(size)
    fb = sel.calculate_fractional_box(margin=margin)
    i0 = np.floor(np.array(fb.minimum.tolist()) * n).astype(int)
    i1 = np.ceil(np.array(fb.maximum.tolist()) * n).astype(int)
    m = np.array([_fft_size(x) for x in i1 - i0 + 1])   # even (the half-l transform needs it), small factors
    step = np.array(cell.parameters[:3]) / n
    cell_box = gemmi.UnitCell(*(m * step), *cell.parameters[3:])
    shift = cell.orthogonalize(gemmi.Fractional(*(i0 / n)))
    idx = np.ix_(*[(i0[k] + np.arange(m[k])) % n[k] for k in range(3)])
    fofc_b = fofc[idx]
    if addback_map:
        fcalc_b = resample_map(addback_map, cell, size)[idx]
    else:
        fcalc_b, _ = molecule_fcalc_map(_moved(fcalc_model, cell_box, shift), tuple(m), fcd, sample_rate)
    if squash:
        w_b, _ = envelope_mask(_moved(env_model, cell_box, shift), tuple(m), sg=None, **envelope_kw)
    else:
        w_b = np.ones(tuple(m))
    final_b = fcalc_scale * fcalc_b + fofc_scale * w_b * fofc_b
    vox = cell.volume / np.prod(n)
    info = dict(margin=margin, first_index=[int(x) for x in i0], size=[int(x) for x in m], sampling=[int(x) for x in n],
                span_cells=[float(x) for x in m / n], electrons_fcalc=float(fcalc_b.sum() * vox),
                electrons_final=float(final_b.sum() * vox))
    return dict(final=final_b, fofc=fofc_b, weight=w_b, fcalc=fcalc_b), info


def write_box_map(arr, cell, sampling, first_index, path):
    """Write a box map in the model's frame: header cell = the crystal cell, grid sampling = the cell's, start index
    = first_index (as mapmask / map_box keep_origin do).  The box may extend past one cell."""
    shape = np.array(arr.shape)
    cell_box = gemmi.UnitCell(*(shape * np.array(cell.parameters[:3]) / np.array(sampling)), *cell.parameters[3:])
    ccp4 = gemmi.Ccp4Map()
    ccp4.grid = gemmi.FloatGrid(np.ascontiguousarray(arr, dtype=np.float32), cell_box, P1)
    ccp4.update_ccp4_header()
    for k in range(3):
        ccp4.set_header_i32(5 + k, int(first_index[k]))      # NCSTART, NRSTART, NSSTART
        ccp4.set_header_i32(8 + k, int(sampling[k]))         # NX, NY, NZ: grid sampling of the cell
        ccp4.set_header_float(11 + k, float(cell.parameters[k]))
    ccp4.write_ccp4_map(path)


def read_box_map(path):
    """A box map as written by write_box_map: (array, first index, sampling, cell)."""
    m = gemmi.read_ccp4_map(path)
    arr = np.array(m.grid, copy=True)
    return (arr, [m.header_i32(5 + k) for k in range(3)], [m.header_i32(8 + k) for k in range(3)],
            gemmi.UnitCell(*[m.header_float(11 + k) for k in range(6)]))


def write_map(arr, cell, path, box=None, sg=None):
    """Write a whole-cell CCP4 map (header space group sg, default P1); with box (a FractionalBox), only that box."""
    ccp4 = gemmi.Ccp4Map()
    ccp4.grid = gemmi.FloatGrid(np.ascontiguousarray(arr, dtype=np.float32), cell, sg or P1)
    ccp4.update_ccp4_header()
    if box is not None:
        ccp4.set_extent(box)
    ccp4.write_ccp4_map(path)


def _hkl_key(h):
    h = np.asarray(h, np.int64)
    return ((h[:, 0] + 1024) * 2048 + (h[:, 1] + 1024)) * 2048 + (h[:, 2] + 1024)


def match_reflections(hkl_out, hkl_in, sg_in):
    """For each Miller index of hkl_out, the row of hkl_in holding a symmetry (or Friedel) equivalent under sg_in's
    point group, or -1."""
    keys = _hkl_key(hkl_in)
    order = np.argsort(keys)
    sk = keys[order]
    found = np.full(len(hkl_out), -1, np.int64)
    for op in sg_in.operations().sym_ops:
        Rm = np.array(op.rot, float) / gemmi.Op.DEN
        for sgn in (1, -1):
            h2 = np.rint(sgn * (np.asarray(hkl_out, float) @ Rm)).astype(np.int64)
            k2 = _hkl_key(h2)
            pos = np.clip(np.searchsorted(sk, k2), 0, len(sk) - 1)
            hit = (sk[pos] == k2) & (found < 0)
            found[hit] = order[pos[hit]]
    return found


def write_mtz(path, final, cell, sg, dmin, data, k, fofc_scale, labels, with_f000=True):
    """Structure factors of the final map (crystal space group sg, or P1) to dmin as an mtz: amplitude, phase, an
    approximate sigma (fofc_scale x sigF / k of the matching input reflection: the edited Fo-Fc carries the noise)
    and the input free flag of the matching reflection.  With with_f000, the 0 0 0 term (the map's electrons) is the
    first reflection.  labels: dict f, sigf, phi, free."""
    grid = gemmi.FloatGrid(np.ascontiguousarray(final, dtype=np.float32), cell, sg)
    fphi = gemmi.transform_map_to_f_phi(grid, half_l=True)
    hkl = gemmi.make_miller_array(cell, sg, dmin, 0, True).astype(np.int32)
    if with_f000:
        hkl = np.vstack([np.zeros((1, 3), np.int32), hkl])
    F = fphi.get_value_by_hkl(hkl)
    row = match_reflections(hkl, data['hkl'], data['sg'])
    ok = row >= 0
    sig = np.full(len(hkl), np.nan)
    sig[ok] = fofc_scale * data['sigF'][row[ok]] / k[row[ok]]
    free = np.full(len(hkl), np.nan)
    free[ok] = data['flags'][row[ok]]
    mtz = gemmi.Mtz(with_base=True)
    mtz.spacegroup = sg
    mtz.add_dataset('localFobs')
    mtz.set_cell_for_all(cell)
    cols = [(labels['f'], 'F'), (labels['sigf'], 'Q'), (labels['phi'], 'P')]
    if labels.get('free') and np.isfinite(free).any():
        cols.append((labels['free'], 'I'))
    for lab, typ in cols:
        mtz.add_column(lab, typ)
    arr = [hkl.astype(float), np.abs(F)[:, None], sig[:, None], np.degrees(np.angle(F))[:, None]]
    if len(cols) == 4:
        arr.append(free[:, None])
    mtz.set_data(np.hstack(arr).astype(np.float32))
    mtz.history = ['localFobs %s: edited absolute-scale density (vacuum 0) as structure factors' % __version__]
    mtz.write_to_file(path)
    return dict(n_reflections=int(len(hkl)), n_matched=int(ok.sum()), F000=float(F[0].real) if with_f000 else None)


# ---------------------------------------------------------------------------------------------------- the whole procedure

def prepare_model(st, hydrogens='auto', monlib=None, download_dir='pdbredo'):
    """Riding H for a model that has none (phenix models usually carry theirs; PDB-REDO's do not).
    Returns (number of H, note)."""
    n_have = sum(1 for ch in st[0] for r in ch for a in r if a.is_hydrogen())
    if hydrogens == 'no':
        return n_have, 'not added (hydrogens=no)'
    if n_have and hydrogens == 'auto':
        return n_have, 'kept the %d H in the model file' % n_have
    try:
        mon, note = monomer_dir_for(st, monlib, os.path.join(download_dir, 'monomers'))
        n, missing = add_hydrogens(st, mon)
    except Exception as e:
        if hydrogens == 'yes':
            raise
        return n_have, 'H not added: %s' % e
    return n, 'riding H added (%s)' % note + ('; none on %s (not in the library)' % ' '.join(missing) if missing else '')


def run(pdb_id=None, chain=None, cif=None, mtz=None, p1=False, outdir='localFobs_out', download_dir='pdbredo',
        fobs_label=None, sigf_label=None, fcalc_label=None, phicalc_label=None, free_label=None, free_value=None,
        waters='none', ligands=True, water_dist=3.5, free='exclude', region='molecule',
        squash=True, fofc_scale=1.0, fcalc_scale=1.0,
        envelope='fast', probe=1.1, shrink=0.9, mask_b_add=0.0, mask_hydrogens=False, mask_lo=0.0, mask_hi=1.0,
        mask_occupancy='full',
        addback_model=None, addback_map=None, fcalc_dmin=None,
        mtz_out=True, f_out='FP', sigf_out='SIGFP', phi_out='PHIFP', free_out='FREE', with_f000=True,
        box_margin=10.0, write_all=True, sample_rate=3.0,
        hydrogens='auto', monlib=None, tls='auto', fc_source='gemmi', d_fit=None, verbose=True):
    """Make the edited map and its structure factors.  Give pdb_id (fetched from PDB-REDO) or cif + mtz (PDB-REDO,
    refmac or phenix.refine output; the model file may be mmCIF or PDB).

    What to keep
      chain         auth chain ID(s) to keep: 'A', 'A,B'; None (default) = every chain
      p1            False (default): the whole crystal, symmetry copies included, in the crystal's space group;
                    True: one copy of the selection only, no symmetry mates, in P1
      waters        'none' | 'chain' (filed under the chains) | 'all' | 'near' (any symmetry image within water_dist A)
      ligands       keep the non-polymer residues filed under the chains (default True)
      region        'molecule' (default): the selection's own density;  'solvent': the inverse, the region outside the
                    selection's envelope (1 - envelope), holding the observed density minus the selected atoms:
                    Fo-Fc + the atoms not selected (waters, unless waters= puts them in the selection) + the bulk
                    solvent model, F000 included.  Needs the crystal's symmetry (not p1).
    Input data (labels found automatically when not given; refmac / PDB-REDO and phenix.refine names known)
      fobs_label, sigf_label, free_label, free_value, fcalc_label / phicalc_label (the program's total-model Fcalc,
      used for the absolute scale; without one, the scale is fitted to Fobs)
      free          'exclude' (default: free-set reflections left out of Fo-Fc) | 'include'
    Editing
      squash        True (default): Fo-Fc is kept only inside the envelope; False: all of it is kept
      fofc_scale    multiplies the kept Fo-Fc;  fcalc_scale multiplies the added-back density
    Envelope (the weight on Fo-Fc): probability of being inside the molecule
      envelope      'fast' (default): Tc_maskify-style pseudo-atoms, seconds; 'probe': the solvent-excluded surface
                    with the probe rolled (fills narrow crevices better; minutes on a big cell)
      probe         solvent probe radius, A (default 1.1, as in bulk-solvent masks)
      shrink        shrink radius, A (default 0.9); a lone atom's envelope ends near vdW + probe - shrink
      mask_b_add    A^2 added to every atom's B for the envelope (softer, wider edge)
      mask_hydrogens  include H atoms in the envelope (default False, as in bulk-solvent masks)
      mask_lo/hi    weight = clip((P - lo) / (hi - lo), 0, 1)
      mask_occupancy  'full' (default): every atom as if at occupancy 1, all conformers present: the voxels the
                    model could do anything about (the added-back Fcalc keeps the real occupancies, so weighting
                    Fo-Fc by occupancy as well would count it twice);  'weighted': the modelled occupancies, altlocs
                    as mutually exclusive sets
    Added-back density (default: Fcalc of the selected atoms of the refined model)
      addback_model another coordinate file to add back instead (same cell; the envelope then follows its atoms)
      addback_map   a CCP4 map with vacuum at 0 to add back instead (same cell); with region='solvent', a solvent
                    model map (absolute scale) to use instead of the atoms not selected + bulk solvent
      fcalc_dmin    resolution of the added-back Fcalc (default: the data's d_min)
    Output
      outdir, box_margin (also write maps boxed this many A around the selection; 0 = whole cell only),
      write_all (also the Fo-Fc, weight and added-back maps), mtz_out (True = <prefix>_localFobs.mtz, a path, or
      False), f_out / sigf_out / phi_out / free_out (its labels), with_f000 (write the 0 0 0 reflection)
    Model preparation
      hydrogens     'auto' (keep H in the file, else add riding H) | 'yes' | 'no';  monlib (a monomer library)
      tls           'auto' (add the cif's TLS to its B-factors if that matches the model Fcalc better) | 'add' | 'no'
      fc_source     'gemmi' (default): Fo-Fc against our own Fcalc of the model; 'refmac': against the mtz's
    Returns dict(maps=dict(final, fofc, weight, fcalc), summary=dict, files=list, ...)."""
    if region not in ('molecule', 'solvent'):
        raise ValueError("region must be 'molecule' or 'solvent', not %r" % (region,))
    if region == 'solvent' and p1:
        raise ValueError("region='solvent' needs the crystal's symmetry: the other copies are not solvent (p1=False)")
    if region == 'solvent' and addback_model:
        raise ValueError("region='solvent' takes addback_map (a solvent model map), not addback_model")
    if pdb_id is not None and (cif is None or mtz is None):
        cif, mtz = fetch_pdbredo(pdb_id, download_dir)
    chains = parse_chains(chain)
    tag = (pdb_id or os.path.splitext(os.path.basename(cif))[0]).lower()
    tag += ('_' + ''.join(chains) if chains else '') + ('_P1' if p1 else '') + ('_solvent' if region == 'solvent' else '')
    os.makedirs(outdir, exist_ok=True)
    say = print if verbose else (lambda *a, **k: None)

    st = gemmi.read_structure(cif)
    st.setup_entities()
    data = read_reflections(mtz, fobs_label, sigf_label, fcalc_label, phicalc_label, free_label, free_value)
    hkl, Fo, Fc, isfree, cell, sg, dmin = (data[k] for k in ('hkl', 'Fo', 'Fc', 'isfree', 'cell', 'sg', 'dmin'))
    st.cell = cell
    st.spacegroup_hm = sg.hm
    st.setup_cell_images()
    inv_d2 = cell.calculate_1_d2_array(hkl)
    say('# %s: %s, cell %s, d_min %.3f, %d reflections (%d free); columns %s'
        % (tag, sg.hm, ' '.join('%.3f' % x for x in cell.parameters), dmin, len(hkl), isfree.sum(),
           ' '.join('%s=%s' % kv for kv in data['labels'].items() if kv[1])))
    if Fc is None and fc_source != 'gemmi':
        raise ValueError("fc_source='refmac' needs a model Fcalc column in the mtz")

    # 1. the model as the refinement program had it: riding H, and the TLS part of the B-factors.  Each candidate
    #    is compared with the program's total-model Fcalc (noise-free) and the closest one is kept.
    groups = read_tls(cif) if tls != 'no' else []
    variants = []
    if tls != 'add' or not groups:
        variants.append(('B as read', None))
    if groups and (Fc is not None or tls == 'add'):
        variants.append(('TLS added', groups))
    d_fit = d_fit or max(3.0, 1.25 * dmin)
    best = None
    for label, g in variants:
        s = st.clone()
        n_tls = apply_tls(s, g) if g else 0
        n_h, h_note = prepare_model(s, hydrogens, monlib, download_dir)
        Fa_ = model_fcalc(s, hkl, dmin)
        sc_ = fit_scale(hkl, inv_d2, Fc, Fa_, d_fit)[1] if Fc is not None else dict(R_fit=None)
        say('# model with %s (%d atoms given TLS; %s)%s' % (label, n_tls, h_note,
            '' if Fc is None else ': R(|Fcalc_total|/k vs |F_atoms|) %.4f' % sc_['R_fit']))
        if best is None or (Fc is not None and sc_['R_fit'] < best[3]['R_fit']):
            best = (s, Fa_, None, sc_, n_h, h_note, label, n_tls)
    st, Fa, _, sc, n_h, h_note, tls_used, n_tls = best
    sc.update(tls_groups=len(groups), tls_used=tls_used, tls_atoms=n_tls)

    # 2. absolute scale k(h): from the program's total-model Fcalc if there is one, else from Fobs
    meas = np.isfinite(Fo) & (Fo > 0)
    work = meas & ~isfree
    Fmask, solvent_fraction = mask_fcalc(st, hkl, dmin)
    if Fc is not None:
        meas &= np.isfinite(np.abs(Fc))
        work &= np.isfinite(np.abs(Fc))
        kscale, scj, k_sol, B_sol = fit_scale_bulk(hkl, inv_d2, Fc, Fa, Fmask, d_fit)
        scale_from = data['labels']['fcalc']
    else:
        kscale, scj, k_sol, B_sol = fit_scale_bulk_obs(hkl, inv_d2, Fo, work, Fa, Fmask)
        scale_from = data['labels']['fobs'] + ' (no model Fcalc column)'
    sc.update(scale_from=scale_from, k0_all=scj['k0'], beta_all=scj['beta'], B_iso_all=scj['B_iso'],
              R_fit_all=scj['R_fit_all'], bulk_k_sol=k_sol, bulk_B_sol=B_sol, solvent_fraction=solvent_fraction)
    bulk = k_sol * np.exp(-B_sol * inv_d2 / 4.0) * Fmask
    if fc_source == 'gemmi':
        # our atoms (the same ones added back) + the bulk solvent at low resolution: the program's own
        # (Fcalc_total / k - F_atoms) if there is one, else our fitted flat bulk; cosine taper from d 5 A to 3 A
        dd = 1.0 / np.sqrt(np.maximum(inv_d2, 1e-12))
        taper = 0.5 - 0.5 * np.cos(np.pi * np.clip((dd - 3.0) / 2.0, 0, 1))
        prog_bulk = np.where(np.isfinite(np.abs(Fc)), Fc / kscale - Fa, bulk) if Fc is not None else bulk
        Fmodel = Fa + taper * prog_bulk
    else:
        Fmodel = Fc / kscale
    Fo_abs = Fo / kscale
    R = lambda s: float(np.abs(Fo_abs[s] - np.abs(Fmodel[s])).sum() / Fo_abs[s].sum())
    sc.update(fc_source=fc_source, R_work=R(work), R_free=R(meas & isfree) if (meas & isfree).any() else None,
              R_work_program=(float(np.abs(Fo[work] - np.abs(Fc[work])).sum() / Fo[work].sum()) if Fc is not None
                              else None))
    say('# scale from %s: k0 %.4g, isotropic B %.2f A^2, bulk k_sol %.3f B_sol %.1f; R(fit) %.4f'
        % (scale_from, sc['k0_all'], sc['B_iso_all'], k_sol, B_sol, sc['R_fit_all']))
    if sc.get('R_fit') is not None and sc['R_fit'] > 0.06:
        say("# WARNING: our Fcalc of the model differs from the program's (R_fit %.3f > 0.06); the subtracted and "
            "added-back models are less certain for this entry" % sc['R_fit'])
    say('# R work %.4f free %s against the %s model%s'
        % (sc['R_work'], 'n/a' if sc['R_free'] is None else '%.4f' % sc['R_free'], fc_source,
           '' if Fc is None else ' (program: work %.4f)' % sc['R_work_program']))
    shells = shell_table(inv_d2, {'Fo_over_Fmodel': (np.where(meas, Fo_abs, np.nan), np.where(meas, np.abs(Fmodel), np.nan)),
                                  'R_work': (np.where(work, np.abs(Fo_abs - np.abs(Fmodel)), np.nan), np.where(work, Fo_abs, np.nan))})

    # 3-4. unweighted Fo-Fc over the whole cell
    keep = (work if free == 'exclude' else meas) & np.isfinite(Fo_abs)
    phase = np.where(np.abs(Fmodel) > 0, Fmodel / np.maximum(np.abs(Fmodel), 1e-30), 0)
    dF = np.where(keep, (Fo_abs - np.abs(Fmodel)) * phase, 0)
    fofc, size = difference_map(cell, sg, hkl, dF, sample_rate)
    vox = cell.volume / fofc.size
    out_sg = P1 if p1 else sg
    map_sg = None if p1 else sg

    # 5-6. the selection, its envelope and the added-back density
    sel, selinfo = select_molecule(st, chains, waters=waters, ligands=ligands, water_dist=water_dist, p1=p1)
    env_model = sel
    fcd = fcalc_dmin or dmin
    if addback_map:
        fcalc = resample_map(addback_map, cell, size)
        f000 = float(fcalc.sum() * vox)
        addback = 'map %s' % addback_map
    elif region == 'solvent':
        # the observed density minus the selected atoms, apart from Fo-Fc: the atoms not selected + the bulk solvent
        # (Fmodel - F_atoms: the program's bulk where it has one, else ours, as subtracted in Fo-Fc), whose F000 is
        # the fitted flat model's, k_sol x the solvent volume
        rho_all, f000_all = molecule_fcalc_map(st, size, fcd, sample_rate, sg=sg)
        rho_sel, f000_sel = molecule_fcalc_map(sel, size, fcd, sample_rate, sg=sg)
        dB = Fmodel - Fa
        # like the atoms' Fcalc, the bulk model is complete: reflections missing from the mtz (beamstop, edges)
        # get our fitted bulk, tapered as in Fmodel; without the low-order terms the solvent level would sink
        # toward the cell's mean
        hkl_all = gemmi.make_miller_array(cell, sg, fcd, 0, True).astype(np.int32)
        hm = hkl_all[match_reflections(hkl_all, hkl, sg) < 0]
        inv_m = cell.calculate_1_d2_array(hm)
        taper_m = 0.5 - 0.5 * np.cos(np.pi * np.clip((1.0 / np.sqrt(np.maximum(inv_m, 1e-12)) - 3.0) / 2.0, 0, 1))
        Fm_m = mask_fcalc(st, hm, dmin)[0] if len(hm) else np.zeros(0, complex)
        rho_bulk, size_b = difference_map(
            cell, sg, np.vstack([hkl, hm]),
            np.concatenate([np.where(np.isfinite(dB), dB, 0), taper_m * k_sol * np.exp(-B_sol * inv_m / 4.0) * Fm_m]),
            sample_rate)
        if tuple(size_b) != tuple(size):
            raise RuntimeError('bulk-solvent map grid %s differs from the Fo-Fc grid %s' % (size_b, size))
        f000_bulk = k_sol * solvent_fraction * cell.volume
        fcalc = rho_all - rho_sel + rho_bulk + f000_bulk / cell.volume
        del rho_all, rho_sel, rho_bulk
        f000 = f000_all - f000_sel + f000_bulk
        addback = ('atoms not selected + bulk solvent (k_sol %.3f, B_sol %.1f, %.0f e; %d reflections missing from '
                   'the mtz filled)' % (k_sol, B_sol, f000_bulk, len(hm)))
    else:
        src = sel
        addback = 'Fcalc of the selected atoms'
        if addback_model:
            ab = gemmi.read_structure(addback_model)
            ab.setup_entities()
            ab.cell = cell
            ab.spacegroup_hm = sg.hm
            ab.setup_cell_images()
            prepare_model(ab, hydrogens, monlib, download_dir)
            src, _ = select_molecule(ab, chains, waters=waters, ligands=ligands, water_dist=water_dist, p1=p1)
            env_model = src
            addback = 'Fcalc of %s' % addback_model
        fcalc, f000 = molecule_fcalc_map(src, size, fcd, sample_rate, sg=map_sg)
    if squash:
        weight, minfo = envelope_mask(env_model, size, sg=map_sg, probe=probe, shrink=shrink, b_add=mask_b_add,
                                      hydrogens=mask_hydrogens, lo=mask_lo, hi=mask_hi, method=envelope,
                                      occupancy=mask_occupancy)
        if region == 'solvent':
            np.subtract(1, weight, out=weight)
    else:
        weight, minfo = np.ones(size), dict(squash=False)

    # 7. combine.  molecule: the selection's Fcalc + its envelope's share of Fo-Fc.  solvent: everything outside the
    #    selection's envelope (the solvent model as well as Fo-Fc), so the selection's region is 0.
    squashed = weight * fofc
    if region == 'solvent':
        final = fcalc_scale * weight * fcalc + fofc_scale * squashed
    else:
        final = fcalc_scale * fcalc + fofc_scale * squashed
    vac = weight < 1e-3
    bulk_region = weight > 0.999
    summary = dict(id=tag, version=__version__, cif=cif, mtz=mtz, labels=data['labels'], spacegroup=sg.hm,
                   output_spacegroup=out_sg.hm, p1=p1, cell=list(cell.parameters), d_min=dmin, grid=list(size),
                   grid_spacing=[cell.parameters[i] / size[i] for i in range(3)],
                   n_reflections=int(len(hkl)), n_measured=int(meas.sum()), n_free=int(isfree.sum()), free=free,
                   scale=sc, shells=shells, hydrogens=dict(n=n_h, note=h_note), selection=selinfo, waters=waters,
                   ligands=ligands, region=region, squash=squash, envelope=minfo, fofc_scale=fofc_scale,
                   fcalc_scale=fcalc_scale, addback=addback, fcalc_dmin=fcd,
                   electrons_selection_one_copy=float(electron_count(sel)),
                   F000_addback=float(f000), electrons_addback_map=float(fcalc.sum() * vox),
                   electrons_squashed_fofc=float(squashed.sum() * vox), electrons_final=float(final.sum() * vox),
                   final_min=float(final.min()), final_max=float(final.max()), final_mean=float(final.mean()),
                   vacuum_mean=float(final[vac].mean()) if squash and vac.any() and region == 'molecule' else None,
                   vacuum_rms=(float(np.sqrt((final[vac] ** 2).mean())) if squash and vac.any() and region == 'molecule'
                               else None))
    if region == 'solvent':
        # the density where the solvent weight is 1: the bulk solvent level and its spread
        summary.update(solvent_fraction_weight_1=float(bulk_region.mean()),
                       solvent_mean=float(final[bulk_region].mean()) if bulk_region.any() else None,
                       solvent_rms=float(final[bulk_region].std()) if bulk_region.any() else None,
                       bulk_k_sol=float(k_sol), bulk_B_sol=float(B_sol))
    say('# selection: chains %s, %d waters, %d ligands; %.1f electrons per copy; envelope %s'
        % (' '.join(selinfo['chains']), selinfo['n_waters'], selinfo['n_ligands'], summary['electrons_selection_one_copy'],
           '%s, probe %.2f shrink %.2f B+%.0f, occupancy %s%s' % (envelope, probe, shrink, mask_b_add, mask_occupancy,
                                                                ', inverted (solvent region)' if region == 'solvent'
                                                                else '') if squash
           else 'off (all Fo-Fc kept)'))
    say('# added back: %s (x %.3g); Fo-Fc x %.3g adds %.1f e; final map %.2f .. %.2f e/A^3%s'
        % (addback, fcalc_scale, fofc_scale, fofc_scale * summary['electrons_squashed_fofc'], summary['final_min'],
           summary['final_max'], '' if summary['vacuum_mean'] is None else
           ', vacuum %.4f +- %.4f' % (summary['vacuum_mean'], summary['vacuum_rms'])))
    if summary.get('solvent_mean') is not None:
        say('# solvent region (weight 1, %.1f %% of the cell): %.4f +- %.4f e/A^3'
            % (100 * summary['solvent_fraction_weight_1'], summary['solvent_mean'], summary['solvent_rms']))

    files = []
    maps = dict(final=final, fofc=fofc, weight=weight, fcalc=fcalc)
    prefix = '%s_%.2fA' % (tag, dmin)                 # e.g. 1u7r_1.15A, like <pdb_ID>_<Resolution>A
    box, box_maps = None, None
    if box_margin and p1:
        box_maps, summary['box'] = p1_box_maps(
            sel, env_model, src if not addback_map else None, fofc, cell, size, box_margin, fcd, sample_rate,
            dict(probe=probe, shrink=shrink, b_add=mask_b_add, hydrogens=mask_hydrogens, lo=mask_lo, hi=mask_hi,
                 method=envelope, occupancy=mask_occupancy),
            squash, fcalc_scale, fofc_scale, addback_map)
    elif box_margin and region == 'molecule':           # the solvent region fills the cell: no box
        box = sel.calculate_fractional_box(margin=box_margin)
        summary['box'] = dict(margin=box_margin, span_cells=[float(b - a) for a, b in
                                                             zip(box.minimum.tolist(), box.maximum.tolist())])
    for name in (('final', 'fofc', 'weight', 'fcalc') if write_all else ('final',)):
        p = os.path.join(outdir, '%s_%s.ccp4' % (prefix, name))
        write_map(maps[name], cell, p, sg=out_sg)
        files.append(p)
        pb = os.path.join(outdir, '%s_%s_box.ccp4' % (prefix, name))
        if box_maps is not None:
            write_box_map(box_maps[name], cell, size, summary['box']['first_index'], pb)
            files.append(pb)
        elif box is not None:
            write_map(maps[name], cell, pb, box, sg=out_sg)
            files.append(pb)
    if mtz_out:
        pm = mtz_out if isinstance(mtz_out, str) else os.path.join(outdir, '%s_localFobs.mtz' % prefix)
        summary['mtz'] = write_mtz(pm, final, cell, out_sg, fcd, data, kscale, fofc_scale,
                                   dict(f=f_out, sigf=sigf_out, phi=phi_out, free=free_out), with_f000)
        files.append(pm)
    pm = os.path.join(outdir, '%s_selection.cif' % prefix)
    sel.make_mmcif_document().write_file(pm)
    files.append(pm)
    ps = os.path.join(outdir, '%s_summary.json' % prefix)
    with open(ps, 'w') as f:
        json.dump(summary, f, indent=1)
    files.append(ps)
    say('# wrote ' + ' '.join(files))
    reflections = dict(hkl=hkl, k=kscale, Fo_abs=Fo_abs, Fmodel=Fmodel, isfree=isfree)
    return dict(maps=maps, box_maps=box_maps, summary=summary, files=files, molecule=sel, reflections=reflections,
                _structure=st)
