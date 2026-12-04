"""Command line:  python -m localFobs 1u7r [options]     (python -m localFobs -h for the list)"""
import argparse

from .core import run, __version__


def build_parser(prog='localFobs'):
    p = argparse.ArgumentParser(prog=prog, description='Edited, absolute-scale electron density (vacuum = 0) and its '
                                'structure factors, from a PDB-REDO entry or refmac / phenix.refine files.')
    p.add_argument('pdb_id', nargs='?', help='PDB ID, fetched from PDB-REDO (or give --cif and --mtz)')
    g = p.add_argument_group('input')
    g.add_argument('--cif', help='model file (mmCIF or PDB) instead of PDB-REDO')
    g.add_argument('--mtz', help='data mtz (refmac / PDB-REDO or phenix.refine output) instead of PDB-REDO')
    g.add_argument('--fobs-label', help='Fobs column (default: found; FP, F-obs-filtered, F-obs, ...)')
    g.add_argument('--sigf-label', help='sigma(Fobs) column (default: found)')
    g.add_argument('--fcalc-label', help="the program's total-model Fcalc (default: found; FC_ALL, F-model, ...)")
    g.add_argument('--phicalc-label', help='its phase column')
    g.add_argument('--free-label', help='free-flag column (default: found; FREE, R-free-flags, FreeR_flag, ...)')
    g.add_argument('--free-value', type=int, help='flag value of the free set (default: 0 for 0..N-1 flags, else '
                   'the less common of two values)')
    g.add_argument('--download-dir', default='pdbredo')
    g = p.add_argument_group('what to keep')
    g.add_argument('--chain', help="chain(s) to keep: A or A,B (default: every chain)")
    g.add_argument('--p1', action='store_true', help='one copy of the selection only, no symmetry mates, in P1 '
                   '(default: the whole crystal in its own space group)')
    g.add_argument('--waters', choices=['none', 'chain', 'all', 'near'], default='none',
                   help='ordered waters kept: none, those filed under the chains, all, or every water near the selection')
    g.add_argument('--water-dist', type=float, default=3.5, help='distance for --waters near (A)')
    g.add_argument('--no-ligands', dest='ligands', action='store_false', help='leave out non-polymer residues')
    g.add_argument('--region', choices=['molecule', 'solvent'], default='molecule',
                   help="molecule (default): the selection's density; solvent: the inverse, everything outside the "
                   "selection's envelope (observed density minus the selected atoms; not with --p1)")
    g = p.add_argument_group('editing')
    g.add_argument('--no-squash', dest='squash', action='store_false',
                   help='keep all of Fo-Fc, far-away features included (default: only inside the envelope)')
    g.add_argument('--fofc-scale', type=float, default=1.0, help='multiplies the kept Fo-Fc (default 1)')
    g.add_argument('--fcalc-scale', type=float, default=1.0, help='multiplies the added-back density (default 1)')
    g.add_argument('--free', choices=['exclude', 'include'], default='exclude', help='free set in the Fo-Fc')
    g = p.add_argument_group('envelope (the weight on Fo-Fc)')
    g.add_argument('--envelope', choices=['fast', 'probe'], default='fast',
                   help='fast: Tc_maskify-style pseudo-atoms (default, seconds); probe: solvent-excluded surface with '
                   'the probe rolled (narrow crevices filled; minutes on a big cell)')
    g.add_argument('--probe', type=float, default=1.1, help='solvent probe radius, A (default 1.1)')
    g.add_argument('--shrink', type=float, default=0.9, help='shrink radius, A (default 0.9)')
    g.add_argument('--mask-b-add', type=float, default=0.0, help='A^2 added to every B for the envelope (default 0)')
    g.add_argument('--mask-hydrogens', action='store_true', help='include H atoms in the envelope')
    g.add_argument('--mask-lo', type=float, default=0.0, help='weight = clip((P - lo)/(hi - lo)) (default 0)')
    g.add_argument('--mask-hi', type=float, default=1.0, help='(default 1)')
    g.add_argument('--mask-occupancy', choices=['full', 'weighted'], default='full',
                   help='full (default): every atom as if at occupancy 1, all conformers; weighted: the modelled '
                   'occupancies')
    g = p.add_argument_group('added-back density (default: Fcalc of the selected atoms)')
    g.add_argument('--addback-model', help='add back the Fcalc of this coordinate file instead')
    g.add_argument('--addback-map', help='add back this CCP4 map (vacuum at 0, same cell) instead')
    g.add_argument('--fcalc-dmin', type=float, help='resolution of the added-back Fcalc (default: data d_min)')
    g = p.add_argument_group('output')
    g.add_argument('--outdir', default='localFobs_out')
    g.add_argument('--box', type=float, default=10.0, metavar='MARGIN',
                   help='also write maps boxed this many A around the selection (default 10; 0 = off)')
    g.add_argument('--final-only', action='store_true', help='write only the final map (plus mtz and summary)')
    g.add_argument('--mtz-out', help='output mtz path (default <outdir>/<prefix>_localFobs.mtz)')
    g.add_argument('--no-mtz', action='store_true', help='no mtz output')
    g.add_argument('--f-out', default='FP', help='output amplitude label (default FP)')
    g.add_argument('--sigf-out', default='SIGFP', help='output sigma label (default SIGFP)')
    g.add_argument('--phi-out', default='PHIFP', help='output phase label (default PHIFP)')
    g.add_argument('--free-out', default='FREE', help='output free-flag label (default FREE)')
    g.add_argument('--no-f000', dest='with_f000', action='store_false', help='leave the 0 0 0 reflection out of the mtz')
    g.add_argument('--sample-rate', type=float, default=3.0, help='grid spacing = d_min / sample_rate')
    g = p.add_argument_group('model preparation')
    g.add_argument('--hydrogens', choices=['auto', 'yes', 'no'], default='auto',
                   help='auto: keep H in the file, else add riding H')
    g.add_argument('--monlib', help='a complete monomer library (default $CLIBD_MON or $GEMMI_MONLIB; '
                   'otherwise the needed files are fetched into DOWNLOAD_DIR/monomers)')
    g.add_argument('--tls', choices=['auto', 'add', 'no'], default='auto',
                   help="add the cif's TLS to its residual B-factors (auto: if that matches the model Fcalc better)")
    g.add_argument('--fc-source', choices=['gemmi', 'refmac'], default='gemmi',
                   help="model subtracted in Fo-Fc: our own Fcalc (default) or the mtz's model Fcalc")
    p.add_argument('--version', action='version', version=__version__)
    return p


def kwargs_from(a):
    """run() keyword arguments from parsed options (shared with run_csv.py)."""
    return dict(chain=a.chain, p1=a.p1, download_dir=a.download_dir,
                fobs_label=a.fobs_label, sigf_label=a.sigf_label, fcalc_label=a.fcalc_label,
                phicalc_label=a.phicalc_label, free_label=a.free_label, free_value=a.free_value,
                waters=a.waters, water_dist=a.water_dist, ligands=a.ligands, region=a.region, squash=a.squash,
                fofc_scale=a.fofc_scale, fcalc_scale=a.fcalc_scale, free=a.free, envelope=a.envelope, probe=a.probe, shrink=a.shrink,
                mask_b_add=a.mask_b_add, mask_hydrogens=a.mask_hydrogens, mask_lo=a.mask_lo, mask_hi=a.mask_hi,
                mask_occupancy=a.mask_occupancy,
                addback_model=a.addback_model, addback_map=a.addback_map, fcalc_dmin=a.fcalc_dmin,
                box_margin=a.box, write_all=not a.final_only,
                mtz_out=False if a.no_mtz else (a.mtz_out or True), f_out=a.f_out, sigf_out=a.sigf_out,
                phi_out=a.phi_out, free_out=a.free_out, with_f000=a.with_f000, sample_rate=a.sample_rate,
                hydrogens=a.hydrogens, monlib=a.monlib, tls=a.tls, fc_source=a.fc_source)


def main(argv=None):
    p = build_parser()
    a = p.parse_args(argv)
    if not a.pdb_id and not (a.cif and a.mtz):
        p.error('give a PDB ID or --cif and --mtz')
    run(a.pdb_id, cif=a.cif, mtz=a.mtz, outdir=a.outdir, **kwargs_from(a))


if __name__ == '__main__':
    main()
