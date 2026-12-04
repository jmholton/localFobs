# The README figure: how localFobs builds its map, shown on a slab through one molecule of a real entry.
# usage: python docs/make_figure.py [PDB_ID CHAIN] [DOWNLOAD_DIR]   (default 1u7r A pdbredo) -> docs/how_it_works.png
# Needs matplotlib.  Two runs: the molecule in P1 (the maps used), and the whole crystal with Fo - Fc not squashed
# (panel a).  The slab plane assumes an orthogonal cell.
import os
import sys
import numpy as np
import gemmi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import localFobs

pid, chain = (sys.argv[1], sys.argv[2]) if len(sys.argv) > 2 else ('1u7r', 'A')
ddir = sys.argv[3] if len(sys.argv) > 3 else 'pdbredo'
work = os.path.join(HERE, 'figure_work')
kw = dict(download_dir=ddir, write_all=False, mtz_out=False, box_margin=0, verbose=False)
one = localFobs.run(pid, chain=chain, p1=True, outdir=os.path.join(work, 'one'), **kw)
xtal = localFobs.run(pid, waters='all', squash=False, outdir=os.path.join(work, 'crystal'), **kw)
s = one['summary']
cell = gemmi.UnitCell(*s['cell'])
size = np.array(s['grid'])
spacing = np.array(s['grid_spacing'])

# the slab: through the molecule's centre, across its shortest cell axis; in-plane window around the molecule
xyz = np.array([a.pos.tolist() for ch in one['molecule'][0] for r in ch for a in r])
centre = xyz.mean(axis=0)
frac = np.array(cell.fractionalize(gemmi.Position(*centre)).tolist())
view = int(np.argmin(np.array(s['cell'][:3])))
plane = [i for i in range(3) if i != view]
half = np.abs(xyz - centre).max(axis=0)[plane] + 6.0                     # A
idx = []
for i in range(3):
    c = frac[i] * size[i]
    h = 0.75 / spacing[i] if i == view else half[plane.index(i)] / spacing[i]
    idx.append(np.arange(int(np.floor(c - h)), int(np.ceil(c + h)) + 1))


width = [len(idx[i]) * spacing[i] for i in plane]
flip = width[0] > width[1]                                                # the longer in-plane axis across


def slab(m):
    sub = np.take(np.take(np.take(m, idx[0], 0, mode='wrap'), idx[1], 1, mode='wrap'), idx[2], 2, mode='wrap')
    sub = sub.mean(axis=view)                                             # (plane[0], plane[1])
    return sub.T if flip else sub                                         # rows = the vertical axis


M = one['maps']
P = dict(a=slab(xtal['maps']['final']), b=slab(M['fofc']), c=slab(M['weight']), d=slab(M['weight'] * M['fofc']),
         e=slab(M['fcalc']), f=slab(M['final']))
across, up = (width[0], width[1]) if flip else (width[1], width[0])
ext = [0, across, 0, up]
rho_max = np.percentile(np.concatenate([P['a'].ravel(), P['f'].ravel()]), 99.7)
d_max = np.percentile(np.abs(P['b']), 99.7)
style = dict(a=('Blues', 0, rho_max), b=('RdBu_r', -d_max, d_max), c=('Greens', 0, 1), d=('RdBu_r', -d_max, d_max),
             e=('Blues', 0, rho_max), f=('Blues', 0, rho_max))
titles = dict(a='(a) The crystal: every atom + Fo − Fc',
              b='(b) Fo − Fc, unweighted, absolute scale',
              c='(c) Envelope of the chosen molecule',
              d='(d) = (b) × (c): Fo − Fc near the molecule',
              e="(e) The molecule's Fcalc, with F000",
              f='(f) Final map = (d) + (e)')
notes = dict(a='observed: neighbouring molecules and waters around it',
             b='Fo/k − |Fmodel| with model phases, over the whole cell',
             c='1 = inside, 0 = solvent or another molecule',
             d='far-away features squashed to 0',
             e='vacuum = 0, no symmetry mates',
             f='one molecule, e/Å³, vacuum = 0')
units = dict(a='e/Å³', b='e/Å³', c='weight', d='e/Å³', e='e/Å³', f='e/Å³')

pw = 4.2                                                                  # panel width, inches
ph = pw * up / across
fig = plt.figure(figsize=(3 * pw + 2 * 0.75 + 0.4, 2 * ph + 3.1))
H = fig.get_figheight()
gs = fig.add_gridspec(2, 5, width_ratios=[pw, 0.75, pw, 0.75, pw], wspace=0.0, hspace=1.05 / ph,
                      left=0.015, right=0.985, top=1 - 1.1 / H, bottom=0.95 / H)
ops = [('a', '−', 'b', '×', 'c'), ('d', '+', 'e', '=', 'f')]
op_notes = {'−': "every\natom's\nFcalc", '×': '', '+': '', '=': ''}
for row, items in enumerate(ops):
    for col, k in enumerate(items):
        ax = fig.add_subplot(gs[row, col])
        ax.set_xticks([])
        ax.set_yticks([])
        if col % 2:
            ax.axis('off')
            ax.text(0.5, 0.5, k, fontsize=36, ha='center', va='center', color='0.25')
            ax.text(0.5, 0.38, op_notes[k], fontsize=9.5, ha='center', va='top', color='0.35')
            continue
        cmap, lo, hi = style[k]
        im = ax.imshow(P[k], origin='lower', extent=ext, cmap=cmap, vmin=lo, vmax=hi, interpolation='bilinear')
        ax.contour(P['c'], levels=[0.5], extent=ext, colors='darkorange', linewidths=1.1, linestyles='--')
        ax.set_title(titles[k], fontsize=12, loc='left', pad=17)
        ax.text(0, 1.02, notes[k], transform=ax.transAxes, fontsize=9.5, color='0.35', va='bottom')
        cax = ax.inset_axes([0.0, -0.075, 1.0, 0.035])
        cb = fig.colorbar(im, cax=cax, orientation='horizontal')
        cb.ax.tick_params(labelsize=8)
        cb.set_label(units[k], fontsize=8.5, labelpad=1)
        if k == 'a':
            ax.plot([2, 12], [up - 3] * 2, color='k', lw=2)
            ax.text(7, up - 2.4, '10 Å', ha='center', va='bottom', fontsize=9)
fig.suptitle('localFobs:  final map = fcalc_scale × Fcalc(molecule) + fofc_scale × envelope × (Fo − Fc)',
             fontsize=15, y=1 - 0.2 / H)
axes = 'abc'
fig.text(0.5, 1 - 0.62 / H,
         '%s chain %s from PDB-REDO, %.2f Å, one molecule in P1. A 1.5 Å slab through the molecule\'s centre, '
         'perpendicular to %s. Dashed line: envelope = 0.5.' % (pid, chain, s['d_min'], axes[view]),
         ha='center', fontsize=10.5, color='0.3')
fig.text(0.5, 0.15 / H,'Panels a, e and f share one colour scale, and b and d share another.',
         ha='center', fontsize=9.5, color='0.35')
out = os.path.join(HERE, 'how_it_works.png')
fig.savefig(out, dpi=110)
print(out, 'view axis', axes[view], 'window %.0f x %.0f A' % (across, up),
      'rho max %.2f, Fo-Fc max %.2f' % (rho_max, d_max))
