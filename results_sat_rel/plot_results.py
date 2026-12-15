import argparse

import numpy as np
import seaborn as sns

from common import here, sat_rel, mix, label, load, panel, finish

parser = argparse.ArgumentParser(description='Plot the tracers of the column (or example 1) test')
parser.add_argument('file', nargs='?', default=here/'tracers.txt')
parser.add_argument('--save', action='store_true', help='save as png instead of plotting to screen')
args = parser.parse_args()

d = load(args.file)
sp = [label(s) for s in d['sp']]
nsp = len(sp)
col = sns.color_palette('colorblind')

# Mass mixing ratios
lines = []
for j in range(nsp):
  lines.append((d['q_v'][:,j], dict(c=col[j], label=sp[j] + r' $q_{\rm v}$')))
  lines.append((d['q_1'][:,j], dict(c=col[j], ls='dashed', label=sp[j] + (r' $q_{\rm c}$' if sat_rel else r' $q_1$'))))
  lines.append((d['q_s'][:,j], dict(c=col[j], ls='dotted', label=sp[j] + r' $q_{\rm s}$')))
panel(d, lines, r'$q$ [g g$^{-1}$]', decades=12)

# Number density and radius
if sat_rel:
  panel(d, [(d['N_c'][:,j], dict(c=col[j], label=sp[j])) for j in range(nsp)], r'$N_{\rm c}$ [cm$^{-3}$]', decades=12)
  panel(d, [(d['r_c'][:,j], dict(c=col[j], label=sp[j])) for j in range(nsp)], r'$r_{\rm med}$ [$\mu$m]')
else:
  panel(d, [(d['N_c'], dict(c=col[0]))], r'$N_{\rm c}$ [cm$^{-3}$]', decades=12)
  panel(d, [(d['r_c'], dict(c=col[1]))], r'$r_{\rm c}$ [$\mu$m]')

# Settling velocity, v_f,1 is the same for every species in the mixed schemes
vf = d['vf']
if mix and vf.shape[1] > 1:
  vf = np.delete(vf, np.s_[2:1+nsp], axis=1)
nvf = vf.shape[1]
names = sp if sat_rel else [r'$v_{{\rm f},%d}$' % j for j in range(nvf)]
panel(d, [(vf[:,j], dict(c=col[j], label=names[j])) for j in range(nvf)], r'$v_{\rm f}$ [cm s$^{-1}$]')

# Volume fraction
if mix:
  panel(d, [(d['V_mix'][:,j], dict(c=col[j], label=sp[j])) for j in range(nsp)], 'volume fraction', decades=6)

# Width of the size distribution
if 'nu' in d:
  panel(d, [(d['nu'], dict(c=col[4]))], r'$\nu$')
if 'lnsig_m' in d:
  panel(d, [(np.exp(d['lnsig_m']/3.0), dict(c=col[4]))], r'$\sigma_{\rm g}$ (radius)', log=False)

# Temperature
panel(d, [(d['T'], dict(c=col[3]))], r'$T$ [K]', log=False)
if mix:
  panel(d, [(d['dTdt'], dict(c=col[3]))], r'$dT/dt$ [K s$^{-1}$]', log=False)

finish(args.save, 'results')
