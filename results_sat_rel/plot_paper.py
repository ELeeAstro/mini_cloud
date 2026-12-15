import argparse

import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns

from common import here, sat_rel, label, load

parser = argparse.ArgumentParser(description='Plot radius and number density in one figure')
parser.add_argument('file', nargs='?', default=here/'tracers.txt')
parser.add_argument('--output', help='save to this file instead of plotting to screen')
args = parser.parse_args()

d = load(args.file)
if d['box']:
  raise SystemExit('plot_paper.py needs a column test')
N_c = d['N_c'].reshape(len(d['p']), -1)
r_c = d['r_c'].reshape(len(d['p']), -1)

fig, ax1 = plt.subplots()
ax2 = ax1.twiny()

col = sns.color_palette('colorblind')

lns = []
for j in range(N_c.shape[1]):
  name = ' ' + label(d['sp'][j]) if sat_rel else ''
  c1, c2 = (col[j], col[j]) if sat_rel else (col[0], col[1])
  lns += ax1.plot(r_c[:,j], d['p'], c=c1, label=(r'$r_{\rm med}$' if sat_rel else r'$r_{\rm c}$') + name)
  lns += ax2.plot(N_c[:,j], d['p'], c=c2, ls='dashed', label=r'$N_{\rm c}$' + name)

ax1.set_yscale('log')
ax1.set_xscale('log')
ax2.set_xscale('log')
ax1.set_ylim(d['p'].max(), d['p'].min())
ax2.set_xlim(np.nanmax(N_c)*1e-12, np.nanmax(N_c)*3.0)

ax1.tick_params(axis='both', which='major', labelsize=14)
ax2.tick_params(axis='both', which='major', labelsize=14)

ax1.set_xlabel(r'$r_{\rm med}$ [$\mu$m]' if sat_rel else r'$r_{\rm c}$ [$\mu$m]', fontsize=16)
ax2.set_xlabel(r'$N_{\rm c}$ [cm$^{-3}$]', fontsize=16)
ax1.set_ylabel(r'$p_{\rm gas}$ [bar]', fontsize=16)

ax2.legend(lns, [l.get_label() for l in lns], fontsize=10)

fig.tight_layout(pad=1.05)

if args.output:
  fig.savefig(args.output, dpi=144, bbox_inches='tight')
else:
  plt.show()
