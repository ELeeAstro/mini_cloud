import argparse

import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
from scipy.special import gammaln

from common import here, load

parser = argparse.ArgumentParser(description='Plot the particle size distribution in each layer')
parser.add_argument('file', nargs='?', default=here/'tracers.txt')
parser.add_argument('--stride', type=int, default=5, help='plot every nth layer')
parser.add_argument('--output', help='save to this file instead of plotting to screen')
args = parser.parse_args()

d = load(args.file)
if d['box']:
  raise SystemExit('plot_dist.py needs a column test')

r = np.logspace(-3, 2, 1000)
logp = np.log10(d['p'])
norm = mcolors.Normalize(vmin=logp.min(), vmax=logp.max())
cmap = sns.color_palette('crest', as_cmap=True)

# m * f(m) [cm-3]
fig, ax = plt.subplots()
peak = 0.0
for i in range(0, len(logp), args.stride):
  m = 4.0/3.0*np.pi*(r*1e-4)**3*d['rho_d_m'][i]
  if 'nu' in d:
    nu = d['nu'][i]
    x = m*nu/d['m_c'][i]
    f = d['N_c'][i]*np.exp(nu*np.log(x) - x - gammaln(nu))
  else:
    lnsig = d['lnsig_m'][i]
    m_med = d['m_c'][i]*np.exp(-0.5*lnsig**2)
    f = d['N_c'][i]/(np.sqrt(2.0*np.pi)*lnsig)*np.exp(-0.5*(np.log(m/m_med)/lnsig)**2)
  ax.plot(r, f, c=cmap(norm(logp[i])))
  peak = max(peak, f.max())

cbar = fig.colorbar(cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax)
cbar.ax.set_ylabel(r'$\log_{10}$ $p_{\rm gas}$ [bar]', fontsize=14)

ax.set_xscale('log')
ax.set_yscale('log')
ax.set_xlim(r[0], r[-1])
ax.set_ylim(peak*1e-5, peak*3.0)
ax.tick_params(axis='both', which='major', labelsize=14)
ax.set_xlabel(r'$r$ [$\mu$m]', fontsize=16)
ax.set_ylabel(r'$m$ $\cdot$ $f(m)$ [cm$^{-3}$]', fontsize=16)

fig.tight_layout(pad=1.05)

if args.output:
  fig.savefig(args.output, dpi=144, bbox_inches='tight')
else:
  plt.show()
