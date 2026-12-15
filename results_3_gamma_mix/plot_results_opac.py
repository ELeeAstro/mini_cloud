import argparse

import seaborn as sns

from common import here, load, load_opac, panel, finish

parser = argparse.ArgumentParser(description='Plot the opacity, for the same run as tracers.txt')
parser.add_argument('--save', action='store_true', help='save as png instead of plotting to screen')
args = parser.parse_args()

d = load(here/'tracers.txt')
wl, k_ext, ssa, g = load_opac(here)
col = sns.color_palette('crest', len(wl))

for y, name, log in ((k_ext, r'$\kappa_{\rm ext}$ [cm$^2$ g$^{-1}$]', True), (ssa, 'single scattering albedo', False), (g, 'asymmetry parameter', False)):
  fig, ax = panel(d, [(y[:,l], dict(c=col[l], label='{:.2f}'.format(wl[l]))) for l in range(len(wl))], name, log, 12 if log else None)
  ax.legend(title=r'$\lambda$ [$\mu$m]', fontsize=8)

finish(args.save, 'opac')
