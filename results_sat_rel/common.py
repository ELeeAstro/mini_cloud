from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# Shared by all results_* directories, keep the copies identical
# The scheme is taken from the name of the directory

here = Path(__file__).resolve().parent
scheme = here.name.replace('results_', '')
sat_rel = scheme == 'sat_rel'
mix = scheme.endswith('_mix')
three_mom = scheme.startswith('3_')

R = 8.31446261815324e7
bar = 1e6
kb = 1.380649e-16
amu = 1.66053906660e-24
r_seed = 1e-7

# Width limits, as in the main modules
nu_min, nu_max = 0.01, 100.0
sig_m_min, sig_m_max = 1.01, 27.0

# Species: condensate mol. weight, vapour mol. weight, label
species = {
  'KCl': (74.551, 74.551, 'KCl'),
  'ZnS': (97.445, 65.38, 'ZnS'),
  'TiO2': (79.866, 79.866, r'TiO$_2$'),
  'CaTiO3': (135.943, 79.866, r'CaTiO$_3$'),
  'Al2O3': (101.961, 26.982, r'Al$_2$O$_3$'),
  'Fe': (55.845, 55.845, 'Fe'),
  'Mg2SiO4': (140.693, 24.305, r'Mg$_2$SiO$_4$'),
  'MgSiO3': (100.389, 24.305, r'MgSiO$_3$'),
}


def label(sp):
  return species[sp][2] if sp in species else sp


# Vapour pressure [dyne cm-2] at solar metallicity
def p_vap(sp, T, p):
  if sp == 'KCl':
    return np.exp(-2.69250e4/T + 3.39574e+1 - 2.04903e-3*T - 2.83957e-7*T**2 + 1.82974e-10*T**3)
  if sp == 'ZnS':
    return 10.0**(12.90 - 15803.0/T) * bar
  if sp == 'TiO2':
    return np.exp(-7.70443e4/T + 4.03144e1 - 2.59140e-3*T + 6.02422e-7*T**2 - 6.86899e-11*T**3) * (1.0 + 10.0**(4.87 - 6392.0/T))
  if sp == 'CaTiO3':
    return 10.0**(25.47 - 64690.0/T - np.log10(p/bar)) * bar * (1.0 + 10.0**(4.87 - 6392.0/T))
  if sp == 'Al2O3':
    return (10.0**(15.16 - 40520.0/T) + 10.0**(7.67 - 26432.0/T + 0.5*np.log10(p/bar))) * bar
  if sp == 'Fe':
    return 10.0**(8.54 - 21855.0/T - 5.15e-4*T) * bar
  if sp == 'Mg2SiO4':
    return 10.0**(20.75 - 41429.0/T - 2.50e-4*T - 0.5*np.log10(p/bar)) * bar
  if sp == 'MgSiO3':
    return 10.0**(32.67 - 57930.0/T - 1.26e-3*T - np.log10(p/bar)) * bar
  return np.full(len(T), np.nan)


# Read tracers.txt, all densities in cgs, pressure in bar and radius in um
def load(fname):
  with open(fname) as f:
    head = [f.readline().split() for _ in range(6)]

  d = {}
  if sat_rel:
    nhead, nsp = 6, int(head[0][0])
    d['sp'] = head[1]
    d['rho_d'], mol_w_v, r_med = np.array(head[2:5], dtype=float)
    sig, dist = float(head[5][0]), int(head[5][1])
  elif mix:
    nhead, nsp = 3, int(head[0][0])
    d['rho_d'], mol_w_sp = np.array(head[1:3], dtype=float)
    d['sp'] = [min(species, key=lambda s: abs(species[s][0] - m)) for m in mol_w_sp]
    for s, m in zip(d['sp'], mol_w_sp):
      if abs(species[s][0] - m) > 0.01:
        raise SystemExit('Add the species with mol. weight {} to common.py'.format(m))
  else:
    nhead, nsp = 0, 1
    d['sp'], d['rho_d'] = ['KCl'], np.array([1.99])
  if not sat_rel:
    mol_w_v = np.array([species[s][1] for s in d['sp']])

  data = np.atleast_2d(np.loadtxt(fname, skiprows=nhead))

  # Example 1 is a single layer in time, with 3 background gases
  d['box'] = len(np.unique(data[:,1])) > 1
  i = 9 if d['box'] else 8

  d['time'], d['T'] = data[:,1], data[:,2]
  d['p'] = data[:,3]/1e5
  mu = data[:,5]
  p = d['p']*bar
  nd_atm = p/(kb*d['T'])
  rho = p*mu*amu/(kb*d['T'])

  d['q_v'] = data[:,i:i+nsp]
  i += nsp
  d['q_s'] = np.array([p_vap(s, d['T'], p)/(R/m*d['T'])/rho for s, m in zip(d['sp'], mol_w_v)]).T

  if sat_rel:
    d['q_1'] = data[:,i:i+nsp]
    d['vf'] = data[:,i+nsp:]
    # Number density of the prescribed size distribution
    rho_c = d['q_1']*rho[:,None]
    if dist == 1:
      r3 = r_med**3 * np.exp(9.0/2.0*np.log(sig)**2)
    else:
      from scipy.optimize import brentq
      from scipy.special import polygamma
      A = brentq(lambda a: polygamma(1, a) - np.log(sig)**2, 1e-3, 1e6)
      r3 = r_med**3 * (A + 1.0)*(A + 2.0)/A**2
    d['N_c'] = 3.0*rho_c/(4.0*np.pi*d['rho_d']*r3)
    d['r_c'] = np.tile(r_med*1e4, (len(p), 1))
    return d

  d['q_0'] = data[:,i]
  d['q_1'] = data[:,i+1:i+1+nsp]
  i += 1 + nsp
  if three_mom:
    d['q_2'] = data[:,i]
    i += 1
  d['vf'] = data[:,i:-1] if mix else data[:,i:]
  if mix:
    d['dTdt'] = data[:,-1]

  N_c = d['q_0']*nd_atm
  rho_c = d['q_1']*rho[:,None]
  rho_c_t = np.sum(rho_c, axis=1)
  V_c = np.sum(rho_c/d['rho_d'], axis=1)

  # Layers without condensate are not plotted
  rho_c_t[V_c <= 0.0] = np.nan
  V_c[V_c <= 0.0] = np.nan

  d['N_c'] = N_c
  d['V_mix'] = rho_c/d['rho_d']/V_c[:,None]
  d['rho_d_m'] = rho_c_t/V_c
  d['m_c'] = rho_c_t/N_c
  d['r_c'] = np.maximum((3.0*d['m_c']/(4.0*np.pi*d['rho_d_m']))**(1.0/3.0), r_seed)*1e4

  # Width of the mass distribution, N*Z/rho_c^2
  if three_mom:
    W = N_c*d['q_2']*rho/rho_c_t**2
    if 'gamma' in scheme:
      d['nu'] = 1.0/np.clip(W - 1.0, 1.0/nu_max, 1.0/nu_min)
    else:
      d['lnsig_m'] = np.clip(np.sqrt(np.log(np.maximum(W, 1.0))), np.log(sig_m_min), np.log(sig_m_max))

  return d


# Opacity: wavelength, k_ext, ssa, g
def load_opac(path):
  if mix:
    wl = np.loadtxt(path/'opac_k.txt', max_rows=1)
    return (wl, *[np.atleast_2d(np.loadtxt(path/'opac_{}.txt'.format(n), skiprows=1))[:,3:] for n in 'kag'])
  wl = np.loadtxt(path/'opac.txt', max_rows=1)
  n = len(wl)
  data = np.atleast_2d(np.loadtxt(path/'opac.txt', skiprows=1))[:,2:]
  return wl, data[:,:n], data[:,n:2*n], data[:,2*n:]


# Plot lines against pressure, or time for example 1
def panel(d, lines, xlabel, log=True, decades=None):
  fig, ax = plt.subplots()
  for y, kw in lines:
    ax.plot(*((d['time'], y) if d['box'] else (y, d['p'])), **kw)
  if d['box']:
    ax.set_xlabel('time [s]')
    ax.set_ylabel(xlabel)
  else:
    ax.set_yscale('log')
    ax.set_ylim(d['p'].max(), d['p'].min())
    ax.set_ylabel(r'$p_{\rm gas}$ [bar]')
    ax.set_xlabel(xlabel)
  if log:
    (ax.set_yscale if d['box'] else ax.set_xscale)('log')
    if decades:
      top = max(np.nanmax(y) for y, kw in lines if not kw.get('label', '').endswith(r'$q_{\rm s}$'))
      (ax.set_ylim if d['box'] else ax.set_xlim)(top*10.0**(-decades), top*3.0)
  if any('label' in kw for y, kw in lines):
    ax.legend(fontsize=8)
  fig.tight_layout()
  return fig, ax


# Show the figures, or save them as name_1.png etc
def finish(save, name):
  if save:
    for n in plt.get_fignums():
      plt.figure(n).savefig('{}_{}.png'.format(name, n), dpi=200)
  else:
    plt.show()
