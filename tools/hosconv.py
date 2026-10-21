# PYTHON_ARGCOMPLETE_OK
'''
Command line tool for measuring the convergence rate of the hosono code
on test problems whose exact solution at the final time is the initial
condition, e.g. the isentropic vortex after one period of advection.

The error of each run is measured between its first and last outputs.
The first output holds the primitive variables computed from the
exact cell averages of the conservative variables (initialCondition_set
integrates them with a 4x4 Gauss-Legendre rule), which is what the
primitive variables of the numerical solution should be compared to.
Comparing them to cell averages of the exact primitive variables, or to
the exact primitive variables at cell centers, would introduce an O(dx^2)
difference and cap the measured convergence rate at 2nd order.
Density is both a conservative and a primitive variable so it is free
of this subtlety.
'''
import argparse
import glob
import os
import re

# tab completion is optional, hosconv runs fine without argcomplete
try:
    import argcomplete
except ImportError:
    argcomplete = None


def dir_completer(prefix, **kwargs):
    '''Complete directory names.'''
    return [path+'/' for path in glob.glob(prefix+'*') if os.path.isdir(path)]


# create argument parser object
parser = argparse.ArgumentParser(prog='hosconv',
                                 description='Measures the error and convergence '
                                 'rate of a set of runs of the same test problem at '
                                 'different resolutions. The error of each run is the '
                                 'difference between its last and first outputs, so this '
                                 'is only meaningful for problems whose exact solution '
                                 'at the final time is the initial condition.',
                                 epilog='Written by Sean Riedel')

parser.add_argument('run_dirs', nargs='+',
                    help='Run directories (each containing a data directory) '
                    'to compare, in any order.').completer = dir_completer
parser.add_argument('--vars', nargs='+', default=['dens', 'velx', 'vely', 'pres'],
                    help='Variables to measure the error in.')
parser.add_argument('--norm', choices=['L1', 'L2', 'Linf'], default='L1',
                    help='Norm of the error. L1 and L2 are averaged over the cells.')
parser.add_argument('--plot', type=str,
                    help='Save a plot of the error against resolution to this file.')
parser.add_argument('--expected_order', type=float,
                    help='Draw a reference line with this slope on the plot.')

# answer a tab completion request if there is one (exits when it does)
if argcomplete is not None:
    argcomplete.autocomplete(parser)

args = parser.parse_args()

# imported after parsing so that tab completion and --help stay fast
import h5py
import numpy as np


def error_norm(err, norm):
    if norm == 'L1':
        return np.mean(np.abs(err))
    if norm == 'L2':
        return np.sqrt(np.mean(err**2))
    return np.max(np.abs(err))


runs = []
for run_dir in args.run_dirs:
    files = sorted(f for f in glob.glob(os.path.join(run_dir, 'data', '*.h5'))
                   if re.search(r'_\d{5}\.h5$', f))
    if len(files) < 2:
        raise FileNotFoundError(f"Need at least two outputs in {run_dir}/data, found {len(files)}.")
    with h5py.File(files[0], 'r') as first, h5py.File(files[-1], 'r') as last:
        errors = {var: error_norm(last[var][()] - first[var][()], args.norm)
                  for var in args.vars}
        runs.append({'nx': int(last['nx'][0]), 'ny': int(last['ny'][0]),
                     't': float(last['time'][0]), 'errors': errors})
runs.sort(key=lambda run: run['nx'])

if len({run['t'] for run in runs}) > 1:
    print("WARNING: the runs ended at different times: "
          + ", ".join(f"{run['t']:g}" for run in runs))

# table of errors and convergence rates between successive resolutions
header = f"{'Nx':>6} {'Ny':>6}" + "".join(f" {args.norm+'('+var+')':>14} {'rate':>6}" for var in args.vars)
print(header)
print('-'*len(header))
for k, run in enumerate(runs):
    row = f"{run['nx']:6d} {run['ny']:6d}"
    for var in args.vars:
        rate = ''
        if k > 0:
            prev = runs[k-1]
            rate = np.log(prev['errors'][var]/run['errors'][var])/np.log(run['nx']/prev['nx'])
            rate = f"{rate:.2f}"
        row += f" {run['errors'][var]:14.4e} {rate:>6}"
    print(row)

if args.plot:
    import matplotlib.pyplot as plt
    nx = np.array([run['nx'] for run in runs])
    for var in args.vars:
        plt.loglog(nx, [run['errors'][var] for run in runs], 'o-', label=var)
    if args.expected_order:
        # anchor the reference line at the finest run of the first variable,
        # since the coarse runs may not be in the asymptotic regime yet
        e_fine = runs[-1]['errors'][args.vars[0]]
        plt.loglog(nx, e_fine*(nx[-1]/nx)**args.expected_order, 'k--',
                   label=f"order {args.expected_order:g}")
    plt.xlabel('Nx')
    plt.ylabel(f"{args.norm} error")
    plt.legend()
    plt.grid(True, which='both', alpha=0.3)
    plt.savefig(args.plot, bbox_inches='tight')
    print(f"Plot saved to {args.plot}")
