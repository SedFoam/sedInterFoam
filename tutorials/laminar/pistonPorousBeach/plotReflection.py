#!/usr/bin/env python3
"""Wave reflection and water budget of the pistonPorousBeach tutorial.

    python3 plotReflection.py [case ...] [--out figure.png]

The free surface recorded by the gauges (function object "gauges" of
system/controlDict) is fitted at the wave frequency over the last periods of
the run.  The incident and reflected waves are then separated by a least
squares fit of I exp(-ikx) + R exp(ikx) along the gauges, k being given by the
linear dispersion relation.
"""
import argparse
import pathlib

import matplotlib
matplotlib.use('Agg')                       # no display on the cluster
import matplotlib.pyplot as plt             # noqa: E402
import numpy as np                          # noqa: E402

PERIOD = 1.5          # s
DEPTH = 0.30          # m
NPERIODS = 4          # number of periods of the fit
OMEGA = 2 * np.pi / PERIOD


def wave_number():
    """Linear dispersion relation omega^2 = g k tanh(kh)."""
    k = OMEGA**2 / 9.81
    for _ in range(200):
        k = OMEGA**2 / 9.81 / np.tanh(k * DEPTH)
    return k


def read_gauges(case):
    """Return the positions, the times and the free-surface elevations."""
    tables, x = [], None
    for path in sorted(pathlib.Path(case).glob('postProcessing/gauges/*/height.dat'),
                       key=lambda p: float(p.parent.name)):
        with open(path) as stream:
            x = [float(line.split('(')[1].split()[0])
                 for line in stream if line.startswith('# Location') and '(' in line]
        tables.append(np.loadtxt(path))
    data = np.vstack(tables)
    # Columns: time, then (height above the bottom, height above the location)
    return np.array(x), data[:, 0], data[:, 1::2] - DEPTH


def separate(x, t, eta):
    """Return the heights of the incident and reflected waves."""
    late = t > t[-1] - NPERIODS * PERIOD
    tl = t[late]
    basis = np.column_stack([np.cos(OMEGA * tl), np.sin(OMEGA * tl),
                             np.ones_like(tl)])
    c, s, _ = np.linalg.lstsq(basis, eta[late], rcond=None)[0]
    amplitude = c - 1j * s                  # eta = Re(amplitude exp(i omega t))
    kx = wave_number() * x
    waves = np.column_stack([np.exp(-1j * kx), np.exp(1j * kx)])
    incident, reflected = np.linalg.lstsq(waves, amplitude, rcond=None)[0]
    return 2 * abs(incident), 2 * abs(reflected)


def water_volume(case):
    """Return the largest relative variation of the volume of water."""
    files = sorted(pathlib.Path(case).glob('postProcessing/waterVolume/*/volFieldValue.dat'),
                   key=lambda p: float(p.parent.name))
    volume = np.vstack([np.loadtxt(f) for f in files])[:, 1]
    return abs(volume / volume[0] - 1).max()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cases', nargs='*', default=['.'])
    parser.add_argument('--out', default='reflection.png')
    args = parser.parse_args()

    fig, axes = plt.subplots(2, 1, figsize=(8, 6))
    for case in args.cases:
        name = pathlib.Path(case).resolve().name
        x, t, eta = read_gauges(case)
        hi, hr = separate(x, t, eta)
        print('%s: Hi = %.2f cm, Hr = %.2f cm, reflection coefficient %.2f, '
              'water volume conserved to %.1e'
              % (name, 100 * hi, 100 * hr, hr / hi, water_volume(case)))
        axes[0].plot(t, 100 * eta[:, len(x) // 2], label=name)
        late = t > t[-1] - NPERIODS * PERIOD
        axes[1].plot(x, 100 * np.ptp(eta[late], axis=0), 'o-', label=name)
    axes[0].set_title('gauge at x = %.2f m' % x[len(x) // 2])
    axes[0].set_xlabel('t (s)')
    axes[0].set_ylabel('free surface (cm)')
    axes[1].set_xlabel('x (m)')
    axes[1].set_ylabel('local wave height (cm)')
    axes[1].set_ylim(bottom=0)
    for axis in axes:
        axis.grid(ls=':')
        axis.legend()
    fig.tight_layout()
    fig.savefig(args.out, dpi=110)
    print('written: %s' % args.out)


if __name__ == '__main__':
    main()
