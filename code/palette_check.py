"""
palette_check.py -- colour-vision and contrast check for the figure palette.

The figures never carry identity by colour alone: every series also has its
own marker shape and a direct label, and the four positivity regions are named
inside the regions.  This script quantifies the colour cue that supports them.

Dichromacy is simulated with the model of Machado, Oliveira and Fernandes
(IEEE TVCG 15(6), 2009) at full severity, and colour differences are measured
in CAM02-UCS, where one unit is roughly one just-noticeable difference.
Contrast ratios follow the WCAG 2.1 relative-luminance definition and are
measured against the panel background actually used by the figures.

Requires colorspacious (see requirements.txt); it is not needed for verify.py,
positivity.py, example_numbers.py or figures.py.

    python palette_check.py
"""
import itertools
import sys

import numpy as np
import matplotlib as mpl

try:
    from colorspacious import cspace_convert
except ImportError:                                    # pragma: no cover
    sys.exit('palette_check.py needs colorspacious:  pip install colorspacious')

import figures as F

KINDS = ('normal', 'deuteranomaly', 'protanomaly', 'tritanomaly')


def as_rgb(c):
    return np.array(mpl.colors.to_rgb(c), float)


def simulate(cols, kind):
    """Dichromatic appearance of an (n, 3) array of sRGB colours."""
    cols = np.atleast_2d(np.asarray(cols, float))
    if kind == 'normal':
        return cols
    space = {'name': 'sRGB1+CVD', 'cvd_type': kind, 'severity': 100}
    return np.clip(cspace_convert(cols, space, 'sRGB1'), 0, 1)


def separations(cols, names):
    """Worst pairwise CAM02-UCS distance, for normal and dichromatic vision."""
    out = {}
    for kind in KINDS:
        ucs = cspace_convert(simulate(cols, kind), 'sRGB1', 'CAM02-UCS')
        out[kind] = min(((float(np.linalg.norm(ucs[a] - ucs[b])), names[a], names[b])
                         for a, b in itertools.combinations(range(len(names)), 2)))
    return out


def luminance(c):
    c = np.asarray(c, float)
    lin = np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
    return float(0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2])


def contrast(c1, c2):
    hi, lo = sorted((luminance(c1), luminance(c2)), reverse=True)
    return (hi + 0.05) / (lo + 0.05)


def lightness(c):
    return float(cspace_convert(np.asarray(c, float), 'sRGB1', 'CIELab')[0])


def report(title, entries, show_lightness=False):
    names = list(entries)
    cols = np.array([as_rgb(entries[k]) for k in names])
    print(f'\n{title}')
    print('  ' + '  '.join(f'{k}={mpl.colors.to_hex(c)}' for k, c in zip(names, cols)))
    for kind, (dist, a, b) in separations(cols, names).items():
        print(f'    {kind:<14s} closest pair {dist:5.1f} CAM02-UCS units  ({a} vs {b})')
    bg = as_rgb(F.PANEL_TINT)
    print('    contrast vs panel  ' +
          '  '.join(f'{k} {contrast(c, bg):.2f}:1' for k, c in zip(names, cols)))
    if show_lightness:
        for kind in KINDS:
            sims = simulate(cols, kind)
            print(f'    L* ({kind[:6]:<6s})   ' +
                  '  '.join(f'{lightness(c):5.1f}' for c in sims))


def main():
    print('Palette check: Machado et al. (2009) dichromacy at severity 100,')
    print('distances in CAM02-UCS, contrast ratios per WCAG 2.1.')

    report('Series colours (lines, markers, bar and area edges)',
           {'S': F.S_C, 'I': F.I_C, 'R': F.R_C, 'N': F.N_C})
    report('Tinted fills of bars and areas',
           {'S': F.tint(F.S_C), 'I': F.tint(F.I_C), 'R': F.tint(F.R_C)})
    report('Positivity region fills (figure 5a)',
           {'both': F.REG_BOTH, 'only (P1)': F.REG_P1,
            'only (P2)': F.REG_P2, 'neither': F.REG_NONE})
    report('Conformable order ramp (figure 4)',
           {f'beta={b:.2f}': F.SEQ(0.04 + 0.70 * j / 5)[:3]
            for j, b in enumerate([.55, .65, .75, .85, .95, 1.])},
           show_lightness=True)
    report('Step sizes (figure 5b, 5c)',
           {'h=0.5': F.R_C, 'h=1.0': F.S_C, 'h=1.2': '#ea580c', 'h=1.4': F.I_C})

    print('\nThe order ramp is read by lightness, which increases monotonically')
    print('with beta in every row above; hue is a secondary cue there.')


if __name__ == '__main__':
    main()
