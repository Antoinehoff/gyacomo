#!/usr/bin/env python3
"""Convert an old GYACOMO input deck to the TIME_STEPPING format.

    python convert_input.py fort_00.90                 # prints the new deck
    python convert_input.py fort_00.90 -o params.in    # writes it
    python convert_input.py decks/*.90 --inplace       # rewrites files (keeps a .bak)
    python convert_input.py decks/*.90 --inplace --no-backup

What changes (the other groups are copied as they are):

  &BASIC            removed: tmax -> t_end, dt -> dt (fixed step, unless the
                    deck used the adaptive step), maxruntime -> max_runtime,
                    VERBOSE_LVL -> &DIAGNOSTICS, nrun and job2load dropped
                    (restart with gyacomo -r N|last)
  &TIME_INTEGRATION removed: numerical_scheme -> time_stepper
  &ADAPTIVE_DT      use_adaptive_dt, cfl_frac, dt_min removed (the step is
                    adaptive unless dt is given; cfl_frac -> TIME_STEPPING;
                    dt_min -> the Gkeyll rule dt_failure_tol/num_failures_max);
                    the group is dropped when nothing else is left
  &DIAGNOSTICS      dtsave_0d/2d/3d/5d -> int_diag_calc_num, num_frames and the
                    write_2d/3d/5d_frequency of TIME_STEPPING (print_frequency
                    keeps one terminal line per time-series sample); dtsave_1d, the
                    write_* switches (everything is written now), diag_mode and
                    output_style dropped
  &SPECIES          name_ 'ions' -> 'ion', 'electrons' -> 'elc' (Gkeyll's names,
                    used in the output file names)

&TIME_STEPPING is written as the first group. A deck already in the
TIME_STEPPING format only gets the species renamed.
"""
import argparse
import re
import sys

# ------------------------------------------------------------------- parsing
_GROUP = re.compile(r'^\s*&(\w+)')
_END = re.compile(r'^\s*/\s*(!.*)?$')
_KEY = re.compile(r'^\s*([A-Za-z_]\w*)\s*=\s*(.*?)\s*,?\s*$')


def parse(text):
    """[(group, [(key or None, raw line)])], and the lines outside groups."""
    groups, cur, head = [], None, []
    for line in text.splitlines():
        if cur is None:
            m = _GROUP.match(line)
            if m:
                cur = (m.group(1).upper(), [])
                groups.append(cur)
            else:
                head.append(line)
            continue
        if _END.match(line):
            cur = None
            continue
        code = line.split('!')[0]
        m = _KEY.match(code)
        cur[1].append((m.group(1) if m else None, line))
    return groups, head


def value(line):
    code = line.split('!')[0]
    return _KEY.match(code).group(2).strip()


def fnum(v):
    return float(v.lower().replace('d', 'e'))


def flag(v):
    return v.strip().lower().strip('.') in ('t', 'true')


def comment(line):
    return ('  !' + line.split('!', 1)[1]) if '!' in line else ''


# ---------------------------------------------------------------- conversion
_SPECIES_NAME = re.compile(r"(name_\s*=\s*)(['\"]?)(ions|electrons)\2", re.I)


def rename_species(text):
    """&SPECIES name_ 'ions' -> 'ion' and 'electrons' -> 'elc'."""
    def sub(m):
        new = {'ions': 'ion', 'electrons': 'elc'}[m.group(3).lower()]
        q = m.group(2) or "'"
        return f'{m.group(1)}{q}{new}{q}'
    return _SPECIES_NAME.sub(sub, text)


def convert(text):
    text = rename_species(text)
    groups, head = parse(text)
    get = {}
    for g, entries in groups:
        for k, line in entries:
            if k is not None:
                get.setdefault(g, {})[k.lower()] = line

    def val(g, k, default=None):
        line = get.get(g, {}).get(k.lower())
        return value(line) if line is not None else default

    if 'TIME_STEPPING' in get:
        return text, ['already in the TIME_STEPPING format: only the species names were updated']
    notes = []
    t_end = fnum(val('BASIC', 'tmax', '100000'))
    adaptive = flag(val('ADAPTIVE_DT', 'use_adaptive_dt', '.f.'))
    dt = val('BASIC', 'dt')
    # output cadences: the 3d period is the frame period when there is one
    per = {}
    for d in ('0d', '2d', '3d', '5d'):
        v = val('DIAGNOSTICS', 'dtsave_' + d)
        per[d] = fnum(v) if v is not None else -1.0
    frame_per = per['3d'] if per['3d'] > 0 else min([p for p in (per['2d'], per['5d']) if p > 0], default=t_end)
    num_frames = max(1, int(round(t_end / frame_per)))
    frame_per = t_end / num_frames

    def freq(d):
        if per[d] <= 0:
            return '0.'
        f = frame_per / per[d]
        return repr(round(f, 10)) if abs(f - round(f)) > 1e-12 else repr(float(round(f)))

    ts = ['&TIME_STEPPING',
          f'  t_end              = {t_end:g}',
          f'  num_frames         = {num_frames}',
          f'  write_3d_frequency = {freq("3d")}',
          f'  write_2d_frequency = {freq("2d")}',
          f'  write_5d_frequency = {freq("5d")}   ! 5d moments = restart checkpoints (the last state is always saved)',
          f'  int_diag_calc_num  = {int(round(t_end / per["0d"])) if per["0d"] > 0 else 0}   ! time-series samples',
          f'  print_frequency    = {freq("0d")}   ! terminal lines per frame (as before: one per sample)']
    scheme = val('TIME_INTEGRATION', 'numerical_scheme')
    if scheme is not None:
        ts.append(f'  time_stepper       = {scheme}')
    cfl = val('ADAPTIVE_DT', 'cfl_frac')
    if cfl is not None:
        ts.append(f'  cfl_frac           = {cfl}')
    if not adaptive and dt is not None:
        ts.append(f'  dt                 = {dt}   ! fixed step (remove for the adaptive step)')
    if adaptive and val('ADAPTIVE_DT', 'dt_min') is not None:
        notes.append('dt_min dropped: the run now stops after num_failures_max steps below dt_failure_tol x first dt')
    mrt = val('BASIC', 'maxruntime')
    if mrt is not None:
        ts.append(f'  max_runtime        = {mrt}')
    ts.append('/')

    out = list(head) + ts
    for g, entries in groups:
        keep = []
        if g in ('BASIC', 'TIME_INTEGRATION'):
            continue
        if g == 'DIAGNOSTICS':
            drop = {'dtsave_0d', 'dtsave_1d', 'dtsave_2d', 'dtsave_3d', 'dtsave_5d', 'diag_mode', 'output_style',
                    'write_gamma', 'write_hf', 'write_phi', 'write_na00', 'write_napj', 'write_sapj',
                    'write_dens', 'write_fvel', 'write_temp'}
            keep = [line for k, line in entries if k is None or k.lower() not in drop]
            vl = val('BASIC', 'VERBOSE_LVL')
            if vl is not None:
                keep.append(f'  VERBOSE_LVL = {vl}')
        elif g == 'ADAPTIVE_DT':
            drop = {'use_adaptive_dt', 'cfl_frac', 'dt_min'}
            keep = [line for k, line in entries if k is None or k.lower() not in drop]
            if not any(k for k, _ in [(k, l) for k, l in entries if k is not None and k.lower() not in drop]):
                continue
        else:
            keep = [line for _, line in entries]
        out.append('&' + g)
        out.extend(keep)
        out.append('/')
    if 'DIAGNOSTICS' not in get:
        notes.append('no DIAGNOSTICS group: one is needed (it may be empty), added after GEOMETRY')
        i = next((n for n, l in enumerate(out) if l.strip().upper() == '&GEOMETRY'), None)
        if i is not None:
            j = out.index('/', i) + 1
            out[j:j] = ['&DIAGNOSTICS', '/']
    return '\n'.join(out) + '\n', notes


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('files', nargs='+')
    p.add_argument('-o', '--output', help='output file (one input only)')
    p.add_argument('--inplace', action='store_true', help='rewrite the files (keeps a .bak copy)')
    p.add_argument('--no-backup', action='store_true', help='with --inplace: no .bak copy')
    a = p.parse_args()
    if a.output and len(a.files) > 1:
        p.error('-o takes one input file')
    status = 0
    for f in a.files:
        try:
            new, notes = convert(open(f).read())
        except ValueError as e:
            print(f'{f}: skipped ({e})', file=sys.stderr)
            continue
        for n in notes:
            print(f'{f}: {n}', file=sys.stderr)
        if a.inplace:
            if not a.no_backup:
                open(f + '.bak', 'w').write(open(f).read())
            open(f, 'w').write(new)
        elif a.output:
            open(a.output, 'w').write(new)
        else:
            sys.stdout.write(new)
    return status


if __name__ == '__main__':
    sys.exit(main())
