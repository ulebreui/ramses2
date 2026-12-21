#!/usr/bin/env python3
"""Build, run and check the porting tests of the RAMSES-PL features in RAMSES-2.

Each test folder holds a test.cfg (build flags, namelists, input files), its namelists, a check.py and the
reference results of the RAMSES-PL dev branch (reference.npz, reference.png). For each test this script

1. checks that RAMSES-2 reads every namelist variable of the test: a variable or a group that no namelist
   statement of the source tree declares (for the test's build flags) makes the test MISSING, and the
   unknown names are listed; nothing is built;
2. builds RAMSES-2 with the test's flags in a private build tree (_build/<hash>/bin);
3. runs each namelist of RUNS in its own run_<name>/ folder, and each namelist of FAILS, which must stop
   (a check of the input); then check.py, which prints PASSED or FAILED.

    python3 run.py                       # all tests
    python3 run.py self-test-cells cloud-ic
    python3 run.py --ramses /path/to/ramses2 --np 8
    python3 run.py --skip-run            # checks only, on the existing outputs
    python3 run.py --save-figures        # also keep the figure of each passed test as <test>/ramses2.png

The RAMSES tree defaults to the one that contains this folder (two levels up).
"""
import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent

# Makefile defaults that decide which namelist variables are compiled (bin/Makefile)
MAKE_DEFAULTS = {'NDIM': '3', 'HYDRO': '1', 'MHD': '0', 'GRAV': '0', 'DO_RT': '0', 'DO_CR': '0', 'DO_RTZ': '0',
                 'NENER': '0', 'NION': '0', 'TURB': '0', 'TRCFLX': '0', 'MPI': '1', 'PATCH': ''}


def read_cfg(path):
    cfg = {}
    for raw in path.read_text().splitlines():
        line = raw.split('#', 1)[0].strip()
        if ':' in line:
            key, value = line.split(':', 1)
            cfg[key.strip().upper()] = value.strip()
    cfg['FLAGS'] = cfg.get('FLAGS', '').split()
    cfg['RUNS'] = cfg.get('RUNS', '').split()
    cfg['INPUTS'] = cfg.get('INPUTS', '').split()
    cfg['FAILS'] = cfg.get('FAILS', '').split()
    cfg['MAKEFILE'] = cfg.get('MAKEFILE', 'bin/Makefile')
    cfg['NCPU'] = int(cfg['NCPU']) if 'NCPU' in cfg else None
    if not cfg['RUNS'] and not cfg['FAILS']:
        raise SystemExit(f'{path}: no RUNS or FAILS')
    return cfg


def make_values(flags):
    """Make variables of a build: the Makefile defaults overridden by the flags (VAR=value)."""
    values = dict(MAKE_DEFAULTS)
    for flag in flags:
        if '=' in flag:
            key, value = flag.split('=', 1)
            values[key] = value
    return values


def defines(values):
    """Preprocessor symbols of a build, as bin/Makefile sets them."""
    out = {'NDIM': int(values['NDIM'])}
    for key in ('HYDRO', 'MHD', 'GRAV', 'DO_RT', 'DO_CR', 'DO_RTZ', 'TURB', 'TRCFLX'):
        if values.get(key, '0') == '1':
            out[key] = 1
    if out.get('MHD') or out.get('DO_CR'):
        out['HYDRO'] = 1
    for key in ('NENER', 'NION'):
        try:
            if int(values.get(key, '0')) > 0:
                out[key] = int(values[key])
        except ValueError:                          # NION computed from the RTZ species: assume set
            out[key] = 1
    if out.get('HYDRO'):                            # NVAR = NHYDRO + NENER + NPSCAL + NMETAL + NION
        try:
            nener = int(values.get('NENER', '0')) + (int(values.get('NCRGRP', '1')) if out.get('DO_CR') else 0)
            out['NVAR'] = 5 + nener + sum(int(values.get(k, '0')) for k in ('NPSCAL', 'NMETAL', 'NION'))
        except ValueError:                          # NION computed from the RTZ species: assume one
            out['NVAR'] = 6
    if values.get('MPI') != '1':
        out['WITHOUTMPI'] = 1
    return out


def _condition(expr, symbols):
    """Value of a #if expression; unknown forms count as true."""
    text = re.sub(r'defined\s*\(\s*(\w+)\s*\)', lambda m: '1' if m.group(1) in symbols else '0', expr)
    text = text.replace('&&', ' and ').replace('||', ' or ')
    text = re.sub(r'!(?!=)', ' not ', text)
    text = re.sub(r'\b[A-Za-z_]\w*\b', lambda m: m.group(0) if m.group(0) in ('and', 'or', 'not')
                  else str(symbols.get(m.group(0), 0)), text)
    try:
        return bool(eval(text, {'__builtins__': {}}, {}))
    except Exception:                               # noqa: BLE001  (an unparsed condition keeps the lines)
        return True


def active_lines(text, symbols):
    """Lines of a Fortran source kept by the preprocessor (#ifdef, #ifndef, #if, #elif, #else, #endif)."""
    stack, out = [], []                             # (this branch active, a branch already taken)
    for line in text.splitlines():
        token = line.strip().split(None, 1)
        directive = token[0] if token and token[0].startswith('#') else None
        arg = token[1] if len(token) > 1 else ''
        if directive in ('#ifdef', '#ifndef', '#if'):
            value = (arg.split()[0] in symbols) if directive == '#ifdef' else \
                    (arg.split()[0] not in symbols) if directive == '#ifndef' else _condition(arg, symbols)
            stack.append([value, value])
        elif directive == '#elif' and stack:
            value = not stack[-1][1] and _condition(arg, symbols)
            stack[-1] = [value, stack[-1][1] or value]
        elif directive == '#else' and stack:
            stack[-1] = [not stack[-1][1], True]
        elif directive == '#endif' and stack:
            stack.pop()
        elif directive is None and all(s[0] for s in stack):
            out.append(line)
    return out


def declared_namelists(ramses, values):
    """{group: set of variables} declared by the namelist statements of the source tree for a build."""
    symbols = defines(values)
    files = [p for p in ramses.rglob('*.f90') if 'patch' not in p.relative_to(ramses).parts[:1]]
    if values.get('PATCH'):
        files += list((ramses / 'bin' / values['PATCH']).resolve().glob('*.f90'))
    groups = {}
    for path in files:
        group, body, more = None, '', False
        for line in active_lines(path.read_text(errors='replace'), symbols) + ['']:
            code = line.split('!', 1)[0]
            start = re.match(r'\s*namelist\s*/\s*(\w+)\s*/(.*)', code, re.I)
            if more and not start:
                body += ' ' + code
                more = code.rstrip().endswith('&')
                continue
            if group:
                names = {n.strip().lower() for n in body.replace('&', ' ').split(',') if n.strip()}
                groups.setdefault(group, set()).update(names)
                group = None
            if start:
                group, body = start.group(1).lower(), start.group(2)
                more = code.rstrip().endswith('&')
    return groups


def used_namelists(path):
    """{group: set of variables} assigned in a namelist file."""
    used, group = {}, None
    for raw in Path(path).read_text(errors='replace').splitlines():
        line = re.sub(r"'[^']*'|\"[^\"]*\"", "''", raw).split('!', 1)[0].strip()
        if line.startswith('&'):
            group = line[1:].split()[0].lower() if len(line) > 1 else None
            used.setdefault(group, set())
            continue
        if line.startswith('/'):
            group = None
            continue
        if group:
            for match in re.finditer(r'([A-Za-z_]\w*)\s*(\([^)]*\))?\s*=', line):
                used[group].add(match.group(1).lower())
    return used


def missing_parameters(ramses, cfg, test_dir):
    """Namelist groups and variables of the test that this RAMSES tree does not read, as a list of strings."""
    declared = declared_namelists(ramses, make_values(cfg['FLAGS']))
    used = {}
    for nml in cfg['RUNS'] + cfg['FAILS']:
        for group, names in used_namelists(test_dir / nml).items():
            used.setdefault(group, set()).update(names)
    missing = []
    for group, names in used.items():
        if group not in declared:
            missing.append(f'&{group.upper()} (not read)')
        elif names - declared[group]:
            missing.append(f'&{group.upper()}: ' + ', '.join(sorted(names - declared[group])))
    return missing


def build(ramses, cfg, args, log_dir):
    """Build in _build/<tag>/bin with a copy of the Makefile and links to the source folders."""
    makefile = ramses / cfg['MAKEFILE']
    flags = cfg['FLAGS'] + ['MPI=1', f'COMPILER={args.compiler}', 'EXEC=port'] + args.make_args.split()
    if args.compiler == 'GNU':
        flags.append(f'MPIF90={args.mpif90}')
    tag = hashlib.sha1((str(ramses) + str(makefile) + ' '.join(flags)).encode()).hexdigest()[:10]
    root = HERE / '_build' / tag
    bindir = root / 'bin'
    if not bindir.exists():
        bindir.mkdir(parents=True)
        for entry in ramses.iterdir():
            if entry.name not in ('bin', '.git') and not (root / entry.name).exists():
                (root / entry.name).symlink_to(entry)
    for name, source in (('Makefile', makefile), ('deps.mk', makefile.parent / 'deps.mk')):
        if source.exists() and (not (bindir / name).exists() or (bindir / name).read_bytes() != source.read_bytes()):
            shutil.copy2(source, bindir / name)
    ndim = make_values(cfg['FLAGS'])['NDIM']
    log = log_dir / 'build.log'
    with log.open('w') as handle:
        handle.write('make ' + ' '.join(flags) + '\n')
        handle.flush()
        result = subprocess.run(['make', f'-j{args.jobs}', *flags], cwd=bindir, stdout=handle,
                                stderr=subprocess.STDOUT)
    exe = bindir / f'port{ndim}d'
    if result.returncode or not exe.exists():
        raise RuntimeError(f'build failed, see {log}')
    return exe


def find_input(name, test_dir, ramses):
    places = [test_dir, HERE, ramses, ramses.parent]
    places += [Path(p) for p in os.environ.get('PORT_INPUT_DIRS', '').split(':') if p]
    for place in places:
        if (place / name).is_file():
            return (place / name).resolve()
    raise RuntimeError(f'input file {name} not found (set PORT_INPUT_DIRS)')


def run_namelist(exe, nml, test_dir, inputs, ncpu, args, must_fail=False):
    run_dir = test_dir / ('run_' + Path(nml).stem)
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir()
    for path in inputs:
        (run_dir / path.name).symlink_to(path)
    for extra in test_dir.glob(Path(nml).stem + '.*'):
        if extra.suffix != '.nml' and extra.is_file():
            shutil.copy2(extra, run_dir / extra.name.split('.', 1)[1])
    command = [args.mpirun, '-np', str(ncpu), *args.mpirun_args.split(), str(exe), f'../{nml}']
    with (run_dir / 'run.log').open('w') as handle:
        handle.write(' '.join(command) + '\n')
        handle.flush()
        result = subprocess.run(command, cwd=run_dir, stdout=handle, stderr=subprocess.STDOUT,
                                timeout=args.timeout)
    if must_fail and not result.returncode:
        raise RuntimeError(f'run {nml} should have stopped, see {run_dir / "run.log"}')
    if result.returncode and not must_fail:
        raise RuntimeError(f'run {nml} failed, see {run_dir / "run.log"}')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('tests', nargs='*', help='test folders (default: all)')
    parser.add_argument('--ramses', default=str(HERE.parents[1]), help='RAMSES-2 root (with bin/, amr/, ...)')
    parser.add_argument('--np', type=int, default=4, help='MPI processes (a test may ask for fewer)')
    parser.add_argument('--jobs', type=int, default=6, help='parallel make jobs')
    parser.add_argument('--compiler', default='GNU', choices=('GNU', 'INTEL'))
    parser.add_argument('--mpif90', default='mpif90')
    parser.add_argument('--make-args', default='', help='extra make arguments, e.g. "NVECTOR=64"')
    parser.add_argument('--mpirun', default='mpirun')
    parser.add_argument('--mpirun-args', default='')
    parser.add_argument('--timeout', type=int, default=1800, help='seconds per run')
    parser.add_argument('--skip-run', action='store_true', help='only run the checks on existing outputs')
    parser.add_argument('--strict', action='store_true', help='count MISSING tests as failures')
    parser.add_argument('--save-figures', action='store_true',
                        help='copy the figure <test>.png of each PASSED test to <test>/ramses2.png (the image to commit)')
    args = parser.parse_args()
    ramses = Path(args.ramses).resolve()
    names = args.tests or sorted(p.parent.name for p in HERE.glob('*/test.cfg'))
    env = dict(os.environ, PORT_RAMSES_ROOT=str(ramses))
    results = []
    for name in names:
        test_dir = HERE / name
        cfg = read_cfg(test_dir / 'test.cfg')
        start = time.time()
        status, detail = 'FAILED', ''
        try:
            missing = missing_parameters(ramses, cfg, test_dir)
            if missing:
                status, detail = 'MISSING', '; '.join(missing)
                print(f'[{name}] not run: RAMSES-2 does not read {detail}', flush=True)
                results.append((name, status, time.time() - start, detail))
                continue
            if not args.skip_run:
                print(f'[{name}] building {" ".join(cfg["FLAGS"])}', flush=True)
                exe = build(ramses, cfg, args, test_dir)
                inputs = [find_input(n, test_dir, ramses) for n in cfg['INPUTS']]
                ncpu = min(args.np, cfg['NCPU'] or args.np)
                if make_values(cfg['FLAGS'])['NDIM'] == '1':
                    ncpu = max(ncpu, 2)             # serial 1D runs print the cells instead of writing outputs
                for nml in cfg['RUNS']:
                    print(f'[{name}] running {nml} on {ncpu} processes', flush=True)
                    run_namelist(exe, nml, test_dir, inputs, ncpu, args)
                for nml in cfg['FAILS']:
                    print(f'[{name}] running {nml} on {ncpu} processes (must stop)', flush=True)
                    run_namelist(exe, nml, test_dir, inputs, ncpu, args, must_fail=True)
            print(f'[{name}] checking', flush=True)
            check = subprocess.run([sys.executable, 'check.py'], cwd=test_dir, env=env,
                                   capture_output=True, text=True)
            (test_dir / 'check.log').write_text(check.stdout + check.stderr)
            print(check.stdout + check.stderr, flush=True)
            last = (check.stdout.strip().splitlines() or [''])[-1]
            status = 'PASSED' if check.returncode == 0 and last.startswith('PASSED') else 'FAILED'
            figure = test_dir / f'{name}.png'
            if args.save_figures and status == 'PASSED' and figure.exists():
                shutil.copy2(figure, test_dir / 'ramses2.png')
        except (RuntimeError, subprocess.TimeoutExpired) as error:
            detail = str(error)
            print(f'[{name}] {detail}', flush=True)
        results.append((name, status, time.time() - start, detail))
    print('\nSummary')
    for name, status, seconds, detail in results:
        print(f'  {name:24s} {status:8s} {seconds:7.1f} s  {detail}')
    bad = ('FAILED', 'MISSING') if args.strict else ('FAILED',)
    sys.exit(1 if any(r[1] in bad for r in results) else 0)


if __name__ == '__main__':
    main()
