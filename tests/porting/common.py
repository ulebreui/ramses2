"""Shared helpers of the porting tests: outputs, namelists, checks and reference data.

The outputs are read with utils/py/ramses_io.py of the RAMSES tree under test ($PORT_RAMSES_ROOT, set by run.py;
default: the tree that contains this folder). snapshot() and sinks() return the field names of the RAMSES-PL tests
(see FIELD_ALIASES and SINK_COLUMNS), so that the checks of the RAMSES-PL dev branch read RAMSES-2 outputs.
"""
import os
import re
import struct
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RAMSES_ROOT = Path(os.environ.get('PORT_RAMSES_ROOT', HERE.parents[1]))
sys.path.insert(0, str(RAMSES_ROOT / 'utils' / 'py'))
import ramses_io  # noqa: E402

# Constants of amr/constants.f90
C_CGS = 2.9979246e10
A_R = 7.5657233e-15
KB = 1.3806490e-16
MH = 1.6605390e-24
EV2ERG = 1.6021766e-12
G_CGS = 6.6740800e-08
M_SUN = 1.9891000e33
L_SUN = 3.8280000e33
R_SUN = 6.9550800e10
YR = 3.15576000e7
# The RAMSES-PL dev branch uses two values of pi: acos(-1) in the OSOS routines and the truncated pi of
# amr/constants.f90 in condinit_cloud and hydro_flag. RAMSES-2 uses acos(-1) everywhere. The checks accept both
# (cloud-ic finds the one of the run; the others are insensitive to the difference).
PI = np.pi                     # acos(-1)
PI_RAMSES = 6.2831853 / 2      # pi of amr/constants.f90 of RAMSES-PL (truncated)
PI_VALUES = {'acos(-1)': PI, '6.2831853/2 (amr/constants.f90)': PI_RAMSES}

# The reference results (reference.npz, reference.png) are those of the RAMSES-PL dev branch: they are not rewritten.
UPDATE = False

# Names of the RAMSES-PL tests for the RAMSES-2 output fields (RAMSES-2 name: test name). Both names are returned.
# The photon density of RAMSES-2 outputs, 'photon_flux_NN', is c N in code units, as 'photon_density_NN' in RAMSES-PL.
# The non-thermal variables are written as pressures in both codes ('non_thermal_energy_N' in RAMSES-PL).
FIELD_ALIASES = {'thermal_pressure': 'pressure'}
FIELD_PATTERNS = ((re.compile(r'^photon_flux_(\d\d)$'), r'photon_density_\1'),
                  (re.compile(r'^non_thermal_pressure_(\d+)$'), r'non_thermal_energy_\1'))
ION_FIELDS = ('xHI', 'xHII', 'xHeII', 'xHeIII')     # 'scalar_00', 'scalar_01', ... in the order of the output

# Sink fields of RAMSES-2 (name, component) and the column names of the RAMSES-PL sink files
SINK_COLUMNS = {('mass', 0): 'msink', ('pos', 0): 'x', ('pos', 1): 'y', ('pos', 2): 'z',
                ('vel', 0): 'vx', ('vel', 1): 'vy', ('vel', 2): 'vz',
                ('accel', 0): 'ax', ('accel', 1): 'ay', ('accel', 2): 'az',
                ('angmom', 0): 'lx', ('angmom', 1): 'ly', ('angmom', 2): 'lz',
                ('birth_date', 0): 'tform', ('merging_date', 0): 'tmerge', ('level', 0): 'level',
                ('birth_id', 0): 'id', ('merging_id', 0): 'idm'}


def output_numbers(run_dir):
    return sorted(int(p.name[7:]) for p in Path(run_dir).glob('output_[0-9][0-9][0-9][0-9][0-9]'))


def _output_path(run_dir, iout):
    path = Path(run_dir) / f'output_{iout:05d}'
    if not (path / 'info.txt').is_file():
        raise RuntimeError(f'cannot read output_{iout:05d} in {run_dir}')
    return path


def snapshot(run_dir, iout, rt=False, hydro=True):
    """Leaf cells of output iout: a dict of float64 arrays plus 'info', the units and 'boxlen'.

    Keys: 'x', 'y', 'z' (cell centres, code units), 'dx', 'level', every grid variable under its RAMSES-2 name
    and its 'component/name', and the aliases of FIELD_ALIASES, FIELD_PATTERNS and ION_FIELDS. RAMSES-2 writes
    the grid variables in single precision. rt and hydro are kept for compatibility: all components are read.
    """
    path = _output_path(run_dir, iout)
    info = ramses_io.rd_info_txt(str(path / 'info.txt'))
    cells = ramses_io.leaf_cells(str(path))
    data = {'info': info, 'level': np.asarray(cells.level), 'dx': np.asarray(cells.dx, dtype=float)}
    for idim, coord in enumerate(('x', 'y', 'z')[:cells.ndim]):
        data[coord] = np.asarray(cells.x[idim], dtype=float)
    ions = []
    for (comp, var), values in cells.values.items():
        values = np.asarray(values, dtype=float)
        data[f'{comp}/{var}'] = values
        data.setdefault(var, values)
        if var in FIELD_ALIASES:
            data.setdefault(FIELD_ALIASES[var], values)
        for pattern, alias in FIELD_PATTERNS:
            if pattern.match(var):
                data.setdefault(pattern.sub(alias, var), values)
        if var in ION_FIELDS:
            ions.append(values)
    for k, values in enumerate(ions):
        data.setdefault(f'scalar_{k:02d}', values)
    for key in ('unit_l', 'unit_d', 'unit_t', 'boxlen', 'time'):
        data.setdefault(key, info[key])
    return data


def field(data, prefix):
    """The array whose name starts with prefix (e.g. 'non_thermal_energy', whose index depends on ndim)."""
    keys = sorted(k for k in data if k.startswith(prefix))
    if not keys:
        raise KeyError(f'no field {prefix}* in output')
    return data[keys[0]]


def sinks(run_dir, iout):
    """Sinks of output iout as a dict of float64 arrays, sorted by sink id.

    Columns: the RAMSES-PL names of SINK_COLUMNS ('msink', 'x', 'vz', 'lz', 'tform', ...) and every other field
    of sink_header.txt under its own name ('name' for one component, 'name_1', 'name_2', ... for several).
    Without sinks in the output, every column is empty. RAMSES-2 writes the sink fields in single precision.
    """
    out = ramses_io.Output(str(_output_path(run_dir, iout)))
    fields = out.part_fields.get('sink', [])
    columns = {}
    for name, _, ncomp in fields:
        parts = [np.atleast_2d(np.asarray(f.read_field(name), dtype=float)) for f in out.part.get('sink', [])]
        values = np.concatenate(parts, axis=1) if parts else np.zeros((ncomp, 0))
        values = values.reshape(ncomp, -1)
        for icomp in range(ncomp):
            key = SINK_COLUMNS.get((name, icomp), name if ncomp == 1 else f'{name}_{icomp + 1}')
            columns[key] = values[icomp]
    if 'id' in columns:
        order = np.argsort(columns['id'], kind='stable')
        columns = {key: values[order] for key, values in columns.items()}
    return columns


def namelist(path, name, index=0):
    """Value number `index` of `name` in a namelist file (numbers as float, strings without quotes)."""
    for raw in Path(path).read_text().splitlines():
        line = raw.split('!', 1)[0].strip()
        if '=' not in line:
            continue
        key, value = line.split('=', 1)
        if key.strip().lower() != name.lower():
            continue
        items = [v.strip() for v in value.split(',') if v.strip()]
        expanded = []
        for item in items:
            if '*' in item and not item.startswith(("'", '"')):
                count, val = item.split('*', 1)
                expanded += [val] * int(count)
            else:
                expanded.append(item)
        item = expanded[index]
        if item[0] in "'\"":
            return item.strip("'\"")
        if item.lower() in ('.true.', '.false.'):
            return item.lower() == '.true.'
        return float(item.replace('d', 'e').replace('D', 'E'))
    raise KeyError(f'{name} not in {path}')


class Report:
    """Collect named checks; finish() prints them and PASSED or FAILED (last line), and exits."""

    def __init__(self, title):
        self.title = title
        self.rows = []          # (label, ok, value, limit)

    def check(self, label, ok, value='', limit=''):
        self.rows.append((label, bool(ok), value, limit))
        return bool(ok)

    def close(self, label, value, expected, rtol, atol=0.0):
        value, expected = float(value), float(expected)
        err = abs(value - expected)
        ok = np.isfinite(value) and err <= atol + rtol * abs(expected)
        return self.check(label, ok, f'{value:.6g} vs {expected:.6g}',
                          f'rel {rtol:g}' + (f' abs {atol:g}' if atol else ''))

    def below(self, label, value, limit):
        return self.check(label, np.isfinite(value) and value <= limit, f'{value:.3g}', f'<= {limit:g}')

    def above(self, label, value, limit):
        return self.check(label, np.isfinite(value) and value >= limit, f'{value:.3g}', f'>= {limit:g}')

    def reference(self, arrays, rtol, path='reference.npz'):
        """Compare arrays with the stored reference (relative L1 error), or store them with UPDATE."""
        path = Path(path)
        if UPDATE:
            np.savez(path, **{k: np.asarray(v, dtype=float) for k, v in arrays.items()})
            self.check(f'reference written ({path.name})', True)
            return
        if not path.exists():
            self.check(f'reference {path.name} exists', False)
            return
        ref = np.load(path)
        for key, value in arrays.items():
            tol = rtol[key] if isinstance(rtol, dict) else rtol
            if key not in ref:
                self.check(f'reference {key}', False, 'missing')
                continue
            a, b = np.asarray(value, dtype=float), ref[key]
            if a.shape != b.shape:
                self.check(f'reference {key}', False, f'shape {a.shape} vs {b.shape}')
                continue
            self.below(f'reference {key} (rel. L1)', rel_l1(a, b), tol)

    def finish(self):
        width = max(len(r[0]) for r in self.rows) if self.rows else 10
        print(self.title)
        for label, ok, value, limit in self.rows:
            print(f'  {"ok   " if ok else "FAIL "} {label:{width}s}  {value}  {limit}')
        passed = all(r[1] for r in self.rows) and self.rows
        print('PASSED' if passed else 'FAILED')
        sys.exit(0 if passed else 1)


def rel_l1(a, b):
    a, b = np.ravel(np.asarray(a, float)), np.ravel(np.asarray(b, float))
    norm = np.sum(np.abs(b))
    if norm == 0.0:
        return float(np.max(np.abs(a - b))) if a.size else 0.0
    return float(np.sum(np.abs(a - b)) / norm)


class OpacityTable:
    """Vaytet et al. (2013) grey opacities, looked up as in rt/rt_parameters.f90 (log10 kappa, trilinear)."""

    def __init__(self, path='vaytet_grey_opacities3D.bin'):
        raw = Path(path).read_bytes()
        records, pos = [], 0
        while pos < len(raw):
            n = struct.unpack('<i', raw[pos:pos + 4])[0]
            records.append(raw[pos + 4:pos + 4 + n])
            pos += n + 8
        nx, ny, nz = struct.unpack('<3i', records[0][:12])
        self.dx, self.dy, self.dz = struct.unpack('<9d', records[0][12:])[:3]
        self.x, self.y, self.z = (np.frombuffer(r) for r in records[1:4])
        self.planck_table = np.frombuffer(records[4]).reshape(nz, ny, nx)
        self.rosseland_table = np.frombuffer(records[5]).reshape(nz, ny, nx)

    def _lookup(self, table, rho, temp):
        x, y = np.log10(rho), np.log10(temp)
        z = y
        i = np.clip(np.floor((x - self.x[0]) / self.dx).astype(int), 0, self.x.size - 2)
        j = np.clip(np.floor((y - self.y[0]) / self.dy).astype(int), 0, self.y.size - 2)
        k = np.clip(np.floor((z - self.z[0]) / self.dz).astype(int), 0, self.z.size - 2)
        fx = (x - self.x[i]) / (self.x[i + 1] - self.x[i])
        fy = (y - self.y[j]) / (self.y[j + 1] - self.y[j])
        fz = (z - self.z[k]) / (self.z[k + 1] - self.z[k])
        c00 = table[k, j, i] * (1 - fx) + table[k, j, i + 1] * fx
        c10 = table[k, j + 1, i] * (1 - fx) + table[k, j + 1, i + 1] * fx
        c01 = table[k + 1, j, i] * (1 - fx) + table[k + 1, j, i + 1] * fx
        c11 = table[k + 1, j + 1, i] * (1 - fx) + table[k + 1, j + 1, i + 1] * fx
        c0 = c00 * (1 - fy) + c10 * fy
        c1 = c01 * (1 - fy) + c11 * fy
        return 10.0 ** (c0 * (1 - fz) + c1 * fz)

    def planck(self, rho, temp):
        """Planck mean [cm2/g] at density rho [g/cm3] and temperature temp [K] (gas = radiation)."""
        return self._lookup(self.planck_table, rho, temp)

    def rosseland(self, rho, temp):
        return self._lookup(self.rosseland_table, rho, temp)


def temperature_over_mu(data, gamma):
    """T/mu [K] from the thermal pressure of the output."""
    unit_v = data['unit_l'] / data['unit_t']
    return data['pressure'] / data['density'] * unit_v ** 2 * MH / KB


def plot(name, panels, ncol=None, suptitle=None):
    """Write <name>.pdf and <name>.png: one panel per dict with keys
    title, curves (list of (x, y, style, label)), xlabel, ylabel and optional logx, logy, image
    (an (array, extent) pair drawn with imshow instead of curves; 'cmap' 'RdBu_r' centres it on 0)."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ncol = ncol or len(panels)
    nrow = (len(panels) + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(4.6 * ncol, 3.8 * nrow), squeeze=False)
    for ax in axes.flat[len(panels):]:
        ax.axis('off')
    for ax, panel in zip(axes.flat, panels):
        if 'image' in panel:
            image, extent = panel['image']
            limit = np.nanmax(np.abs(image)) if panel.get('cmap') == 'RdBu_r' else None
            shown = ax.imshow(image, origin='lower', extent=extent, aspect='equal', cmap=panel.get('cmap', 'viridis'),
                              vmin=-limit if limit else None, vmax=limit)
            fig.colorbar(shown, ax=ax, label=panel.get('clabel', ''))
        for x, y, style, label in panel.get('curves', []):
            ax.plot(x, y, style, label=label, ms=4, lw=1.5)
        ax.set_title(panel['title'], fontsize=10)
        ax.set_xlabel(panel.get('xlabel', ''))
        ax.set_ylabel(panel.get('ylabel', ''))
        if panel.get('logx'):
            ax.set_xscale('log')
        if panel.get('logy'):
            ax.set_yscale('log')
        if panel.get('curves'):
            ax.legend(fontsize=7)
    if suptitle:
        fig.suptitle(suptitle)
    fig.tight_layout()
    fig.savefig(f'{name}.pdf')
    fig.savefig(f'{name}.png', dpi=110)
    plt.close(fig)


class HosokawaTrack:
    """Protostar luminosity and radius from the Hosokawa table, as pm/hosokawa_module.f90 computes them."""

    def __init__(self, path):
        lines = Path(path).read_text().split('\n')
        ntrack, nrow, _ = (int(v) for v in lines[0].split())
        sizes = [int(v) for v in lines[1].split()]
        rows = np.array([[float(v) for v in line.split()] for line in lines[2:2 + ntrack * nrow]])
        rows = rows.reshape(ntrack, nrow, 4)
        self.tracks = [rows[i, :sizes[i]] for i in range(ntrack)]       # columns: log M, log Mdot, log L, log R
        self.log_mdot = np.array([track[-1, 1] for track in self.tracks])

    def _along(self, it, lm):
        track = self.tracks[it]
        if lm <= track[0, 0]:
            return track[0, 2:4]
        if lm > track[-1, 0]:
            return track[-1, 2:4]
        hi = np.searchsorted(track[:, 0], lm)          # first index with log M >= lm
        lo = hi - 1
        w = (lm - track[lo, 0]) / (track[hi, 0] - track[lo, 0])
        return (1 - w) * track[lo, 2:4] + w * track[hi, 2:4]

    def properties(self, mass_msun, age_yr):
        """Return (L / L_sun, R / R_sun) of a protostar of the given mass and age."""
        if mass_msun <= 0.071:
            return 0.0, 0.0
        lm = np.log10(mass_msun)
        rate = np.log10(mass_msun) - np.log10(age_yr) if age_yr > 0 else self.log_mdot[-1]
        if rate <= self.log_mdot[0]:
            result = self._along(0, lm)
        elif rate >= self.log_mdot[-1]:
            result = self._along(len(self.tracks) - 1, lm)
        else:
            hi = np.searchsorted(self.log_mdot, rate)
            lo = hi - 1
            w = (rate - self.log_mdot[lo]) / (self.log_mdot[hi] - self.log_mdot[lo])
            result = (1 - w) * self._along(lo, lm) + w * self._along(hi, lm)
        return 10 ** result[0], 10 ** result[1]


def blackbody_fractions(temperature, lower_ev, upper_ev):
    """Fraction of the power of a blackbody in each photon group [lower, upper] (upper 0: no limit)."""
    from scipy.integrate import quad
    kt = KB * temperature / EV2ERG
    out = []
    for lo, hi in zip(lower_ev, upper_ev):
        a = min(lo / kt, 80.0)
        b = min(hi / kt, 80.0) if hi > 0 else 80.0
        out.append(quad(lambda x: x ** 3 / np.expm1(x), a, b, epsabs=0, epsrel=1e-12)[0] * 15 / np.pi ** 4 if b > a else 0.0)
    return np.array(out)


class BlackbodyBands:
    """Blackbody band fractions of a set of photon groups, cached by temperature."""

    def __init__(self, lower_ev, upper_ev):
        self.lower, self.upper, self.cache = list(lower_ev), list(upper_ev), {}

    def fractions(self, temperature):
        if temperature not in self.cache:
            self.cache[temperature] = blackbody_fractions(temperature, self.lower, self.upper)
        return self.cache[temperature]


def cloud_parameters(mass_msun, cont, rap, ff_sct, ff_rt, bl_fac, t2_eos, unit_d, unit_l, unit_t, pi=PI_RAMSES):
    """Core radius r_0, central density d_c, box length, rotation rate and sound speed of hydro/condinit_cloud.f90
    (code units), with the given value of pi (that of amr/constants.f90 on this branch)."""
    scale_v = unit_l / unit_t
    scale_t2 = MH / KB * scale_v ** 2
    mass = mass_msun * M_SUN / (unit_d * unit_l ** 3)
    cs = np.sqrt(t2_eos / scale_t2)
    zeta = np.sqrt(cont - 1.0)
    res_int = 0.0
    for i in range(1, 1001):
        res_int += np.log(1.0 + (zeta / 1000 * i) ** 2) * zeta / 1000
    res_int = zeta * np.log(1.0 + zeta ** 2) - res_int
    r_0 = mass / (2 * pi * rap * res_int) * ff_sct ** 2 / (3 * pi / 32) / cs ** 2
    d_c = mass / (2 * pi * rap * res_int) / r_0 ** 3
    boxlen = bl_fac * r_0 * zeta * max(rap, 1.0) * 4.0
    omega = ff_rt * 2 * pi * np.sqrt(32 * d_c / 3 / pi)
    return {'r_0': r_0, 'd_c': d_c, 'boxlen': boxlen, 'omega': omega, 'cs': cs, 'zeta': zeta, 'scale_t2': scale_t2}


LOG_FLOAT = r'([-+0-9.Ee]+)'


def cloud_expected(nml, data, log):
    """INIT=CLOUD: the parameters printed in the log, the formulas with the pi of the run (the value whose box length
    is closest to the printed one) and the expected density, pressure and velocity of every cell of output data."""
    get = lambda name: namelist(nml, name)  # noqa: E731
    printed = dict(zip(('r_0', 'd_c', 'zeta'), map(float, re.search(
        rf'CLOUD: r_0 =\s*{LOG_FLOAT}, rho_c =\s*{LOG_FLOAT}, zeta =\s*{LOG_FLOAT}', log).groups())))
    printed['boxlen'], printed['mass_sph'] = map(float, re.search(
        rf'CLOUD: boxlen =\s*{LOG_FLOAT}, mass_sph =\s*{LOG_FLOAT}', log).groups())
    candidates = {name: cloud_parameters(get('mass_c'), get('cont'), get('rap'), get('ff_sct'), get('ff_rt'),
                                         get('bl_fac'), get('eos_T2'), data['unit_d'], data['unit_l'], data['unit_t'],
                                         pi=value) | {'pi': value}
                  for name, value in PI_VALUES.items()}
    pi_name = min(candidates, key=lambda name: abs(candidates[name]['boxlen'] / printed['boxlen'] - 1))
    par = candidates[pi_name] | {'pi_name': pi_name, 'printed': printed}
    # Mass of the mass refinement criterion: rho_c / cont (boxlen / 2**levelmin)**3
    par['mass_sph'] = par['d_c'] / get('cont') * (par['boxlen'] / 2 ** get('levelmin')) ** 3
    delta, theta, cont, rap = get('delta_rho'), np.radians(get('theta_mag')), get('cont'), get('rap')
    zeta, r_0, d_c, cs, omega = par['zeta'], par['r_0'], par['d_c'], par['cs'], par['omega']
    x, y, z = (data[k] - 0.5 * par['boxlen'] for k in ('x', 'y', 'z'))
    eli = (x / r_0) ** 2 + (y / r_0) ** 2 + (z / (r_0 * rap)) ** 2
    core = eli <= zeta ** 2
    phi = np.arctan2(z, np.cos(theta) * x - np.sin(theta) * y)
    rho = np.where(core, d_c / (1 + eli) * (1 + delta * np.cos(2 * phi)), d_c / cont / 10.0)
    # P_WNM = 8000 K / scale_T2 * 0.5 cm-3 / scale_nH, scale_nH = X_H / m_H * unit_d (X_H = 0.76)
    p_wnm = 8000.0 / par['scale_t2'] * 0.5 / (0.76 / 1.6605390e-24 * data['unit_d'])
    pressure = np.where(core, np.maximum(rho * cs ** 2, p_wnm), np.maximum(rho * cs ** 2, p_wnm / 0.8))
    spin = (x / r_0) ** 2 + (y / r_0) ** 2 + (z / r_0) ** 2 < (zeta * rap) ** 2
    vel = [np.where(spin, -omega * z * np.sin(theta), 0.0), np.where(spin, omega * z * np.cos(theta), 0.0),
           np.where(spin, omega * (x * np.sin(theta) - y * np.cos(theta)), 0.0)]
    par['vfac'] = 0.0
    if get('ff_vct') != 0:
        rows = np.loadtxt(Path(nml).parent / f'run_{Path(nml).stem}' / 'init_turb.data', skiprows=1)
        n = round(len(rows) ** (1 / 3))
        field = rows[:, 3:6].reshape(n, n, n, 3)                      # [k, j, i]: x fastest in the file
        ltb = par['boxlen'] / get('bl_fac')
        g = ltb * ((np.arange(n) + 0.5) / n - 0.5)
        gz, gy, gx = np.meshgrid(g, g, g, indexing='ij')
        geli = (gx / r_0) ** 2 + (gy / r_0) ** 2 + (gz / (r_0 * rap)) ** 2
        w = np.where(geli < zeta ** 2, d_c / (1 + geli), 0.0)[..., None]
        mean = (w * field).sum(axis=(0, 1, 2)) / w.sum()
        vrms = np.sqrt(np.sum((w * field ** 2).sum(axis=(0, 1, 2)) / w.sum() - mean ** 2))
        par['vfac'] = get('ff_vct') * np.sqrt(32 * d_c / 3 / par['pi']) * r_0 / vrms
        index = [np.floor((c / ltb + 0.5) * n).astype(int) % n for c in (x, y, z)]
        turb = par['vfac'] * (field[index[2], index[1], index[0]] - mean)
        vel = [v + turb[:, k] for k, v in enumerate(vel)]
    return par, {'x': x, 'y': y, 'z': z, 'eli': eli, 'core': core, 'phi': phi, 'rho': rho, 'pressure': pressure,
                 'vel': vel}
