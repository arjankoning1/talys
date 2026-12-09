#!/usr/bin/env python3
"""Convert pyEGAF JSON to a versioned TALYS ASCII capture database.
Standard library only. See README.md for the format and quality policy.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from collections import Counter

URL = 'https://github.com/AaronMHurst/python_egaf.git'
SUBDIR = Path('pyEGAF/EGAF_JSON')
MISSING = -1.0
THERMAL = 2.53e-8  # MeV, convention for thermal cross sections
FORMAT = 2


def number(x):
    if isinstance(x, bool) or x is None:
        return None
    try:
        v = float(x)
    except (ValueError, TypeError):
        return None
    return v if math.isfinite(v) else None


def integer(x):
    v = number(x)
    return int(v) if v is not None and v.is_integer() else None


def val(x, scale=1.0):
    v = number(x)
    return MISSING if v is None or v < 0 else v * scale


def idx(x):
    v = integer(x)
    return -1 if v is None or v < 0 else v


def records(x):
    if isinstance(x, dict):
        return [x]
    if isinstance(x, list) and all(isinstance(y, dict) for y in x):
        return x
    if x is None:
        return []
    raise ValueError('Expected object or list of objects')


def token(x):
    # Single token safe for list-directed Fortran input, including '/' and ','.
    from urllib.parse import quote
    return '-' if x is None or x == '' else quote(str(x), safe='+-._')


def flag(x):
    return int(x) if isinstance(x, bool) else -1


def real_text(v, uncertainty=None, energy=False):
    """Five decimals by default; retain meaningful small/high-precision values.

    Energy values retain source precision to 1e-10 MeV. Other real quantities
    retain a relative precision of 1e-5 and, where known, 0.1 of the uncertainty.
    No nonzero value is rounded to zero. Missing sentinels remain explicit.
    """
    if v == 0. or v in (-1., -999.):
        return f'{v:.5f}'
    limit = min(abs(v) * 1e-5, 1e-10) if energy else abs(v) * 1e-5
    if uncertainty is not None and uncertainty > 0:
        limit = min(limit, 0.1 * uncertainty)
    def sufficient(t):
        return float(t) != 0. and abs(float(t) - v) <= limit + abs(v)*1e-15
    if 1e-4 <= abs(v) < 1e7:
        for n in range(5, 11):
            t = f'{v:.{n}f}'
            if sufficient(t):
                return t
    for n in range(5, 13):
        t = f'{v:.{n}E}'
        if sufficient(t):
            return t
    return f'{v:.16E}'


def row(*items):
    return items


def table(title, headers, rows, energy_cols=(), uncertainties=None):
    """Make a single aligned table, preserving whitespace-delimited records."""
    uncertainties = uncertainties or {}
    rendered = []
    for r in rows:
        if len(r) != len(headers):
            raise ValueError(f'{title}: expected {len(headers)} columns, got {len(r)}')
        rendered.append([real_text(v, r[uncertainties[i]] if i in uncertainties else None,
                                   i in energy_cols) if isinstance(v, float) else str(v)
                         for i, v in enumerate(r)])
    widths = [max(len(h), max((len(r[i]) for r in rendered), default=0))
              for i, h in enumerate(headers)]
    def line(r):
        return '  '.join(v.rjust(w) for v, w in zip(r, widths))
    return [f'# {title}', '# ' + line(headers), *('  ' + line(r) for r in rendered)]


def close(a, b, tol=1e-5):
    return math.isclose(a, b, rel_tol=tol, abs_tol=1e-12)


def convert(d, source, sha, tolerance=0.02):
    issues = []
    def issue(severity, code, detail):
        issues.append((severity, code, str(detail)))

    z = integer(d.get('nucleusTargetZ'))
    a = integer(d.get('nucleusTargetA'))
    zr = integer(d.get('nucleusZ'))
    ar = integer(d.get('nucleusA'))
    symbol = d.get('nucleusTargetElement')
    if not isinstance(symbol, str) or not re.fullmatch(r'[A-Z][a-z]?', symbol):
        raise ValueError('Invalid target element')
    if z is None or a is None or not 1 <= z <= a or (zr, ar) != (z, a+1):
        raise ValueError('Invalid target/residual identity for (n,gamma)')
    if d.get('nucleusTargetID') != f'{symbol}{a}' or d.get('nucleusID') != f'{symbol}{ar}':
        raise ValueError('Target/residual ID mismatch')
    if d.get('unitEnergy') not in ('keV', 'MeV', 'eV'):
        raise ValueError('Unknown energy unit')
    ef = {'keV': 1e-3, 'MeV': 1., 'eV': 1e-6}[d['unitEnergy']]
    norms = [r for n in records(d.get('neutronCaptureNormalization'))
             for r in records(n.get('normalizationRecord'))]
    if len(norms) != 1:
        issue('REVIEW', 'NORMALIZATION_COUNT', len(norms))
    norm = norms[0] if len(norms) == 1 else {}
    units = {'b': 1000., 'mb': 1., 'ub': 1e-3, 'µb': 1e-3, 'μb': 1e-3}
    cf = units.get(norm.get('unitAdoptedCrossSection'))
    if cf is None:
        issue('REVIEW', 'UNKNOWN_XS_UNIT', norm.get('unitAdoptedCrossSection'))
    def xs(x):
        return val(x, cf) if cf is not None else MISSING
    cap = xs(norm.get('adoptedTotalThermalCaptureCrossSection'))
    dcap = xs(norm.get('dAdoptedTotalThermalCaptureCrossSection'))
    if cap <= 0:
        issue('REVIEW', 'NO_CAPTURE_XS', cap)
    mult = val(norm.get('multiplierIsotopicCorrection'))
    dmult = val(norm.get('dMultiplierIsotopicCorrection'))
    qrec = records(d.get('recordQ'))
    if len(qrec) != 1:
        issue('REVIEW', 'Q_RECORD_COUNT', len(qrec))
    q = qrec[0] if len(qrec) == 1 else {}
    sn = val(q.get('energyNeutronSeparationAME2020'), ef)
    dsn = val(q.get('dEnergyNeutronSeparationAME2020'), ef)
    snegaf = val(q.get('energyNeutronSeparationEGAF'), ef)
    dsnegaf = val(q.get('dEnergyNeutronSeparationEGAF'), ef)
    if sn <= 0:
        issue('REVIEW', 'NO_AME_SN', sn)
    if sn > 0 and snegaf > 0 and abs(sn-snegaf) > max(.005, 5*math.hypot(max(0., dsn), max(0., dsnegaf))):
        issue('WARN', 'SN_DISAGREEMENT', f'AME={sn:g}, EGAF={snegaf:g} MeV')

    levels = records(d.get('levelScheme'))
    ids = {}
    for lev in levels:
        i = idx(lev.get('levelIndex'))
        if i < 0 or i in ids:
            raise ValueError(f'Invalid or duplicate level index {i}')
        ids[i] = lev
    if not ids:
        issue('REVIEW', 'NO_LEVELS', '')
    if 0 not in ids or val(ids[0].get('levelEnergy'), ef) != 0:
        issue('WARN', 'GROUND_INDEX', 'Index 0 not a zero-energy level')
    gammas = [(idx(lev.get('levelIndex')), g) for lev in levels
              for g in records(lev.get('gammaDecay'))]
    primary_states = {owner for owner, g in gammas if g.get('gammaTransitionType') == 'primary'}
    if len(primary_states) > 1:
        issue('WARN', 'MULTIPLE_CAPTURE_STATES', sorted(primary_states))
    nprimary = sum(g.get('gammaTransitionType') == 'primary' for _, g in gammas)
    nsecondary = sum(g.get('gammaTransitionType') == 'secondary' for _, g in gammas)
    for key, actual in [('totalNumberLevels', len(levels)), ('totalNumberGammas', len(gammas)),
                        ('numberPrimaryGammas', nprimary), ('numberSecondaryGammas', nsecondary)]:
        if integer(d.get(key)) != actual:
            issue('WARN', 'COUNT_MISMATCH', f'{key}: source={d.get(key)} actual={actual}')
    if not nprimary:
        issue('WARN', 'NO_PRIMARIES', 'Secondary data may still be useful')

    levrows = []
    spinrows = []
    nspin = 0
    for i, lev in sorted(ids.items()):
        e = val(lev.get('levelEnergy'), ef)
        de = val(lev.get('dLevelEnergy'), ef)
        if e < 0:
            issue('REVIEW', 'MISSING_LEVEL_ENERGY', i)
        half = records(lev.get('isomerDecay'))
        if len(half) > 1:
            issue('WARN', 'MULTIPLE_HALFLIVES', i)
        h = half[0] if len(half) == 1 else {}
        spins = records(lev.get('spins'))
        nspin += len(spins)
        levrows.append(row(i, int(i in primary_states), e, de,
                           flag(lev.get('levelIsIsomer')), val(h.get('halfLifeConverted')),
                           val(h.get('dHalfLifeConverted')), len(spins)))
        for spin_id, s in enumerate(spins, start=1):
            parity = integer(s.get('parity'))
            spinrows.append(row(i, spin_id, val(s.get('spinReal')), parity if parity in (-1, 0, 1) else 0,
                               flag(s.get('spinIsTentative')), flag(s.get('parityIsTentative')),
                               flag(s.get('spinIsLimit')), token(s.get('spinLimits'))))

    gammarows = []
    intensityrows = []
    primary_sum = 0.
    gamma_sum = 0.
    energy_sum = 0.
    nvalid = 0
    seen = set()
    for gid, (owner, g) in enumerate(gammas, start=1):
        p = {'primary': 1, 'secondary': 0}.get(g.get('gammaTransitionType'), -1)
        i, j = idx(g.get('levelIndexInitial')), idx(g.get('levelIndexFinal'))
        ei, ej = val(g.get('levelEnergyInitial'), ef), val(g.get('levelEnergyFinal'), ef)
        eg, deg = val(g.get('gammaEnergy'), ef), val(g.get('dGammaEnergy'), ef)
        usable = 1
        if p < 0 or eg <= 0:
            issue('REVIEW', 'INVALID_TRANSITION', gid)
            usable = 0
        if i != owner or i not in ids or j not in ids or i == j or (ei >= 0 and ej >= 0 and ei <= ej):
            issue('WARN', 'UNRESOLVED_PLACEMENT', f'line {gid}: {i}->{j}, owner {owner}')
            usable = 0
        for k, ek in [(i, ei), (j, ej)]:
            if k in ids:
                el = val(ids[k].get('levelEnergy'), ef)
                dl = val(ids[k].get('dLevelEnergy'), ef)
                if ek >= 0 and el >= 0 and abs(ek-el) > max(.001, 5*max(dl,0.)):
                    issue('WARN', 'LEVEL_ENERGY_MISMATCH', f'line {gid}, level {k}: {ek:g} vs {el:g}')
                    usable = 0
        key = (i,j,eg)
        if key in seen:
            issue('REVIEW', 'DUPLICATE_TRANSITION', f'line {gid}: {key}')
            usable = 0
        seen.add(key)
        alpha_raw = val(g.get('calculatedTotalInternalConversionCoefficient'))
        # pyEGAF documents zero placeholders; do not identify these as known zero.
        alpha = alpha_raw if alpha_raw > 0 else MISSING
        dalpha = val(g.get('dCalculatedTotalInternalConversionCoefficient')) if alpha > 0 else MISSING
        intensity = records(g.get('gammaAbsoluteIntensities'))
        if len(intensity) != 1:
            issue('REVIEW', 'INTENSITY_COUNT', f'line {gid}: {len(intensity)}')
            usable = 0
        r = intensity[0] if len(intensity) == 1 else {}
        y = val(r.get('populationPerNeutronCapture'))
        dy = val(r.get('dPopulationPerNeutronCapture'))
        x = xs(r.get('partialIsotopicCrossSection'))
        dx = xs(r.get('dPartialIsotopicCrossSection'))
        xe = xs(r.get('partialElementalCrossSection'))
        if y < 0 or x < 0:
            issue('WARN', 'MISSING_INTENSITY', gid)
            usable = 0
        if cap > 0 and x >= 0 and y >= 0 and not close(y, x/cap):
            issue('REVIEW', 'YIELD_XS_MISMATCH', f'line {gid}: {y:g} vs {x/cap:g}')
            usable = 0
        if x >= 0 and xe >= 0 and mult > 0 and not close(x, xe*mult):
            issue('REVIEW', 'ISOTOPIC_XS_MISMATCH', f'line {gid}: {x:g} vs {xe*mult:g}')
            usable = 0
        if y >= 0:
            nvalid += 1
            gamma_sum += y
            if eg > 0:
                energy_sum += eg*y
            if p == 1:
                primary_sum += y
            if y > 1 + tolerance:
                issue('REVIEW', 'INDIVIDUAL_YIELD_EXCESS', f'line {gid}: {y:.8g}')
                usable = 0
            elif y > 1:
                issue('WARN', 'INDIVIDUAL_YIELD_GT_ONE', f'line {gid}: {y:.8g}')
        # Keep raw source quantities, including unusable lines. Extra intensities
        # are represented by separate intensity rows, not merged or counted twice.
        gammarows.append(row(gid, p, usable, i, j, ei, ej, eg, deg, x, dx, y, dy,
                             alpha, dalpha, token(g.get('multipolarity')), flag(g.get('multipolarityIsTentative')),
                             flag(g.get('multipolarityIsAssumed')), number(g.get('mixingRatio')) if number(g.get('mixingRatio')) is not None else -999.0,
                             val(g.get('dMixingRatio')), len(intensity)))
        for intensity_id, ir in enumerate(intensity, start=1):
            intensityrows.append(row(gid, intensity_id, xs(ir.get('partialElementalCrossSection')), xs(ir.get('dPartialElementalCrossSection')),
                                 xs(ir.get('partialIsotopicCrossSection')), xs(ir.get('dPartialIsotopicCrossSection')),
                                 val(ir.get('populationPerNeutronCapture')), val(ir.get('dPopulationPerNeutronCapture'))))
    if nvalid != len(gammas):
        issue('WARN', 'INCOMPLETE_YIELDS', f'{nvalid}/{len(gammas)}')
    if primary_sum > 1+tolerance:
        issue('REVIEW', 'PRIMARY_SUM_EXCESS', primary_sum)
    elif primary_sum > 1:
        issue('WARN', 'PRIMARY_SUM_GT_ONE', primary_sum)
    reference_sn = sn if sn > 0 else snegaf
    if reference_sn > 0 and energy_sum > reference_sn*(1+tolerance):
        issue('REVIEW', 'PHOTON_ENERGY_EXCESS', f'{energy_sum:g} > {reference_sn:g} MeV')
    elif reference_sn > 0 and energy_sum > reference_sn:
        issue('WARN', 'PHOTON_ENERGY_GT_SN', f'{energy_sum:g} > {reference_sn:g} MeV')
    review = any(s == 'REVIEW' for s, _, _ in issues)
    status = 0 if review else 1
    filename = f'{symbol}{a:03d}.egaf'
    # Independent tables: each header sits directly above aligned records.
    # Explicit parent IDs link spin/intensity rows to their level/gamma.
    lines = [f'# EGAF_TALYS {FORMAT}', f'# source {source} sha256={sha}',
             '# Units: MeV, mb, s, photons/capture; unknown = -1 (mix = -999)',
             *table('TARGET', ['Z','A','Zres','Ares','status','Nlevel','Ngamma','Nprimary','Nsecondary'],
                    [row(z,a,zr,ar,status,len(levels),len(gammas),nprimary,nsecondary)]),
             '#',
             *table('NORMALIZATION', ['E_thermal','Sn_AME','dSn_AME','Sn_EGAF','dSn_EGAF','xs_cap','dxs_cap','M','dM'],
                    [row(THERMAL,sn,dsn,snegaf,dsnegaf,cap,dcap,mult,dmult)],
                    energy_cols=(0,1,2,3,4), uncertainties={1:2,3:4,5:6,7:8}),
             '#',
             *table('LEVELS', ['index','capture','E','dE','lifetime_flag','half_life','dhalf_life','Nspin'],
                    levrows, energy_cols=(2,3), uncertainties={2:3,5:6}),
             '#',
             *table('SPINS', ['level','spin_id','J','parity','Jtent','Ptent','Jlimit','spin_limits'], spinrows),
             '#',
             *table('GAMMAS', ['id','primary','candidate','i','j','Ei','Ej','Eg','dEg','xs','dxs','Y','dY','alpha','dalpha','mult','Mtent','Massumed','mix','dmix','Nint'],
                    gammarows, energy_cols=(5,6,7,8), uncertainties={7:8,9:10,11:12,13:14,18:19}),
             '#',
             *table('INTENSITIES', ['gamma','int_id','xs_elem','dxs_elem','xs_iso','dxs_iso','Y','dY'],
                    intensityrows, uncertainties={2:3,4:5,6:7}),
             '# END']
    summary = dict(file=filename, target=f'{symbol}{a}', Z=z,A=a,status='REVIEW' if review else 'CANDIDATE',
                   levels=len(levels), spins=nspin, gammas=len(gammas), primary=nprimary, secondary=nsecondary,
                   yields_present=nvalid, thermal_xs_mb=cap, Sn_MeV=sn, primary_yield=primary_sum,
                   photon_multiplicity=gamma_sum, photon_energy_MeV=energy_sum,
                   energy_fraction=energy_sum/reference_sn if reference_sn>0 else -1,
                   warnings=sum(s=='WARN' for s,_,_ in issues), review_flags=sum(s=='REVIEW' for s,_,_ in issues),
                   source=source, sha256=sha)
    return filename, '\n'.join(lines)+'\n', summary, issues


def run_git(*args):
    return subprocess.check_output(['git', *map(str,args)], text=True, stderr=subprocess.DEVNULL).strip()


def atomic_write(path, content):
    with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', newline='\n', dir=path.parent, delete=False) as f:
        tmp = Path(f.name)
        f.write(content)
    try:
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repo', type=Path, default=Path('python_egaf'), help='local clone; cloned if absent')
    p.add_argument('--output', type=Path, default=Path('talys/structure/egaf'))
    p.add_argument('--ref', help='Git branch, tag or commit to check out in a NEW clone only')
    p.add_argument('--no-clone', action='store_true', help='require local input; no network')
    p.add_argument('--tolerance', type=float, default=.02, help='relative excess allowed before REVIEW (default .02)')
    p.add_argument('--strict', action='store_true', help='return nonzero for REVIEW nuclides, after writing reports')
    args = p.parse_args(argv)
    if not 0 <= args.tolerance <= .1:
        p.error('--tolerance must be between 0 and 0.1')
    repo = args.repo.expanduser().resolve()
    if not repo.exists():
        if args.no_clone:
            p.error(f'Input does not exist: {repo}')
        repo.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(['git','clone',URL,str(repo)], check=True)
        if args.ref:
            subprocess.run(['git','-C',str(repo),'checkout','--detach',args.ref],check=True)
    elif args.ref:
        p.error('--ref is only used for a new clone; explicitly check out the desired revision in your existing clone')
    src = repo / SUBDIR if (repo / SUBDIR).is_dir() else repo
    files = sorted(src.glob('j_EGAF_*.json'))
    if not files:
        p.error(f'No j_EGAF_*.json files found in {src}')
    try:
        revision = run_git('-C',repo,'rev-parse','HEAD')
        dirty = bool(run_git('-C',repo,'status','--porcelain'))
    except (subprocess.CalledProcessError, FileNotFoundError):
        revision, dirty = 'unknown', None
    out = args.output.expanduser().resolve()
    # Prevent writing into the source directory by mistake.
    if out == src or src in out.parents:
        p.error('Output must not be inside input JSON directory')
    out.mkdir(parents=True,exist_ok=True)
    summaries, diagnostics, failures = [], [], []
    written = set()
    for f in files:
        try:
            raw = f.read_bytes()
            name, content, summary, issues = convert(json.loads(raw), f.name, hashlib.sha256(raw).hexdigest(), args.tolerance)
            if name in written:
                raise ValueError(f'Duplicate output filename {name}')
            atomic_write(out/name, content)
            written.add(name)
            summaries.append(summary)
            diagnostics.extend(dict(file=name,severity=s,code=c,detail=m) for s,c,m in issues)
        except (ValueError, TypeError, KeyError, OSError) as exc:
            failures.append(dict(file=f.name,error=str(exc)))
            print(f'ERROR {f.name}: {exc}',file=sys.stderr)
    stale = sorted(f.name for f in out.glob('*.egaf') if f.name not in written)
    if stale:
        print('WARNING: stale .egaf files remain; consult manifest and remove manually if appropriate.',file=sys.stderr)
    def csv_write(name, fields, data):
        import io
        buf=io.StringIO(newline='')
        w=csv.DictWriter(buf,fieldnames=fields,lineterminator='\n')
        w.writeheader(); w.writerows(data)
        atomic_write(out/name,buf.getvalue())
    summaries.sort(key=lambda r:(r['Z'],r['A']))
    if summaries:
        csv_write('index.csv',list(summaries[0]),summaries)
    else:
        atomic_write(out/'index.csv','file,target,status\n')
    csv_write('diagnostics.csv',['file','severity','code','detail'],diagnostics)
    counts = dict(Counter(r['status'] for r in summaries))
    manifest=dict(format_version=FORMAT,source_repository=URL,git_revision=revision,git_dirty=dirty,
                  tolerance=args.tolerance,input_files=len(files),output_files=len(summaries),counts=counts,
                  totals={k:sum(r[k] for r in summaries) for k in ('levels','gammas','primary','secondary')},
                  failures=failures,stale_files=stale,files=[r['file'] for r in summaries])
    atomic_write(out/'manifest.json',json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({k:v for k,v in manifest.items() if k!='files'},indent=2))
    print(f'Database: {out}')
    return 1 if failures or stale or (args.strict and counts.get('REVIEW',0)) else 0


if __name__ == '__main__':
    sys.exit(main())
