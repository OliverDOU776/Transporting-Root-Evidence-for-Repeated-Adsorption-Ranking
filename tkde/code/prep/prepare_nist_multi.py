"""NIST ISODB pools for more gas pairs, same curation rules as c13/data/preparation_source/prepare_nist.py (protocol_v1):
single-gas, 273-373 K, category '' or 'exp', pressure in bar, convertible loading unit, >= 6 unique positive points,
nondecreasing pressure, one representative curve per (DOI, material, T, gas) (most points, then id), pairs formed within the
same DOI, material and T. Gas pairs are oriented (a, b) with a the first gas of PAIRS. Reads data/raw/isodb_frozen (read-only).
Output: data/processed_nist_multi/nist_multi.json + nist_multi_inventory.json."""
from pathlib import Path
import collections, hashlib, json, math, sys
ROOT = Path(__file__).resolve().parents[2]
GASES = {'carbon dioxide': ('CO2', 44.0095), 'nitrogen': ('N2', 28.0134), 'methane': ('CH4', 16.04246), 'hydrogen': ('H2', 2.01588),
         'ethane': ('C2H6', 30.069), 'ethene': ('C2H4', 28.054), 'ethylene': ('C2H4', 28.054), 'propane': ('C3H8', 44.097),
         'n-propane': ('C3H8', 44.097), 'propene': ('C3H6', 42.081), 'propylene': ('C3H6', 42.081), 'krypton': ('Kr', 83.798),
         'xenon': ('Xe', 131.293), 'argon': ('Ar', 39.948), 'oxygen': ('O2', 31.998), 'acetylene': ('C2H2', 26.038),
         'ethyne': ('C2H2', 26.038), 'carbon monoxide': ('CO', 28.010)}
PAIRS = [('CO2', 'N2'), ('CO2', 'CH4'), ('CO2', 'H2'), ('CH4', 'N2'), ('CH4', 'H2'), ('C2H6', 'C2H4'), ('C2H4', 'C2H6'), ('C3H6', 'C3H8'),
         ('Xe', 'Kr'), ('Kr', 'Ar'), ('N2', 'O2'), ('C2H2', 'C2H4'), ('C2H2', 'CO2'), ('C2H6', 'CH4'), ('C3H8', 'CH4'), ('CO2', 'CO'), ('CO', 'N2')]


def conversion(unit, mw):
    return {'mmol/g': 1., 'mol/g': 1000., 'mmol/kg': .001, 'mg/g': 1 / mw, 'g/g': 1000 / mw, 'wt%': 10 / mw, 'cm3(STP)/g': 1 / 22.414, 'ml(STP)/g': 1 / 22.414}.get(unit)


def main():
    lib = ROOT / 'data/raw/isodb_frozen/Library'; reasons = collections.Counter(); records = []
    allfiles = sorted(lib.rglob('*.json'))
    for f in allfiles:
        j = json.loads(f.read_text())
        if 'isotherm_data' not in j: reasons['not_curve'] += 1; continue
        if len(j.get('adsorbates', [])) != 1: reasons['not_single_gas'] += 1; continue
        key = j['adsorbates'][0].get('name', '').lower()
        if key not in GASES: reasons['other_gas'] += 1; continue
        gas, mw = GASES[key]
        try: t = float(j.get('temperature'))
        except (ValueError, TypeError): reasons['invalid_T'] += 1; continue
        if not 273 <= t <= 373: reasons['T_outside'] += 1; continue
        cat = j.get('category', '')
        if cat not in ['', 'exp']: reasons['not_exp_or_unspecified'] += 1; continue
        fac = conversion(j.get('adsorptionUnits'), mw)
        if j.get('pressureUnits') != 'bar' or fac is None: reasons['unit_ineligible'] += 1; continue
        mat = j.get('adsorbent', {}).get('hashkey'); doi = j.get('DOI', '').strip().lower()
        if not mat or not doi: reasons['missing_identity'] += 1; continue
        p = []; q = []; invalid = False
        for d in j['isotherm_data']:
            try:
                sp = d['species_data']
                if len(sp) != 1: invalid = True; break
                v = float(d['pressure']); w = float(sp[0]['adsorption']) * fac
                if not math.isfinite(v) or not math.isfinite(w) or v < 0 or w < 0: invalid = True; break
                if v == 0:
                    if w != 0: invalid = True; break
                    continue
                if w <= 0: invalid = True; break
                p.append(v); q.append(w)
            except (KeyError, ValueError, TypeError): invalid = True; break
        if invalid: reasons['invalid_points'] += 1; continue
        if len(p) < 6: reasons['too_few_points'] += 1; continue
        if any(p[i] > p[i + 1] for i in range(len(p) - 1)): reasons['pressure_reversal'] += 1; continue
        merged = {}; amb = False
        for v, w in zip(p, q):
            if v in merged and not math.isclose(merged[v], w, rel_tol=1e-12, abs_tol=1e-14): amb = True; break
            merged[v] = w
        if amb: reasons['duplicate_pressure_disagreement'] += 1; continue
        if len(merged) < 6: reasons['too_few_unique'] += 1; continue
        p = sorted(merged); q = [merged[v] for v in p]
        records.append({'id': j.get('filename', f.stem), 'doi': doi, 'material': mat, 'material_name': j['adsorbent'].get('name', ''), 'temperature': t,
                        'gas': gas, 'category': cat or 'unspecified', 'source_path': str(f.relative_to(ROOT)), 'source_sha256': hashlib.sha256(f.read_bytes()).hexdigest(),
                        'source_units': j.get('adsorptionUnits'), 'p': p, 'q': q})
    groups = {}
    for r in records:
        key = (r['doi'], r['material'], r['temperature'], r['gas'])
        if key not in groups or (-len(r['p']), r['id']) < (-len(groups[key]['p']), groups[key]['id']): groups[key] = r
    chosen = sorted(groups.values(), key=lambda x: x['id']); idx = {r['id']: i for i, r in enumerate(chosen)}
    pairs = []
    for (doi, mat, t, gas), c in sorted(groups.items()):
        for a, b in PAIRS:
            if gas != a: continue
            r = groups.get((doi, mat, t, b))
            if r:
                pairs.append({'id': c['id'] + '__' + r['id'], 'i': idx[c['id']], 'j': idx[r['id']], 'family': a + '/' + b, 'temperature': t, 'doi': doi,
                              'material': mat, 'both_exp': c['category'] == 'exp' and r['category'] == 'exp'})
    dest = ROOT / 'data/processed_nist_multi'; dest.mkdir(exist_ok=True)
    payload = {'dataset': 'NIST ISODB (frozen snapshot data/raw/isodb_frozen)', 'curves': chosen, 'pairs': pairs, 'units': {'pressure': 'bar', 'loading': 'mmol/g'}}
    out = dest / 'nist_multi.json'; out.write_text(json.dumps(payload, separators=(',', ':')))
    pool = collections.Counter((r['family'], r['temperature']) for r in pairs)
    summary = {'input_json': len(allfiles), 'retained_records': len(records), 'representative_curves': len(chosen), 'pair_count': len(pairs),
               'pools_ge_30': {f'{k[0]} {k[1]}': v for k, v in sorted(pool.items(), key=lambda x: -x[1]) if v >= 30}, 'exclusions': dict(reasons),
               'output_sha256': hashlib.sha256(out.read_bytes()).hexdigest()}
    (dest / 'nist_multi_inventory.json').write_text(json.dumps(summary, indent=2)); print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
