#!/usr/bin/env python3
"""Merge native curve_standards output. Metadata only; no curve arithmetic."""
import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT / 'docs/curves/registry.json'
STANDARDS = ROOT / 'docs/curves/standards/registry.json'


def catalog_displays():
    """Refresh names/roster only; preserve every frozen measurement field."""
    import build_ic_leaderboard as display
    doc = json.loads(display.OUT_JSON.read_text())
    records, _ = display.curve_records()
    roster = []
    for row in display.roster(display.Names(), {r['slug'] for r in doc['board']}):
        record = display.curve_record(records, row['slug'])
        roster.append({**row, 'curves_yaml_key': record['curves_yaml_key'],
                       'factor_base_link_status': record['factor_base_link_status']})
    doc['roster'] = roster
    doc['sources']['registry']['sha256'] = hashlib.sha256(REGISTRY.read_bytes()).hexdigest()
    return {display.OUT_JSON: json.dumps(doc, indent=1, ensure_ascii=False) + '\n',
            display.OUT_MD: display.markdown(doc),
            display.OUT_HTML: display.page(doc, standalone=True)}


def merge(catalog, imported):
    by_model = {row['model_json']: row for row in catalog['curves']}
    for new in imported['curves']:
        raw = new['model_json']
        digest = hashlib.sha256(raw.encode()).hexdigest()
        if not new['slug'].endswith(digest[:8]) or not new['icv1'].endswith(digest[:12]):
            raise ValueError('native model identity digest mismatch')
        if raw not in by_model:
            catalog['curves'].append(new)
            by_model[raw] = new
            continue
        old = by_model[raw]
        if old['slug'] != new['slug'] or old['order'] != new['order']:
            raise ValueError('conflicting model identity/order')
        for key in ('aliases', 'standard_names', 'standards_provenance', 'sources'):
            for value in new.get(key, []):
                if value not in old.setdefault(key, []):
                    old[key].append(value)
        reps = old.setdefault('representations', [])
        known = {r['curve_uid']: r for r in reps}
        for rep in new['representations']:
            if rep['curve_uid'] not in known:
                reps.append(rep)
                known[rep['curve_uid']] = rep
        if reps:
            old.pop('ec1_unresolved', None)
    # Ambiguous friendly labels do not establish a model identity.
    models = {}
    for row in catalog['curves']:
        for alias in row['aliases']:
            models.setdefault(alias.lower(), set()).add(row['slug'])
    for row in catalog['curves']:
        row['aliases'] = sorted([a for a in row['aliases'] if len(models[a.lower()]) == 1], key=str.lower)
    # Each imported row already records the standards registry in `sources`.
    # Keep root metadata byte-stable when the join itself is a no-op: cover,
    # trait and transfer certificates bind the complete registry digest.
    return catalog


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--check', action='store_true')
    ap.add_argument(
        '--registry-only',
        action='store_true',
        help='with --check, verify only the standards-to-curve registry join',
    )
    args = ap.parse_args()
    if args.registry_only and not args.check:
        ap.error('--registry-only requires --check')
    before = REGISTRY.read_text()
    result = merge(json.loads(before), json.loads(STANDARDS.read_text()))
    text = json.dumps(result, indent=1, ensure_ascii=False) + '\n'
    # The alias map and the byte-offset registry index are pure functions of
    # the registry; keep them in step with it (scripts/check_curve_names.py
    # fails on a stale index). No identity arithmetic is invoked.
    import curve_id
    if args.check:
        if text != before:
            raise SystemExit('standard catalog join is stale')
        if (not curve_id.REGISTRY_INDEX.exists()
                or curve_id.REGISTRY_INDEX.read_text() != curve_id.registry_index_text(text)):
            raise SystemExit('registry index is stale: run scripts/update_curve_standards.py')
    else:
        REGISTRY.write_text(text)
        curve_id.ALIAS_MAP.write_text(curve_id.alias_map_text(result))
        curve_id.REGISTRY_INDEX.write_text(curve_id.registry_index_text(text))
    if args.registry_only:
        print(f"standard catalog join: {len(result['curves'])} models (registry only)")
        return
    for path, rendered in catalog_displays().items():
        if args.check:
            if path.read_text() != rendered:
                raise SystemExit(f'stale catalog display: {path.relative_to(ROOT)}')
        else:
            path.write_text(rendered)
    print(f"standard catalog join: {len(result['curves'])} models")


if __name__ == '__main__':
    main()
