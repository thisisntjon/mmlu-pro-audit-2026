"""Inspect an existing published erratum. This does not reproduce its adjudication.

Retains the native verify_item --qid command interface. The public adapter reads
only this release's public errata rows, without pandas or the private audit log.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--qid', required=True)
    parser.add_argument('--json', action='store_true')
    parser.add_argument('--rows', type=Path, default=Path(__file__).resolve().parent.parent / 'errata_rows.jsonl')
    args = parser.parse_args()
    try:
        raw = args.rows.read_bytes()
        rows = [json.loads(line) for line in raw.decode('utf-8').splitlines() if line.strip()]
        matches = [row for row in rows if str(row.get('target_id')) == args.qid]
        if len(matches) != 1:
            parser.exit(2, f'Expected one published record for qid {args.qid}; found {len(matches)}. No raw-corpus fallback.\n')
    except (OSError, UnicodeError, ValueError) as exc:
        parser.exit(2, f'Cannot inspect release records: {exc}\n')
    result = {'scope': 'published_record_inspection', 'scientific_reproduction': 'NOT_VERIFIED',
              'rows_sha256': hashlib.sha256(raw).hexdigest(), 'record': matches[0]}
    if args.json:
        print(json.dumps(result, ensure_ascii=False, sort_keys=True))
    else:
        print(f'qid={args.qid}: published record found; scientific reproduction NOT_VERIFIED')
        print(json.dumps(matches[0], ensure_ascii=False, indent=2))
    return 0

if __name__ == '__main__':
    raise SystemExit(main())
