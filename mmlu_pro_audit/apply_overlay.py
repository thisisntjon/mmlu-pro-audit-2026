"""Drop-in stdlib utility to apply overlay_mmlu_pro.jsonl to MMLU-Pro record streams.

Supports rekey (8), exclude (51), and flag_only (4) actions across the 63
published errata records without requiring third-party libraries or redistributing
upstream TIGER-Lab/MMLU-Pro corpus text.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any, Iterable


def load_overlay(overlay_path: Path) -> dict[str, dict[str, Any]]:
    rules: dict[str, dict[str, Any]] = {}
    for line in overlay_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        item_id = str(row["item_id"])
        if item_id in rules:
            raise ValueError(f"Duplicate overlay rule for item_id={item_id}")
        rules[item_id] = row
    return rules


def apply_overlay_to_records(
    records: Iterable[dict[str, Any]],
    rules: dict[str, dict[str, Any]],
    *,
    id_field: str = "question_id",
    answer_field: str = "answer",
    keep_excluded: bool = False,
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    out: list[dict[str, Any]] = []
    stats = {"total_in": 0, "rekeyed": 0, "excluded": 0, "flagged": 0, "unchanged": 0, "total_out": 0}
    for rec in records:
        stats["total_in"] += 1
        item = dict(rec)
        item_id = str(item.get(id_field, item.get("item_id", item.get("id", ""))))
        rule = rules.get(item_id)
        if rule is None:
            stats["unchanged"] += 1
            out.append(item)
            continue
        action = rule["action"]
        if action == "exclude":
            stats["excluded"] += 1
            if keep_excluded:
                item["_ssr_overlay"] = {
                    "erratum_id": rule["erratum_id"],
                    "action": "exclude",
                    "category": rule["category"],
                    "severity": rule["severity"],
                }
                out.append(item)
        elif action == "rekey":
            stats["rekeyed"] += 1
            item["_ssr_original_answer"] = item.get(answer_field)
            item[answer_field] = rule["corrected_answer"]
            item["_ssr_overlay"] = {
                "erratum_id": rule["erratum_id"],
                "action": "rekey",
                "original_gold": rule["original_gold"],
                "corrected_answer": rule["corrected_answer"],
            }
            out.append(item)
        elif action == "flag_only":
            stats["flagged"] += 1
            item["_ssr_overlay"] = {
                "erratum_id": rule["erratum_id"],
                "action": "flag_only",
                "category": rule["category"],
                "severity": rule["severity"],
            }
            out.append(item)
        else:
            raise ValueError(f"Unknown overlay action {action!r} for item_id={item_id}")
    stats["total_out"] = len(out)
    return out, stats


def run_self_test(overlay_path: Path, rows_path: Path) -> tuple[int, dict[str, Any]]:
    overlay_bytes = overlay_path.read_bytes()
    rows_bytes = rows_path.read_bytes()
    rules = load_overlay(overlay_path)
    errata_rows = [json.loads(l) for l in rows_bytes.decode("utf-8").splitlines() if l.strip()]
    errata_by_id = {str(r["target_id"]): r for r in errata_rows}

    if set(rules.keys()) != set(errata_by_id.keys()):
        return 1, {"passed": False, "error": "Overlay item_id set does not match errata_rows.jsonl target_id set"}

    action_counts = {"rekey": 0, "exclude": 0, "flag_only": 0}
    for item_id, rule in rules.items():
        row = errata_by_id[item_id]
        if rule["action"] != row["action"] or rule["erratum_id"] != row["erratum_id"]:
            return 1, {"passed": False, "error": f"Parity mismatch on item_id={item_id}"}
        action_counts[rule["action"]] += 1

    # Synthetic evaluation stream: all 63 overlay items + 2 clean control items
    synthetic = [
        {"question_id": item_id, "answer": rule["original_gold"]}
        for item_id, rule in rules.items()
    ] + [
        {"question_id": "clean_ctrl_1", "answer": "A"},
        {"question_id": "clean_ctrl_2", "answer": "B"},
    ]
    patched, stats = apply_overlay_to_records(synthetic, rules)
    rekey_ok = all(
        rec["answer"] == rules[rec["question_id"]]["corrected_answer"]
        for rec in patched
        if rec.get("_ssr_overlay", {}).get("action") == "rekey"
    )
    expected_out = action_counts["rekey"] + action_counts["flag_only"] + 2
    passed = (
        len(rules) == 63
        and action_counts == {"rekey": 8, "exclude": 51, "flag_only": 4}
        and stats["rekeyed"] == 8
        and stats["excluded"] == 51
        and stats["flagged"] == 4
        and stats["unchanged"] == 2
        and stats["total_out"] == expected_out
        and rekey_ok
    )
    return (0 if passed else 1), {
        "passed": passed,
        "overlay_sha256": hashlib.sha256(overlay_bytes).hexdigest(),
        "rows_sha256": hashlib.sha256(rows_bytes).hexdigest(),
        "action_counts": action_counts,
        "synthetic_stream_stats": stats,
    }


def main() -> int:
    root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--overlay", type=Path, default=root / "overlay_mmlu_pro.jsonl")
    parser.add_argument("--rows", type=Path, default=root / "errata_rows.jsonl")
    parser.add_argument("--input", type=Path, default=None, help="Input JSONL records to patch")
    parser.add_argument("--output", type=Path, default=None, help="Output patched JSONL path")
    parser.add_argument("--id-field", default="question_id")
    parser.add_argument("--answer-field", default="answer")
    parser.add_argument("--keep-excluded", action="store_true")
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()

    if args.self_test:
        code, payload = run_self_test(args.overlay, args.rows)
        if args.json:
            print(json.dumps(payload, ensure_ascii=False, sort_keys=True))
        else:
            print(f"MMLU-Pro overlay self-test: {'PASS' if payload.get('passed') else 'FAIL'} ({payload.get('action_counts')})")
        return code

    if args.input is None or args.output is None:
        parser.exit(2, "Provide --self-test or both --input and --output.\n")

    rules = load_overlay(args.overlay)
    in_records = [json.loads(l) for l in args.input.read_text(encoding="utf-8").splitlines() if l.strip()]
    patched, stats = apply_overlay_to_records(
        in_records,
        rules,
        id_field=args.id_field,
        answer_field=args.answer_field,
        keep_excluded=args.keep_excluded,
    )
    args.output.write_text(
        "\n".join(json.dumps(r, ensure_ascii=False) for r in patched) + ("\n" if patched else ""),
        encoding="utf-8",
    )
    if args.json:
        print(json.dumps({"passed": True, "stats": stats}, ensure_ascii=False, sort_keys=True))
    else:
        print(f"Patched {stats['total_in']} -> {stats['total_out']} records ({stats})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
