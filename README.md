# MMLU-Pro Audit (2026) — Candidate v1.1.0

Stratified probability audit and non-destructive evaluation overlay for `TIGER-Lab/MMLU-Pro` (`N = 12,032`, `n = 200`), part of the [Open Empirical Errata Ledger](https://simoneresearch.com/errata/mmlu-pro/).

## Key Findings
- **Confirmed defects (raw):** `63 / 200` audited items
- **Weighted defect rate:** `22.38%` (95% CI `16.31%` to `29.46%`; `19.56%` answer-key invalidating)
- **Drop-in overlay (`overlay_mmlu_pro.jsonl`):** `51 exclude`, `8 rekey`
- **Benign exclusions:** `122 VALID` and `15 BORDERLINE_MINOR` items explicitly excluded (see `BENIGN_EXCLUSIONS.md`)

## Scope & Limits
Population defect rate is a design-weighted estimate from `n = 200` stratified items, not a full 12,032-item census. Author-reviewed; no upstream benchmark maintainer endorsement is claimed. Every row is open to public dispute via `DISPUTED.md`.

**Panel-size note:** Across the full 12,032-item corpus, the 580 zero-match corpus items comprise 577 at `0/6` and 3 at `0/5` among 24/12,032 corpus items with 5 panel records; all 200 sampled items have 6 panel records, so the `16/18` sample count is unchanged.

## Verify Locally
```bash
git clone https://github.com/thisisntjon/ssr-verify
PYTHONPATH=ssr-verify/src python -m ssr_verify check .
sha256sum -c SHA256SUMS.txt
```

## License & Citation
Licensed under **CC-BY-4.0**. See `CITATION.cff`, `AI_COLOPHON.md`, and [simoneresearch.com/errata/mmlu-pro/](https://simoneresearch.com/errata/mmlu-pro/).

## Published command source

See [VERIFICATION.md](VERIFICATION.md) for the zero-dependency record inspector and its scientific coverage limits. All public release actions remain pending.
