# Local verification scope

This v1.1.0 candidate adds the command already named by all 63 published rows.
Run `python -m mmlu_pro_audit.verify_item --qid 2953 --json` from the release root.
Python 3.11+ is the only dependency. Missing/duplicate records return exit 2.
The command checks the presence and identity of a published record and reports its
exact row-file hash. It does not re-derive a correction or check a cited source.

The native inspector was also a record reader, not a mathematical verifier. This
public adapter replaces its private 200-record input and pandas/raw-corpus fallback
with the already published 63-record file. It does not export the raw corpus,
private audit batches, model logs, or previously unpublished question text.

Original native inspector SHA256: `a10b902d00375d11480477670d9a3245d691743d485e5821e598ff4c1a11640a`.
Public data base commit: `cfdfbcd6925b8cb5b8ac05a8ac54f735616c1954`. Data rows and overlay remain byte-identical.
Scientific replay of the 27 Python/SymPy-labelled claims remains NOT_VERIFIED;
the other 36 claims also require their source/text adjudication evidence.
The existing claim labels are inherited author records, not new validation.

Code uses LICENSE-CODE.txt (MIT). Existing records retain LICENSE (CC-BY-4.0).
No upstream endorsement, public release, or external adoption is implied.

## v1.2.0 Local Verification Extension

This v1.2.0 local candidate adds three zero-dependency usability and verification upgrades while keeping `errata_rows.jsonl`, `overlay_mmlu_pro.jsonl`, `summary.json`, and `mmlu_pro_audit/verify_item.py` byte-identical to `v1.1.0` (`23d35789`):

1. **Independent computational formula verification (`25/63` rows):**
   Run `python -m mmlu_pro_audit.verify_computational --json` (Python 3.11+ stdlib only, zero third-party packages). It independently re-derives the mathematical, physical, biochemical, thermodynamic EOS, economic, and SI dimensional claims for `25` of the `27` Python/SymPy-labelled errata rows without redistributing any MMLU-Pro question stems or options.
   - The `2` remaining Python-labelled rows (`11478` wire-rope handbook tables/fatigue curve; `11909` truncated stem pressure unit + steam tables) plus the `36` literature/text rows (`38/63` total) are explicitly reported as `REQUIRES_DOMAIN_SOURCE_OR_CORPUS_INSPECTION`.
   - Full upstream corpus replay against `TIGER-Lab/MMLU-Pro` (`test.parquet`) remains `NOT_VERIFIED` offline because the upstream benchmark dataset is not redistributed here. See `COVERAGE.json` for exact per-tier `qid` lists.
2. **Drop-in overlay application (`63/63` rules):**
   Run `python -m mmlu_pro_audit.apply_overlay --self-test --json` to verify 1-to-1 parity between `overlay_mmlu_pro.jsonl` (`8 rekey`, `51 exclude`, `4 flag_only`) and `errata_rows.jsonl`, or apply the overlay directly to a local MMLU-Pro JSONL stream with `--input <in.jsonl> --output <out.jsonl>`.
3. **Cross-platform Windows/Linux LF checkout hygiene:**
   Adds `.gitattributes` (`* text=auto eol=lf`) so default Windows `git clone` (`core.autocrlf=true`) and Linux checkouts produce byte-identical files passing `SHA256SUMS.txt` and `ssr-verify check --strict-canary` with `0` issues.
