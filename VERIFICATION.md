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
