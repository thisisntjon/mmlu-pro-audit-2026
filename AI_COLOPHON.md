# AI Engineering Colophon (MMLU-Pro Audit 2026)

- **Deterministic & Symbolic Verification:** Stratification, Horvitz-Thompson/Korn-Graubard CIs, full-corpus whitespace/LaTeX census (`N=12,032`), and SymPy/Python numeric checks ran deterministically.
- **AI Assistance:** 6-model blind panel (577 zero-match corpus items at 0/6 and 3 at 0/5 among 24/12,032 corpus items with 5 panel records; all 200 sampled items have 6 panel records) surfaced contested items; Stage 1-3 adjudication used adversarial defense prompts verified against primary textbooks/statutes and Python calculations.
- **Human Sign-Off:** Jonathan Simone audited edge cases and locked all `CONFIRMED_DEFECT` vs. `BORDERLINE_MINOR` boundaries.
