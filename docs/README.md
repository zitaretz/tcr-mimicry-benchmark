# Project docs

Start here if you are reading the project rather than rebuilding every
intermediate table.

| Doc | Purpose |
| --- | --- |
| [`current_results.md`](current_results.md) | What the LS, MMRd CRC, vaccine and ICB analyses do and do not show |
| [`ls_structure_result.md`](ls_structure_result.md) | The current RNF43-3/YFV, RNF43-3/CMV and TGFBR2-4/EBV Boltz structure triage |
| [`modeling_strategy.md`](modeling_strategy.md) | Where the project already uses sequence/null/structure models and where supervised model-building would enter |
| [`project_notes.md`](project_notes.md) | Original MVP and guardrails |

The generated Markdown reports in `results/reports/` are intentionally ignored:
they can be rebuilt from local data caches, but the curated summaries above are
kept in git so GitHub readers can see the result without rerunning the whole
pipeline.
