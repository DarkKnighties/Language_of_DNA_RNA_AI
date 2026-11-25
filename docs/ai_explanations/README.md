# AI-generated explanations vs verified results

1. `prompt.md` - identical prompt for every tool (fresh chat, no files, no web search).
2. `answers/<tool>.md` - each tool's full answer, verbatim.
3. `claims_log.csv` - one row per distinct claim:
   - claim_type: mechanism / number / causal / test-proposal / general
   - how_tested: existing result (name the file) / new check (name the script) / literature only
   - verdict: supported / contradicted / partly / untested / untestable with these data
   - evidence: the number or file that decides it
4. Summarise per tool: claims made, supported, contradicted, untestable; and which observations
   every tool got right or wrong. Agreement between tools is not evidence; only the results are.
