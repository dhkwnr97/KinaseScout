"""Render a portable report with no scripts, trackers or external assets."""

from html import escape


def render(run: dict, rows: list[dict]) -> str:
    scores = {(r["policy"], r["assay_id"]): r["score"] for r in rows}
    policy = run["default_policy"]
    picks = run["selected"][policy]
    details = ""
    for i, key in enumerate(picks, 1):
        score = scores[policy, key]
        details += f'<tr><td>{i}</td><th scope="row">{escape(key)}</th><td><meter min="0" max="1" value="{score}"></meter> {score:.4f}</td></tr>'
    if not picks:
        details = '<tr><td colspan="3">No assays selected. See the decision status above.</td></tr>'
    context = ""
    plan = run["assay_plan"]
    support = plan["training_hits"]
    if support:
        items = []
        for key in picks:
            others = [escape(k) for k, v in run["selected"].items() if k != policy and key in v]
            items.append(
                f"<tr><th>{escape(key)}</th><td>{support[key]} / {run['training_count']}</td>"
                f"<td>{', '.join(others) or 'None'}</td></tr>"
            )
        context = (
            "<article><h2>Plan for one additional hit</h2>"
            f"<p>Run at most {len(picks)} assays in the order above. If testing sequentially, "
            "stop after the first valid result with at least 90% inhibition at 1 µM. "
            "Resolve invalid results before continuing. For a complete profile, run the full batch. "
            "Simultaneous testing offers no early stopping savings.</p>"
            f"<p>Effective chemical neighbors: {plan['effective_neighbors']:.2f} of up to five. "
            "This measures concentration of similarity weights. It does not estimate success.</p></article>"
            "<article><h2>Evidence behind each selection</h2>"
            "<table><thead><tr><th>Assay</th><th>Training hits</th>"
            "<th>Also selected by</th></tr></thead><tbody>"
            + "".join(items)
            + "</tbody></table><p>Counts use the eligible reference compounds at the hit cutoff. "
            "Sparse evidence warrants caution. Policies share data, so agreement does not "
            "provide independent confirmation.</p></article>"
        )
    comparison = ""
    for name, keys in run["selected"].items():
        common = len(set(keys) & set(picks))
        labels = ", ".join(escape(key) for key in keys) or "None"
        comparison += f"<tr><th>{name}</th><td>{labels}</td><td>{common}</td></tr>"
    evidence = "".join(
        f"<li>{escape(r['assay_id'])} · {r['inhibition_pct']:g}% · {escape(r['source_id'])}</li>"
        for r in run["evidence"].values()
    )
    exclusions = ", ".join(f"{escape(k)} ({v})" for k, v in sorted(run["excluded"].items()))
    warnings = ", ".join(run["warnings"]) or "None"
    warning = "Synthetic example" if run["reference"] == "toy-v1" else "Exploratory research"
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">
<title>KinaseScout | {escape(run["compound_id"])}</title>
<style>
body{{background:#f5f8f8;color:#122e37;font:16px/1.55 system-ui;margin:0}}
main{{max-width:850px;margin:auto;padding:4vw}}article{{padding:4%;background:white;border:1px solid #d5e3e3;border-radius:12px;margin:20px 0}}
h1,h2,p{{margin:.45em 0}}h1{{font-size:clamp(1.7rem,4vw,2.7rem);line-height:1.15}}
small{{font-weight:700;color:#00645e;letter-spacing:.06em}}table{{width:100%;text-align:left;border-collapse:collapse}}
th,td{{padding:10px 5px;border-bottom:1px solid #d5e3e3}}meter{{accent-color:#02786d;width:55%}}footer,li,p{{overflow-wrap:anywhere}}
@media print{{article{{break-inside:avoid}}}}
</style></head><body><main>
<small>KINASESCOUT &nbsp; / &nbsp; {warning}</small>
<h1>Follow-up assays for {escape(run["compound_id"])}</h1>
<p>Enzyme activity at 1 µM · Inhibition threshold ≥90% · {run["reference"]}</p>
<article><small>DECISION · {run["status"]}</small>
<h2>{policy} selected {len(picks)} of {run["budget"]} requested assays</h2>
<p>{run["observed_count"]} observed · {run["candidate_count"]} candidates · {run["training_count"]} training compounds · Maximum Tanimoto {run["max_similarity"]:.3f}</p>
<table><thead><tr><th>Rank</th><th>Assay</th><th>Ranking score</th></tr></thead><tbody>{details}</tbody></table>
<p>The blend gives equal weight to {"squared inhibition" if policy == "square_blend" else "binary hits"} from up to five neighbors and smoothed co-activity with known positives. With no positive, the latter uses training prevalence.</p>
<p>Requested {escape(run["requested_policy"])} · Effective {escape(run["effective_policy"])} · Fallback {escape(run["fallback_reason"] or "none")}</p><p>Scores order tests. Success probabilities and downstream biological effects remain unknown.</p></article>
{context}<article><h2>How the alternatives compare</h2>
<table><thead><tr><th>Policy</th><th>In selection order</th><th>Shared with {policy}</th></tr></thead><tbody>{comparison}</tbody></table>
<p>Coverage rewards newly captured reference profiles and uses both negative and positive observations.</p></article>
<article><h2>Evidence and limits</h2><p>{escape(run["representation"])} · Training excludes query-linked groups at similarity ≥0.60.</p>
<ul>{evidence or "<li>No measurements supplied</li>"}</ul>
<p>Exclusions · {exclusions or "None"}</p><p>Warnings · {escape(warnings)}</p>
<p>Single-concentration activity cannot establish selectivity, toxicity or clinical benefit. Confirm assay identity and conditions before use.</p></article>
<footer>Run {run["run_id"]} · KinaseScout {run["versions"]["kinasescout"]}</footer></main></body></html>"""
