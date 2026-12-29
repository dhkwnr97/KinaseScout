"""Render a portable report with no scripts, trackers or external assets."""

from html import escape


def _breakdown(plan, policy):
    """Display arithmetic, signed observation terms and differences from the default."""
    if not plan["breakdown"]:
        return ""
    base = plan["baseline_policy"]

    def labels(values):
        return ", ".join(map(escape, values)) or "None"

    notes = ""
    columns = ["Chemical", "Co-hit"]
    if policy == "twin":
        columns.append("Profile")
        notes = (
            f"<p>Profile weight totals {plan['profile_mass']:.3g} before adding one "
            "prevalence pseudo-observation. Low weight gives more influence to prevalence.</p>"
        )
    if policy == "anchor_stack":
        columns += ["Anchor", "Shift"]
        slopes = plan["slopes"]
        notes = (
            f"<p>Fitted weights are {slopes['baseline']:.3f} for the transformed baseline and "
            f"{slopes['evidence']:.3f} for the standardized shift. Expand an assay to see "
            "each observation’s signed contribution to the shift.</p>"
        )
    rows = []
    for key in plan["ordered_assays"]:
        item = plan["breakdown"][key]
        values = [item["chemical"], item["cohit"]]
        if policy == "twin":
            values.append(item["profile"])
        if policy == "anchor_stack":
            values.extend([item["anchor_term"], sum(item["observation_terms"].values())])
        label = escape(key)
        if "observation_terms" in item:
            items = sorted(item["observation_terms"].items(), key=lambda p: -abs(p[1]))
            terms = "".join(f"<li>{escape(name)} {value:+.4f}</li>" for name, value in items)
            label = f"<details><summary>{label}</summary><ul>{terms}</ul></details>"
        cells = "".join(f"<td>{v:.4f}</td>" for v in values)
        rows.append(f"<tr><th>{label}</th><td>{item['baseline_rank']}</td>{cells}</tr>")
    if policy != base:
        notes += (
            f"<p>Compared with {base}, the plan adds <b>{labels(plan['added'])}</b> "
            f"and drops <b>{labels(plan['removed'])}</b>.</p>"
        )
    headers = "".join(f"<th>{name}</th>" for name in columns)
    return (
        "<article><h2>Score breakdown</h2>" + notes + '<div class="wide"><table>'
        f"<thead><tr><th>Assay</th><th>{base} rank</th>{headers}</tr></thead>"
        "<tbody>" + "".join(rows) + "</tbody></table></div>"
        "<p>Co-hit is smoothed co-activity with disclosed positives. Without positives it "
        "equals reference prevalence. Rank changes reflect model associations, "
        "which cannot establish a biological mechanism.</p></article>"
    )


def _science(plan):
    conditions = plan.get("assay_context", {})
    if not conditions:
        return ""
    rows = []
    for assay, item in conditions.items():
        values = ", ".join(
            f"{escape(n['reference_id'])} ({n['similarity']:.3f}) {n['inhibition_pct'][assay]:.4g}%"
            for n in plan["neighbors"]
        )
        rows.append(
            f"<tr><th>{escape(assay)}<br>{escape(item['gene'])} · {escape(item['uniprot'])}</th>"
            f"<td>{item['atp_uM']:g} µM / {item['enzyme_nM']:g} nM / {item['hours']:g} h"
            f"<br>{escape(item['chembl'])} · row {item['condition_row']} ({item['link']})</td>"
            f"<td>{values}</td></tr>"
        )
    return (
        "<article><h2>PKIS1 assay context</h2><p>Nanosyn, workbook 3 of 10.1038/nbt.3374. "
        "Reported conditions describe the reference screen. Confirm the current reagent and substrate.</p>"
        "<div class='wide'><table><thead><tr><th>Assay and protein</th><th>ATP / enzyme / time</th>"
        "<th>Reference ID (similarity) and inhibition at 1 µM</th></tr></thead><tbody>"
        + "".join(rows)
        + "</tbody></table></div><p>Neighbor percentages are rounded for display. "
        "These observations cannot determine Ki, IC50 or cellular efficacy.</p></article>"
    )


def render(run: dict, rows: list[dict]) -> str:
    scores = {(r["policy"], r["assay_id"]): r["score"] for r in rows}
    policy = run["default_policy"]
    picks = run["selected"][policy]
    details = ""
    for i, key in enumerate(picks, 1):
        score = scores[policy, key]
        meter = (
            "" if policy == "anchor_stack" else f'<meter min="0" max="1" value="{score}"></meter> '
        )
        details += (
            f'<tr><td>{i}</td><th scope="row">{escape(key)}</th><td>{meter}{score:.4f}</td></tr>'
        )
    if not picks:
        details = '<tr><td colspan="3">No assays selected. See the decision status above.</td></tr>'
    context = ""
    plan = run["assay_plan"]
    audit = "".join(
        f"<li>{escape(key)} · {escape(item['uniprot'])} · Grade {item['grade']}"
        + (f" · PDB {escape(item['pdb'])} chain {escape(item['chain'])}" if item["pdb"] else "")
        + ("<br>" + escape(item["summary"]) if "summary" in item else "")
        + "</li>"
        for key, item in plan["construct_evidence"].items()
    )
    description = {
        "anchor_stack": "Experimental stack. Add the weighted profile shift to the transformed square_blend score. Scores may be negative. Compare methods by rank because their score scales differ.",
        "twin": "Experimental profile comparison. Average chemical evidence (squared inhibition) with the smoothed hit rate among compounds with similar measurements.",
        "square_blend": "Average squared inhibition from up to five chemical neighbors with the co-hit term.",
        "blend": "Average the hit rate from up to five chemical neighbors with the co-hit term.",
        "pocket_onehot": "Average the adjusted chemical score with the co-hit term.",
    }[policy]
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
.wide{{overflow-x:auto}}summary{{cursor:pointer;color:#00645e}}td{{font-variant-numeric:tabular-nums}}
</style></head><body><main>
<small>KINASESCOUT &nbsp; / &nbsp; {warning}</small>
<h1>Follow-up assays for {escape(run["compound_id"])}</h1>
<p>Enzyme activity at 1 µM · Inhibition threshold ≥90% · {run["reference"]}</p>
<article><small>DECISION · {run["status"]}</small>
<h2>{policy} selected {len(picks)} of {run["budget"]} requested assays</h2>
<p>Supported budget: 1–192. The Hit@5 benchmark uses five follow-up assays only.</p>
<p>{run["observed_count"]} observed · {run["candidate_count"]} candidates · {run["training_count"]} training compounds · Maximum Tanimoto {run["max_similarity"]:.3f}</p>
<table><thead><tr><th>Rank</th><th>Assay</th><th>Ranking score</th></tr></thead><tbody>{details}</tbody></table>
<p>{description}</p>
<p>Requested {escape(run["requested_policy"])} · Effective {escape(run["effective_policy"])} · Fallback {escape(run["fallback_reason"] or "none")}</p><p>Scores order tests. Success probabilities and downstream biological effects remain unknown.</p></article>
<article><h2>Research preview</h2>
<p>Probability withheld. {escape(run["release_decision"]["reason"])}.</p>
<p>Construct evidence is descriptive only and did not affect the order. B indicates consistent product certificates, C a complete public pocket match and D insufficient evidence for a complete match. A lot match alone does not establish that a PDB model reproduces the assay construct.</p>
<ul>{audit or "<li>No selected assay in the 44-assay review.</li>"}</ul></article>
{_breakdown(plan, policy)}{context}{_science(plan)}<article><h2>How the alternatives compare</h2>
<table><thead><tr><th>Policy</th><th>In selection order</th><th>Shared with {policy}</th></tr></thead><tbody>{comparison}</tbody></table>
<p>Coverage rewards newly captured reference profiles and uses both negative and positive observations.</p></article>
<article><h2>Evidence and limits</h2><p>{escape(run["representation"])} · Training excludes query-linked groups at similarity ≥0.60.</p>
<ul>{evidence or "<li>No measurements supplied</li>"}</ul>
<p>Exclusions · {exclusions or "None"}</p><p>Warnings · {escape(warnings)}</p>
<p>Single-concentration activity cannot establish selectivity, toxicity or clinical benefit. Confirm assay identity and conditions before use.</p></article>
<footer>Input {escape(run["input_id"])} · Run {run["run_id"]} · KinaseScout {run["versions"]["kinasescout"]}</footer></main></body></html>"""
