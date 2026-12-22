"""Assemble report.yaml for a Claude-subagent 20% course audit from its per-unit verdicts.

Usage (any cwd): python3 private/audits/tools/assemble_course_audit.py AUDIT_DIR DATE "SCOPE" ["AUDITOR MODEL"]
Re-runs every audit check script, attributes each unit's solver (Codex until 2026-11-22 by git;
afterwards the Claude model named in the header of independent-solution.md, else Claude Opus 5.5),
and refuses to write report.yaml while any sampled unit lacks a verdict.
"""
import collections, re, subprocess, sys, yaml
from pathlib import Path

ROOT = Path("/Users/tony/Cambridge All-in-one Maths")
AUD = ROOT / sys.argv[1] if not sys.argv[1].startswith("/") else Path(sys.argv[1])
AUDITOR = sys.argv[4] if len(sys.argv) > 4 else "Claude Opus 5.6"
sample = yaml.safe_load((AUD / "sample.yaml").read_text())

units, counts, checks, missing = [], collections.Counter(), {}, []
for s in sample["sample"]:
    slug = s["id"].replace("/", "_")
    v = AUD / "rework" / f"{slug}_verdict.yaml"
    if not v.exists():
        missing.append(s["id"]); continue
    d = yaml.safe_load(v.read_text())
    counts[d["verdict"]] += 1
    r = subprocess.run([sys.executable, str(AUD / "rework" / f"{slug}_check.py")],
                       cwd=ROOT, capture_output=True, text=True, timeout=600)
    checks[s["id"]] = r.returncode
    first = subprocess.run(["git", "log", "--reverse", "--format=%ad", "--date=short", "-S", "status: ai-draft",
                            "--", s["unit_dir"] + "/meta.yaml"], cwd=ROOT, capture_output=True, text=True).stdout.split()[0]
    ind = ROOT / s["unit_dir"] / "independent-solution.md"
    m = re.search(r"Claude (?:Opus|Sonnet|Haiku|Fable) \d+(?:\.\d+)?", ind.read_text()[:300]) if ind.exists() else None
    solver = "Codex (GPT)" if first <= "2026-11-22" else (m.group(0) if m else "Claude Opus 5.5")  # Codex until 2026-11-22 (CLAUDE.md)
    units.append({"id": d["id"], "solver": solver, "verdict": d["verdict"], "transcription": d["transcription"],
                  "rework": f"rework/{slug}.md", "check": f"rework/{slug}_check.py",
                  "check_exit": r.returncode, "verdict_file": f"rework/{slug}_verdict.yaml",
                  "details": d.get("details"), "suggested_fix": d.get("suggested_fix"),
                  "style_observations": d.get("style_observations"),
                  "independence": d.get("independence")})
if missing:
    sys.exit(f"missing verdicts: {missing}")
n = len(units)
tr_err = sum(1 for u in units if str(u["transcription"]).strip().lower()[:2] != "ok")
report = {
    "scope": sys.argv[3],
    "date": sys.argv[2],
    "auditor": f"Fresh {AUDITOR} auditor subagents (at most two units each, new context). by_solver gives the model that wrote each "
               "stored solution: the audit is cross-model only for Codex (GPT) units, and between Claude models or same-model for the rest",
    "seed": sample["seed"], "selector": sample["method"],
    "population": sample["population"], "sample_size": n,
    "sample_fraction": round(n / sample["population"], 4),
    "verdict_counts": {k: counts.get(k, 0) for k in ["agree", "minor", "substantive", "transcription", "unsure"]},
    "substantive_error_rate": f"{counts.get('substantive', 0)}/{n}",
    "minor_rate": f"{counts.get('minor', 0)}/{n}",
    "transcription_error_rate": f"{tr_err}/{n}",
    "full_course_review_triggered": counts.get("substantive", 0) > 0 or tr_err > 0,
    "check_scripts": f"{sum(1 for c in checks.values() if c == 0)}/{n} exit 0 when re-run by the main agent",
    "independence": "Each auditor wrote and froze its blind reworks (packet with exact question text and "
                    "source locators, rendered source page, and any packet-listed question figure only) before "
                    "opening the stored solution.tex, check.py or comparison.md. ",
    "by_solver": {sv: dict(collections.Counter(u["verdict"] for u in units if u["solver"] == sv))
                  for sv in sorted({u["solver"] for u in units})},
    "units": units,
}
(AUD / "report.yaml").write_text(yaml.safe_dump(report, sort_keys=False, allow_unicode=True, width=100))
print(report["verdict_counts"], report["substantive_error_rate"], report["transcription_error_rate"], report["check_scripts"])
