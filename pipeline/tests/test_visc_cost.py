"""Cost model of the phase-1 review (patchy/visc_cost.py) and the eta
convergence label of the Stage-3 report (display only)."""

import json
import os

import pytest

from patchy import plan3, visc_cost as vc

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def test_rounds_upper_factor_and_scaling():
    c = plan3.CRITERIA3
    assert vc._rounds(1.0, c) == 0 and vc._rounds(3.9, c) == 1 and vc._rounds(4.0, c) == 1
    assert vc._rounds(4.1, c) == 2 and vc._rounds(17.0, c) == 3
    # sigma_true^2 / sigma_hat^2 at 80 % confidence with 7 dof: 7 / chi2_0.2(7) = 7 / 3.822
    assert vc.upper_time_factor(8) == pytest.approx(7 / 3.822, rel=2e-3)
    assert vc.requirement(0.03, 0.015, 1000.0) == pytest.approx(4000.0)
    assert vc.requirement(0.01, 0.015, 1000.0) == 1000.0
    assert vc.core_hours(1000.0, 8, 8e-5, 5e-5) == pytest.approx(8 * 1000 / 5e-5 * 8e-5 / 3600)


def test_cost_section_on_the_d2_helfand_output():
    import gk_check
    doc = json.load(open(os.path.join(HERE, "results", "stage3", "gkcheck_helfand", "gkcheck.json")))
    summ = json.load(open(os.path.join(HERE, "results", "stage3", "latest", "summary.json")))
    c = gk_check.cost_section(doc, summ)
    assert [s["model"] for s in c["states"]] == ["D2_dW6.5", "D2_dW7", "D2_dW8"]
    assert c["targets"][0] == 0.015 and 0.012 < c["targets"][1] < 0.013
    for s in c["states"]:
        rows = {r["observable"]: r for r in s["rows"]}
        assert {"D", "lambda", "eta (frozen, as collected)", "eta, Helfand slope 300-1000"} <= set(rows)
        r = rows["eta, Helfand slope 300-1000"]
        p = r["per_target"]["0.0150"]
        assert p["factor"] == pytest.approx(max(1.0, (r["rel_se"] / 0.015) ** 2))
    sc = c["scenarios"]["0.0150"]
    assert sc["frozen"]["complete"] and sc["eta_1000_3000"]["complete"]
    assert sc["eta_1000_3000"]["observable_specific_core_hours"] > sc["eta_300_1000"]["observable_specific_core_hours"] \
        > sc["frozen"]["observable_specific_core_hours"] > 0
    for v in sc.values():                     # a uniform extension never costs less
        assert v["uniform_core_hours"] >= v["observable_specific_core_hours"] - 1e-6
    text = "\n".join(gk_check.cost_markdown(c))
    assert "Totals at 1.50 %" in text


def test_report_labels_eta_without_changing_the_summary():
    from patchy.plan_text import report_markdown
    path = os.path.join(HERE, "results", "stage3", "latest", "summary.json")
    d = json.load(open(path))
    before = json.dumps(d, sort_keys=True)
    t = report_markdown(d)
    assert json.dumps(d, sort_keys=True) == before
    assert "eta: convergence limitation" in t
    eta_rows = [ln for ln in t.splitlines() if ln.startswith("| D") and " eta |" in ln and "(+-5%)" in ln]
    assert eta_rows and all("provisional" in ln for ln in eta_rows)
    other = [ln for ln in t.splitlines() if ln.startswith("| D") and (" D |" in ln or " lambda |" in ln) and "(+-5%)" in ln]
    assert other and not any("provisional" in ln for ln in other)
