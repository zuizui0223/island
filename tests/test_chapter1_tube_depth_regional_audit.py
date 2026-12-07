import numpy as np
import pandas as pd

from island_v2.chapter1_tube_depth_regional_audit import (
    B, D, FROZEN, correction_audit, ols, states_for_tube,
)


def test_frozen_tube_slots_and_holm():
    d = correction_audit(pd.read_csv(FROZEN / "traitwise_results.csv"))
    assert len(d) == 16
    p = d.loc[
        d.evidence_scope.eq("all") & d.flora_scope.eq("broad")
        & d.context.eq("southern_extratropical")
    ].iloc[0]
    assert np.isclose(p.holm_28_sensitivity, 0.030262137467806805)
    assert np.isclose(p.holm_4_tube_sensitivity, 0.004483279624860267)


def test_three_state_roster_and_ambiguous_states():
    audit = pd.DataFrame({
        "accepted_species": list("ABCDEFG"),
        "trait_name": ["tube_depth_class"] * 7,
        "resolved_for_primary": [True, True, True, True, True, True, False],
        "canonical_signature": [
            "absent_or_open|shallow", "intermediate", "deep",
            "shallow|deep", "unknown", "intermediate|shallow", "deep",
        ],
    })
    a = states_for_tube(audit)
    b = states_for_tube(audit, three=True)
    assert dict(zip(a.accepted_species, a.state)) == {"A": 1.0, "C": 0.0}
    assert dict(zip(b.accepted_species, b.state)) == {
        "A": "shallow_open", "B": "intermediate", "C": "deep",
    }


def test_additive_slope_accounting():
    rng = np.random.default_rng(37)
    n = 100
    d = pd.DataFrame({D: rng.normal(size=n), B: np.repeat(np.arange(10), 10)})
    d["family"] = 0.1 * d[D] + rng.normal(size=n)
    d["genus"] = -0.04 * d[D] + rng.normal(size=n)
    d["residual"] = 0.03 * d[D] + rng.normal(size=n)
    d["observed"] = d.family + d.genus + d.residual
    cfg = {"baseline_covariates": []}
    v = {name: ols(d, name, cfg)["estimate"] for name in
         ("observed", "family", "genus", "residual")}
    assert np.isclose(v["observed"], v["family"] + v["genus"] + v["residual"])
