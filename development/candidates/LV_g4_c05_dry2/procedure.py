def research(g, api):
    parent = api.parent()
    _ = api.budget()
    return {"submitted": False, "successor": None, "outcome": "no_submission_parent_source_unavailable", "n_candidates": 0}
