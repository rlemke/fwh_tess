"""Pixel-check batch: event choice and per-CTOI labels."""

from tesstransit import pixcheck as pc


def _ref(dur):
    return {
        "ctoi": "1.01",
        "tic": 1,
        "kind": "single",
        "epoch_btjd": 105.0,
        "t0": 105.0,
        "period": None,
        "duration_h": dur,
    }


def test_pht_duration_wins_over_the_box(monkeypatch) -> None:
    monkeypatch.setattr(pc, "reference_times", lambda r, a, b: [105.0])
    meta = {(1, 3): {"t_min": 100, "t_max": 120}}
    evs = [
        {"sector": 3, "t0": 105.02, "snr": 9.0, "edge_d": 2.0, "dur_h": 16.0},
        {"sector": 3, "t0": 105.01, "snr": 12.0, "edge_d": 2.0, "dur_h": 24.0},
        {"sector": 3, "t0": 111.0, "snr": 30.0, "edge_d": 2.0, "dur_h": 4.0},
    ]
    out = pc.events_for(_ref(2.7), meta, evs)
    assert len(out) == 1 and out[0]["snr"] == 12.0
    assert out[0]["dur_h"] == 2.7 and out[0]["dur_src"] == "pht"
    out = pc.events_for(_ref(None), meta, evs)
    assert out[0]["dur_h"] == 24.0 and out[0]["dur_src"] == "box"


def test_weak_and_edge_events_are_skipped(monkeypatch) -> None:
    monkeypatch.setattr(pc, "reference_times", lambda r, a, b: [105.0])
    meta = {(1, 3): {"t_min": 100, "t_max": 120}}
    evs = [
        {"sector": 3, "t0": 105.0, "snr": 4.0, "edge_d": 2.0, "dur_h": 6.0},
        {"sector": 3, "t0": 105.0, "snr": 9.0, "edge_d": 0.1, "dur_h": 6.0},
    ]
    assert pc.events_for(_ref(6.0), meta, evs) == []


def test_overall_labels() -> None:
    assert pc.overall(["target", "unclear"]) == "target"
    assert pc.overall(["target", "both"]) == "target+both"
    assert pc.overall(["neighbour", "unclear"]) == "neighbour"
    assert pc.overall(["neighbour", "target"]) == "mixed"
    assert pc.overall(["unclear"]) == "unclear"
    assert pc.overall([]) == "no image"
