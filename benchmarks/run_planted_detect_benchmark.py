"""Planted respiratory events on Phrenic waveforms. Output is JSON on stdout.

Airflow is paired with two effort straps and oximetry, dual RIP uses summed
chest-wall displacement, AC conditions have no confirmatory channel. Synthetic
truth and the scoring tolerance are defined here independently of the detector.
"""

from __future__ import annotations

import json
from collections import defaultdict

import numpy as np

from phrenic import (
    annotate_respiration,
    extract_landmarks,
    infer_polarity,
    simulate_respiration,
    simulate_sensors_from_flow,
)

FAMILIES = (
    "sigh",
    "tapering_burst",
    "pause_or_hold",
    "apnoea_hypopnoea",
    "periodic_breathing",
    "swallow_or_motion",
)
CONDITIONS = ("airflow", "dual_rip", "clean_ac", "clipped_ac", "loose_ac", "capnogram")


def planted_run(seed):
    fs = 25
    s = simulate_respiration(
        duration_s=710,
        fs=fs,
        rate_bpm=15,
        rate_sd_bpm=0.45,
        vt_cv=0.045,
        noise_level=0,
        seed=seed,
        ecg_fs=50,
    )
    cycles = s["truth"]
    t = s["time_s"]
    # Plant both a depth-only sigh and a long, deep sigh. Stretch one
    # cycle on the clock and conserve its inspired volume under resampling.
    left, right = cycles.loc[32, ["start_s", "end_s"]]
    stretch = 1.65

    def warped(clock):
        return clock + (stretch - 1) * np.clip(clock - left, 0, right - left)

    native = np.interp(t, warped(t), t)
    q = np.interp(native, t, s["flow_l_s"])
    q[(native >= left) & (native < right)] /= stretch
    cycles = cycles.assign(start_s=warped(cycles.start_s), end_s=warped(cycles.end_s))
    truths, controls = [], []

    def span(index, count):
        return cycles.start_s.iloc[index], cycles.end_s.iloc[index + count - 1]

    def mark(kind, subtype, bounds):
        truths.append((kind, subtype, *bounds))

    def scale_cycle(index, gain):
        lo, hi = span(index, 1)
        q[(t >= lo) & (t < hi)] *= gain

    for index in (10, 32):
        scale_cycle(index, 2.35)
        mark("sigh", "isolated_sigh", span(index, 1))
    for index in (18, 41):
        for k, gain in enumerate((2.05, 1.77, 1.52, 1.30, 1.12)):
            scale_cycle(index + k, gain)
        mark("tapering_burst", "descending_envelope", span(index, 5))

    holds = []
    for index, label in ((52, "hold"), (65, "central"), (77, "obstructive")):
        start = cycles.start_s.iloc[index]
        stop = start + 15
        # Use a fixed 15 s zero-flow interval; chest effort is planted independently below.
        q[(t >= start) & (t < stop)] = 0
        recovery = (t >= stop) & (t < stop + 0.40)
        q[recovery] *= np.sin(0.5 * np.pi * (t[recovery] - stop) / 0.40) ** 2
        holds.append((start, stop, label))
        mark("pause_or_hold", label, (start, stop))
        mark("apnoea_hypopnoea", label if label != "hold" else "central", (start, stop))
    for i in range(87, 91):
        scale_cycle(i, 0.45)
    mark("apnoea_hypopnoea", "hypopnoea", span(87, 4))

    start = cycles.start_s.iloc[96]
    stop = start + 150
    window = (t >= start) & (t < stop)
    # Three complete 50 s ventilation cycles with preserved breathing.
    q[window] *= 1 - 0.78 * (1 - np.cos(2 * np.pi * (t[window] - start) / 50)) / 2
    mark("periodic_breathing", "crescendo_decrescendo", (start, stop))
    sw = cycles.start_s.iloc[140] + 0.50
    q[(t >= sw) & (t < sw + 0.44)] = 0
    mark("swallow_or_motion", "swallow", (sw, sw + 0.44))

    start, stop = span(148, 22)
    window = (t >= start) & (t < stop)
    q[window] *= 1 + 0.24 * np.sin(2 * np.pi * 0.03 * (t[window] - start))
    controls.append(("symmetric_0.03_Hz", start, stop))
    render = simulate_sensors_from_flow(
        q, fs, baseline_correct=False, noise_level=0.002, ecg_fs=50, seed=seed
    )
    chest = render["rip_chest_volume"].copy()
    abdomen = render["rip_abdomen_volume"].copy()
    sat = np.full(len(t), 97.0)
    for start, stop, label in holds:
        take = (t >= start) & (t < stop)
        displacement = (
            0.11 * np.sin(2 * np.pi * 0.25 * (t[take] - start)) if label == "obstructive" else 0.0
        )
        chest[take] = chest[t.searchsorted(start)] + displacement
        abdomen[take] = abdomen[t.searchsorted(start)] - displacement
        if label != "hold":
            sat -= 4 * np.exp(-0.5 * ((t - stop - 8) / 4) ** 2)
    sat -= 4 * np.exp(-0.5 * ((t - span(87, 4)[1] - 8) / 4) ** 2)
    ac = render["ac_belt"]
    rail = np.quantile(ac, 0.94)
    loose = (t >= 24) & (t < 36)
    loose_ac = ac.copy()
    loose_ac[loose] = ac[t.searchsorted(24) - 1]
    common = {"fs": fs}
    cases = {
        "airflow": (q, {"sensor": "airflow", "rip_chest": chest, "rip_abdomen": abdomen, "spo2": sat}),
        "dual_rip": (
            chest + abdomen,
            {
                "sensor": "rip",
                "rip_chest": chest,
                "rip_abdomen": abdomen,
                "loose_mask": np.zeros(len(t), bool),
            },
        ),
        "clean_ac": (ac, {"sensor": "ac_belt"}),
        "clipped_ac": (np.minimum(ac, rail), {"sensor": "ac_belt"}),
        "loose_ac": (loose_ac, {"sensor": "ac_belt", "loose_mask": loose}),
    }
    cases["capnogram"] = (render["capnogram_mmhg"], {"sensor": "capnogram", "compensate_lag": True})
    runs = []
    for name, (x, kwargs) in cases.items():
        x = x.copy()
        neg = list(controls)
        if name == "loose_ac":
            neg.append(("loose_freeze", 24, 36))
        if name == "clipped_ac":
            # Select an ordinary pre-event cycle with an actual ADC plateau.
            for cycle in range(1, 9):
                left, right = span(cycle, 1)
                if (ac[(t >= left) & (t < right)] >= rail).any():
                    neg.append(("upper_rail", left, right))
                    break
            else:
                raise ValueError("No rail exposure in the intended negative control")
        if name.endswith("_ac"):
            # First-order transducer response after a displacement step.
            for lo, hz in ((108, 0.05), (236, 0.12)):
                region = (t >= lo) & (t < lo + 14)
                elapsed = t[region] - lo
                edge = np.minimum(np.clip(elapsed, 0, 1), np.clip(14 - elapsed, 0, 1))
                weight = np.sin(0.5 * np.pi * edge) ** 2
                x[region] = (1 - weight) * x[region] + weight * 0.35 * np.exp(-2 * np.pi * hz * elapsed)
                neg.append((f"AC_decay_{hz}_Hz", lo, lo + 14))
        lo = cycles.start_s.iloc[145]
        region = (t >= lo) & (t < lo + 1)
        x[region] += (50 if name == "capnogram" else 2) * np.sin(2 * np.pi * 4 * (t[region] - lo))
        motion_clock = lo - 2 if name == "capnogram" else lo
        neg.append(("motion", motion_clock, motion_clock + 1))
        truth = list(truths) + [("swallow_or_motion", "motion", lo, lo + 1)]
        if name == "capnogram":
            truth[-1] = ("swallow_or_motion", "motion", lo - 2, lo - 1)
        runs.append((name, annotate_respiration(x, **common, **kwargs), truth, neg))
    return runs


def measure(records, truth):
    """One-to-one, largest interval-overlap matches, minimum IoU .20.

    Match the exact transient subtype. Apnoea family matching evaluates candidate
    localisation; effort subtype agreement is reported separately.
    """
    pairs = []
    for i, r in enumerate(records):
        for j, (kind, sub, a, b) in enumerate(truth):
            if r.event_type != kind or (kind == "swallow_or_motion" and r.subtype != sub):
                continue
            overlap = min(b, r.end_s) - max(a, r.onset_s)
            iou = overlap / (max(b, r.end_s) - min(a, r.onset_s))
            if iou >= 0.2:
                pairs.append((iou, i, j))
    hits, found, errors, subtypes = set(), set(), [], []
    for _, i, j in sorted(pairs, reverse=True):
        if i not in found and j not in hits:
            found.add(i)
            hits.add(j)
            errors.append(abs(records[i].onset_s - truth[j][2]))
            subtypes.append((truth[j][1], records[i].subtype))
    return len(hits), len(records) - len(found), len(truth) - len(hits), errors, subtypes


def metrics(count):
    tp, fp, fn, err = count
    return {
        "tp": int(tp),
        "fp": int(fp),
        "fn": int(fn),
        "precision": tp / (tp + fp) if tp + fp else None,
        "recall": tp / (tp + fn) if tp + fn else None,
        "f1": 2 * tp / (2 * tp + fp + fn) if tp + fp + fn else None,
        "onset_mae_s": err / tp if tp else None,
    }


def landmark_errors(seed):
    fs = 25
    s = simulate_respiration(duration_s=120, fs=fs, seed=seed)
    t, q = s["time_s"], s["flow_l_s"]
    b = extract_landmarks(q + 3 + 0.06 * np.sin(t / 36), fs, sensor="airflow").breaths
    truth = s["truth"]
    errors = defaultdict(list)
    matched = set()
    for row in b.itertuples():
        ix = int(np.argmin(abs(truth.start_s - row.start_s)))
        ref = truth.iloc[ix]
        if ix in matched or abs(ref.start_s - row.start_s) > 0.6:
            continue
        matched.add(ix)
        i, k, l, n = np.rint(
            fs * ref[["start_s", "insp_end_s", "exp_start_s", "exp_end_s"]].to_numpy(float)
        ).astype(int)
        marks = {
            "insp_start_s": ref.start_s,
            "insp_end_s": ref.insp_end_s,
            "exp_start_s": ref.exp_start_s,
            "exp_end_s": ref.exp_end_s,
            "end_s": ref.end_s,
            "insp_peak_s": t[i + np.argmax(q[i:k])],
            "exp_peak_s": t[l + np.argmin(q[l:n])],
        }
        for key, val in marks.items():
            errors[key].append(abs(getattr(row, key) - val))
    # Gas transition truth on the gas clock (distinct from zero airway flow).
    phase = t % 4
    co2 = np.interp(phase, [0, 0.4, 1.8, 2.2, 3.96], [36, 0, 0, 36, 36])
    co2 += np.random.default_rng(seed).normal(0, 0.06, len(t))
    cap = extract_landmarks(co2, fs, sensor="capnogram").breaths
    for row in cap.itertuples():
        origin = 4 * round(row.start_s / 4)
        errors["co2_startinsp"].append(abs(row.insp_start_s - origin))
        errors["co2_startexp"].append(abs(row.exp_start_s - origin - 1.8))
    return errors, (len(matched), len(b), len(truth))


def orientation_trials(seed):
    fs = 25
    pos = defaultdict(list)
    for phase in ("peak", "trough"):
        s = simulate_respiration(
            duration_s=100,
            fs=fs,
            ecg_fs=100,
            seed=seed,
            exp_pause_s=0.8,
            hold_phase=phase,
            hold_intervals_s=((42, 14),),
        )
        replay = simulate_sensors_from_flow(s["flow_l_s"], fs, ecg_fs=100, seed=seed)
        for sign in (-1, 1):
            for cue, key, sensor in (
                ("morphology", "rip_volume", "rip"),
                ("ecg", "ac_belt", "ac_belt"),
                ("ppg", "ac_belt", "ac_belt"),
            ):
                aux = (
                    {}
                    if cue == "morphology"
                    else {cue: replay[cue], cue + "_fs": 100 if cue == "ecg" else fs}
                )
                estimate = infer_polarity(sign * replay[key], fs, sensor=sensor, **aux)
                pos[cue].append(estimate.polarity == sign)
        for sensor, key in (("airflow", "flow_l_s"), ("rip", "rip_volume"), ("ac_belt", "ac_belt")):
            r = annotate_respiration(s[key], fs, sensor=sensor, polarity=1)
            events = r.events.query("event_type=='pause_or_hold' and onset_s < 56 and end_s > 42")
            expected = "insp_hold" if phase == "peak" else "exp_hold"
            if sensor == "ac_belt":
                expected = "flat_belt_" + expected
            pos[sensor + "_hold"].append(len(events) == 1 and events.subtype.iloc[0] == expected)
    return pos


def polarity_calibration(seed, count=1024):
    """Direction reliability among calls passing the prespecified .55 vote threshold.

    Independent duration, duty, dwells, belt gain/drift/noise and RSA strength.
    Half the records include a pulse channel with variable phase lag. The
    fitting and test seeds are disjoint from all event and landmark plants.
    """
    from scipy.signal import lfilter

    rng = np.random.default_rng(seed)
    bins = defaultdict(list)
    fs = 20
    t = np.arange(60 * fs) / fs
    for i in range(count):
        period = rng.uniform(2.9, 6.1)
        phase = (t / period + rng.uniform(0, 1)) % 1
        peak, trough = rng.uniform(0, 0.14), rng.uniform(0, 0.25)
        rise = (1 - peak - trough) * np.clip(rng.normal(0.43, 0.12), 0.2, 0.75)
        volume = np.interp(phase, [0, rise, rise + peak, 1 - trough, 1], [0, 1, 1, 0, 0])
        volume = 0.5 - 0.5 * np.cos(np.pi * volume)
        sign = rng.choice([-1, 1])
        ac = i % 2 == 1
        alpha = np.exp(-2 * np.pi * rng.uniform(0.025, 0.14) / fs)
        x = lfilter([alpha, -alpha], [1, -alpha], volume) if ac else volume
        x += rng.normal(0, rng.uniform(0.001, 0.1), len(t)) + 0.08 * np.sin(t / 9)
        aux = {}
        if ac:
            lag = rng.normal(0.08, 0.28)
            heart = 65 + rng.uniform(0, 10) * (np.interp(t - lag, t, volume) - 0.5) + 2 * np.sin(0.65 * t)
            beats = np.diff(np.floor(np.cumsum(heart) / 60 / fs), prepend=0) > 0
            pulse = np.convolve(beats, np.exp(-0.5 * (np.arange(-3, 4) / 0.65) ** 2), "same")
            if i % 4 == 1:
                aux = {"ecg": pulse + rng.normal(0, 0.04, len(t))}
            else:
                transit = rng.uniform(0.12, 0.34)
                peripheral = np.interp(t - transit, t, pulse, left=0)
                aux = {"ppg": peripheral + rng.normal(0, 0.05, len(t))}
        est = infer_polarity(sign * x, fs, sensor="ac_belt" if ac else "rip", **aux)
        vote = est.evidence["signed_vote"]
        if abs(vote) >= 0.55:
            bins[("cardiac" if ac else "morphology", "high" if abs(vote) >= 0.80 else "moderate")].append(
                (np.sign(vote) == sign, est.confidence)
            )
    return {
        f"{cue}_{level}": {
            "correct": int(sum(v[0] for v in values)),
            "n": len(values),
            "mean_confidence": float(np.mean([v[1] for v in values])),
        }
        for (cue, level), values in bins.items()
    }


def main():
    totals = defaultdict(lambda: np.zeros(4))
    controls = defaultdict(list)
    gas_controls = []
    orientation, errors = defaultdict(list), defaultdict(list)
    coverage = np.zeros(3, int)
    for seed in (47, 83, 101):
        timing, counts = landmark_errors(seed)
        coverage += counts
        for key, values in timing.items():
            errors[key].extend(values)
        for key, values in orientation_trials(seed).items():
            orientation[key].extend(values)
        for name, result, truth, neg in planted_run(seed):
            records = list(result.events.itertuples())
            for kind in FAMILIES:
                tp, fp, fn, err, _ = measure(
                    [r for r in records if r.event_type == kind], [p for p in truth if p[0] == kind]
                )
                for group in (name, "pooled"):
                    totals[group, kind] += [tp, fp, fn, sum(err)]
            for label, a, b in neg:
                target = gas_controls if name == "capnogram" else controls[label]
                target.append(any(r.subtype != "motion" and r.onset_s < b and r.end_s > a for r in records))

    def fraction(values):
        return {"count": int(sum(values)), "total": len(values), "fraction": float(np.mean(values))}

    report = {
        "landmark_mae_s": {k: float(np.mean(v)) for k, v in errors.items()},
        "polarity_calibration_test": polarity_calibration(11007),
        "airflow_cycles": dict(zip(("matched", "detected", "planted"), map(int, coverage))),
        "orientation": {k: fraction(v) for k, v in orientation.items()},
        "events": {
            name: {k: metrics(totals[name, k]) for k in FAMILIES} for name in (*CONDITIONS, "pooled")
        },
        "capnogram_control_fpr": fraction(gas_controls),
        "negative_controls": {k: fraction(v) for k, v in controls.items()},
        "negative_control_fpr": fraction([hit for hits in controls.values() for hit in hits]),
    }
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
