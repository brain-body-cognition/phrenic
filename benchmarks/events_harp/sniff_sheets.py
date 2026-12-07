"""Compact open-recording windows and disclosure-controlled HCP diagnostics."""

from collections import defaultdict
from dataclasses import dataclass, field

import numpy as np
from scipy import signal
from scipy.ndimage import maximum_filter1d, minimum_filter1d, uniform_filter1d

OPEN = {
    "canterbury",
    "capnobase",
    "cpap",
    "peep",
    "schumann",
    "fantasia",
    "ds000030",
    "psg_ipa",
    "ucddb",
    "capslpdb",
}
SHEETS = {
    "landmarks_airflow": ("Canterbury airflow", ["canterbury"] * 5),
    "landmarks_capnogram": ("CapnoBase capnography", ["capnobase"] * 5),
    "landmarks_rip_polarity": (
        "Respiratory effort and orientation",
        ["cpap high", "cpap low", "peep high", "peep low", "schumann"],
    ),
    "events_holds": (
        "Cued breath-holds · UCLA CNP",
        ["hold hit"] * 2 + ["hold miss"] * 2 + ["hold false alarm"],
    ),
    "events_spontaneous": ("Spontaneous breathing events", ["A3"] * 2 + ["A1"]),
    "events_clinical_psg": (
        "Clinical sleep recordings",
        ["9/12 hit", "9/12 miss", "9/12 miss", "dual RIP", "periodic miss"],
    ),
}
NAMES = {
    "canterbury": "Canterbury",
    "capnobase": "CapnoBase",
    "cpap": "CPAP",
    "peep": "PEEP",
    "schumann": "Schumann",
    "ds000030": "UCLA CNP",
    "psg_ipa": "PSG-IPA",
    "ucddb": "UCDDB",
    "capslpdb": "CAP",
}
ALIGNED = np.arange(-25, 56)
BINS = np.linspace(-500, 500, 26)
SLATE, TEAL, ORANGE, GREEN, AMBER = (
    "#465c6a",
    "#267b80",
    "#c24d28",
    "#438257",
    "#ad812b",
)


@dataclass
class Window:
    dataset: str
    start: float
    duration: float
    title: str
    traces: list = field(default_factory=list)
    marks: list = field(default_factory=list)
    shades: list = field(default_factory=list)

    def __post_init__(self):
        if self.dataset not in OPEN:
            raise ValueError("Individual windows require an open cohort")

    @classmethod
    def around(cls, ds, wave, centre, seconds, title):
        values, fs, origin = wave
        duration = min(seconds, len(values) / fs)
        start = np.clip(centre - duration / 2, origin, origin + len(values) / fs - duration)
        return cls(ds, start, duration, title)

    def wave(self, label, wave, color=SLATE, limits=None):
        if wave is None:
            return
        values, fs, origin = wave
        lo = max(0, int(np.ceil((self.start - origin) * fs)))
        hi = min(len(values), int(np.ceil((self.start + self.duration - origin) * fs)))
        step = max(1, int(np.ceil(fs / 25)))
        idx = np.arange(lo, hi, step)
        self.traces.append(
            (
                label,
                (origin - self.start + idx / fs).astype("f4"),
                np.asarray(values)[idx].astype("f4"),
                color,
                limits,
            )
        )

    def probability(self, result, kind):
        t = result.traces["time_s"]
        if len(t) > 1:
            self.wave(
                kind.removesuffix("_prob") + " probability",
                (result.traces[kind], 1 / (t[1] - t[0]), t[0]),
                ORANGE,
                (0, 1),
            )

    def spans(self, label, pairs, color, shade=False):
        pairs = np.asarray(pairs, float).reshape(-1, 2) - self.start
        keep = (pairs[:, 0] <= self.duration) & (pairs[:, 1] >= 0)
        (self.shades if shade else self.marks).append(
            (label, pairs[keep].clip(0, self.duration).astype("f4"), color)
        )


class Diagnostics:
    def __init__(self):
        self.slots = defaultdict(list)
        self.histograms = {}
        self.profiles = defaultdict(list)
        self.distributions = {}

    def keep(self, key, quality, window):
        if not np.isfinite(quality):
            return
        cap = max(labels.count(key) for _, labels in SHEETS.values())
        slots = self.slots[key]
        slots.append((quality, window))
        slots.sort(key=lambda item: -item[0])
        del slots[cap:]

    def merge(self, part):
        for key, entries in part.slots.items():
            for quality, window in entries:
                self.keep(key, quality, window)
        for key, counts in part.histograms.items():
            self.histograms[key] = self.histograms.get(key, 0) + counts
        for key, entries in part.profiles.items():
            self.profiles[key].extend(entries)

    def aligned(self, person, wave, result, base, anchors):
        if base is None or anchors.empty:
            return
        x, fs, start = wave
        sd = np.std(x)
        if sd == 0:
            return
        envelope = np.sqrt(np.maximum(0, uniform_filter1d(((x - x.mean()) / sd) ** 2, max(1, round(6 * fs)))))
        series = [
            (start + np.arange(len(x)) / fs, envelope),
            (result.traces["time_s"], result.traces["burst_prob"]),
            (start + base["time_s"], base["burst_prob"]),
        ]
        for anchor in anchors.itertuples():
            values = np.array(
                [np.interp(anchor.onset_s + ALIGNED, t, y, left=np.nan, right=np.nan) for t, y in series],
                dtype="f4",
            )
            if np.isfinite(values).any():
                self.profiles[anchor.event_class, person].append(values)

    def aggregate(self, rankings):
        # Give each participant one profile per class, also when several runs contribute.
        profiles = defaultdict(list)
        for (kind, _), values in self.profiles.items():
            profiles[kind].append(np.ma.median(np.ma.masked_invalid(values), axis=0).filled(np.nan))
        self.profiles = {}
        for kind, people in profiles.items():
            values = np.stack(people)
            supported = np.isfinite(values).sum(axis=0) >= 10
            if supported.any():
                quantiles = np.full((3, *values.shape[1:]), np.nan)
                quantiles[:, supported] = np.nanquantile(values[:, supported], [0.25, 0.5, 0.75], axis=0)
                self.profiles[kind] = (len(people), quantiles)
        if rankings.empty:
            return
        concordant = rankings[rankings.rater.eq("consensus") & rankings.truth.isin([0, 1])]
        for key, group in concordant.groupby(["pattern", "system", "truth"]):
            if group.person.nunique() >= 10:
                self.distributions[key] = (
                    len(group),
                    np.quantile(group.score, [0.1, 0.25, 0.5, 0.75, 0.9]),
                )


def landmark_window(ds, wave, breaths, series, score, category):
    """Pick the 45-s window closest to the recording-wide F1 among annotated windows."""
    start = wave[2]
    duration = len(wave[0]) / wave[1]
    grid = np.unique(np.minimum(np.arange(0, duration, 45), max(0, duration - 45))) + start
    den = np.zeros(len(grid))
    hits = den.copy()
    for refs, pred, left, right in series.values():
        for seq, counts in [(refs, den), (pred, den), (refs[left], hits)]:
            seq = np.sort(seq[np.isfinite(seq)])
            counts += np.searchsorted(seq, grid + 45) - np.searchsorted(seq, grid)
    valid = np.flatnonzero(den)
    if not len(valid):
        return None
    centre = grid[valid[np.argmin(abs(2 * hits[valid] / den[valid] - score))]] + 22.5
    errs = np.concatenate([abs(p[r] - t[l]) for t, p, l, r in series.values()])
    timing = f", median |error| {1000 * np.median(errs):.0f} ms" if len(errs) else ""
    w = Window.around(ds, wave, centre, 45, f"{category} · recording F1 {score:.2f}{timing}")
    w.wave("CO₂" if ds == "capnobase" else "Airflow (L/s)", wave)
    if ds == "canterbury":
        for a, b, color in [
            ("insp_start_s", "insp_end_s", "#dcebea"),
            ("exp_start_s", "exp_end_s", "#eef2f4"),
            ("insp_end_s", "exp_start_s", "#c8cdd1"),
            ("exp_end_s", "end_s", "#c8cdd1"),
        ]:
            w.spans("", breaths[[a, b]], color, shade=True)
    for label, (refs, pred, _, _) in series.items():
        phase = "Insp" if "insp" in label else "Exp"
        w.spans(
            f"{phase} · reference",
            np.column_stack((refs, refs)),
            GREEN if phase == "Insp" else AMBER,
        )
        w.spans(f"{phase} · phrenic", np.column_stack((pred, pred)), ORANGE)
    return w


def event_windows(
    diag,
    ds,
    wave,
    aux,
    result,
    refs,
    pred,
    matched,
    key,
    duration,
    *,
    voters=None,
    truth_names=None,
):
    """Choose by interval agreement within each recording before copying signal samples."""
    if diag is None or ds not in OPEN:
        return
    left, right = matched
    pred_times = pred[["onset_s", "end_s"]].to_numpy()
    paired = dict(zip(left, right))
    choices = defaultdict(list)
    for i, (a, b) in enumerate(refs):
        j = paired.get(i)
        overlap = 0
        if j is not None:
            c, d = pred_times[j]
            overlap = (min(b, d) - max(a, c)) / (max(b, d) - min(a, c))
        slot = key if key == "dual RIP" else key + (" hit" if j is not None else " miss")
        if slot in {s for _, slots in SHEETS.values() for s in slots}:
            if key == "dual RIP" and (j is None or truth_names[i] not in ("central", "obstructive")):
                continue
            choices[slot].append((overlap if j is not None else b - a, a, b, i, j))
    if key == "hold":
        for j in np.setdiff1d(np.arange(len(pred)), right):
            a, b = pred_times[j]
            choices["hold false alarm"].append((b - a, a, b, None, j))
    for slot, items in choices.items():
        centres = []
        for quality, a, b, i, j in sorted(items, key=lambda item: -item[0]):
            centre = (a + b) / 2
            if any(abs(centre - c) < duration / 2 for c in centres):
                continue
            title = slot
            if key == "dual RIP":
                title += f" · clinical {truth_names[i]} / phrenic {pred.subtype.iloc[j]}"
            if key == "hold" and j is not None:
                phase = str(pred.subtype.iloc[j])
                title += " · " + (
                    "inspiratory" if "insp" in phase else "expiratory" if "exp" in phase else "unclassified"
                )
            w = Window.around(ds, wave, centre, duration, title)
            w.wave(
                "AC belt" if key == "hold" else aux.get("primary_label", "Airflow"),
                wave,
            )
            for name in ("Chest RIP", "Abdominal RIP", "SpO₂ (%)"):
                trace = aux.get(name)
                if key == "periodic" and trace is not None:
                    if name.startswith("SpO"):
                        continue
                    x, fs, origin = trace
                    lo = max(0, int((w.start - origin - 3) * fs))
                    hi = min(len(x), int((w.start + w.duration - origin + 3) * fs))
                    segment = x[lo:hi]
                    good = np.isfinite(segment)
                    if good.any():
                        filled = np.interp(np.arange(len(segment)), np.flatnonzero(good), segment[good])
                        width = max(1, round(6 * fs))
                        env = maximum_filter1d(filled, width) - minimum_filter1d(filled, width)
                        env[~good] = np.nan
                        w.wave(name + " range (6 s)", (env, fs, origin + lo / fs), TEAL)
                else:
                    w.wave(name, trace, TEAL)
            w.spans("Reference", refs, GREEN)
            w.spans("", refs, "#eff2ef", shade=True)
            w.spans("", [[a, b]], "#f5e2d8" if i is None else "#d9e6dc", shade=True)
            if key == "hold":
                phase = np.select(
                    [
                        pred.subtype.str.contains("insp", na=False).to_numpy(bool),
                        pred.subtype.str.contains("exp", na=False).to_numpy(bool),
                    ],
                    ["inspiratory", "expiratory"],
                    default="unclassified",
                )
                for subtype in ("inspiratory", "expiratory", "unclassified"):
                    pairs = pred_times[phase == subtype]
                    if np.any((pairs[:, 0] <= w.start + w.duration) & (pairs[:, 1] >= w.start)):
                        w.spans("Call · " + subtype, pairs, ORANGE)
                if not w.marks[1:]:
                    w.spans("Phrenic", [], ORANGE)
            else:
                w.spans("Phrenic", pred_times, ORANGE)
            if voters is not None:
                t = w.start + np.arange(0, w.duration, 0.1)
                starts, ends = np.sort(voters, axis=0).T
                counts = np.searchsorted(starts, t, "right") - np.searchsorted(ends, t, "right")
                w.wave("Votes (0–12)", (counts, 10, w.start), GREEN, (0, 12))
            if key in ("hold", "periodic"):
                w.probability(result, "pause_prob" if key == "hold" else "periodic_prob")
            diag.keep(slot, quality, w)
            centres.append(centre)
            if len(centres) >= (2 if slot in ("hold hit", "hold miss", "9/12 miss") else 1):
                break


def cap_window(diag, primary, events, result, kind_calls):
    t = result.traces["time_s"]
    for level in ("A3", "A1"):
        refs = events.loc[
            events.kind.str.strip().str.upper().eq("MCAP-" + level),
            ["onset_s", "end_s"],
        ].to_numpy()
        calls = np.sort(np.concatenate([v.onset_s.to_numpy() for v in kind_calls.values()]))
        indices = np.searchsorted(calls, refs + [-5, 5])
        counts = indices[:, 1] - indices[:, 0]
        good = np.flatnonzero(counts > 0 if level == "A3" else counts == 0)
        centres = []
        for i in good[np.argsort(-counts[good], kind="stable")]:
            a, b = refs[i]
            centre = (a + b) / 2
            if any(abs(centre - c) < 45 for c in centres):
                continue
            if not np.any(np.isfinite(result.traces["burst_prob"][t.searchsorted(a) : t.searchsorted(b)])):
                continue
            w = Window.around(
                "capslpdb",
                primary,
                centre,
                90,
                f"MCAP-{level} · {counts[i]} nearby calls",
            )
            w.wave("Respiration", primary)
            w.spans("", [[a, b]], "#e2e9e4", shade=True)
            w.spans("CAP arousal", [[a, b]], GREEN)
            w.probability(result, "burst_prob")
            for name, frame in kind_calls.items():
                w.spans(name.replace("_", " "), frame[["onset_s", "end_s"]], ORANGE)
            diag.keep(level, counts[i], w)
            centres.append(centre)
            if len(centres) == (2 if level == "A3" else 1):
                break


def rip_windows(diag, ds, flow, waves, sites, ref):
    if len(sites) != 2:
        return
    duration = len(flow[0]) / flow[1]
    starts = flow[2] + np.unique(np.minimum(np.arange(0, duration, 45), max(0, duration - 45)))

    def count(values):
        arr = np.asarray(values, dtype=float)
        seq = np.sort(arr[np.isfinite(arr)])
        return np.searchsorted(seq, starts + 45) - np.searchsorted(seq, starts)

    f1 = []
    for truth, pred, matched, _ in sites.values():
        total = count(truth) + count(pred)
        # Both members of a matched pair must fall inside the displayed window.
        first = np.sort(np.min(matched, axis=1))
        last = np.sort(np.max(matched, axis=1))
        hits = np.maximum(0, np.searchsorted(last, starts + 45) - np.searchsorted(first, starts))
        f1.append(np.divide(2 * hits, total, out=np.full(len(total), np.nan), where=total > 0))
    quality = np.mean(f1, axis=0)
    valid = np.flatnonzero(np.isfinite(quality))
    if not len(valid):
        return
    airway_sighs = ref.events[ref.events.event_type.eq("sigh") & ref.events.censored_reason.isna()]
    for side, sign in [("high", 1), ("low", -1)]:
        rank = sign * quality
        if side == "low":
            if ds == "cpap":
                rank = rank + np.abs(f1[0] - f1[1])
            else:
                rip_sighs = [count(sighs[:, 0]) for _, _, _, sighs in sites.values()]
                rank = rank + ((count(airway_sighs.onset_s) > 0) & (np.min(rip_sighs, axis=0) == 0))
        ix = valid[np.argmax(rank[valid])]
        title = f"{side.capitalize()} agreement · chest / abdomen F1 {f1[0][ix]:.2f} / {f1[1][ix]:.2f}"
        w = Window.around(ds, flow, starts[ix] + 22.5, 45, title)
        w.wave("Airflow (L/s)", flow)
        for site, disp in waves.items():
            w.wave(site.capitalize() + " RIP", disp, TEAL)
        for site, (_, pred, _, sighs) in sites.items():
            w.spans(site.capitalize() + " onset", np.column_stack((pred, pred)), ORANGE)
            if np.any((sighs[:, 0] <= w.start + w.duration) & (sighs[:, 1] >= w.start)):
                w.spans(site.capitalize() + " sigh", sighs, ORANGE)
        airway = ref.breaths.insp_start_s
        w.spans("Airflow onset", np.column_stack((airway, airway)), GREEN)
        if ((airway_sighs.onset_s <= w.start + w.duration) & (airway_sighs.end_s >= w.start)).any():
            w.spans("Airflow sigh", airway_sighs[["onset_s", "end_s"]], GREEN)
        diag.keep(ds + " " + side, rank[ix], w)


def rsa_window(diag, belt, ecg, estimate):
    centre = belt[2] + len(belt[0]) / belt[1] / 2
    w = Window.around("schumann", belt, centre, 45, "ECG-assisted polarity · " + estimate.status)
    x, fs, start = ecg
    lo = max(0, int((w.start - start - 2) * fs))
    hi = min(len(x), int((w.start + w.duration - start + 2) * fs))
    y = x[lo:hi]
    if len(y) < fs * 5 or not np.isfinite(y).all():
        return
    y = y - np.median(y)
    if -np.quantile(y, 0.005) > np.quantile(y, 0.995):
        y = -y
    peaks = signal.find_peaks(y, distance=max(1, int(0.32 * fs)), prominence=0.24 * np.quantile(y, 0.995))[0]
    rr = np.diff(peaks) / fs
    ok = (rr > 0.32) & (rr < 1.8)
    if ok.sum() < 8:
        return
    beats = start + (lo + (peaks[1:] + peaks[:-1]) / 2) / fs
    t = w.start + np.arange(0, w.duration, 0.1)
    hr = np.interp(t, beats[ok], 60 / rr[ok], left=np.nan, right=np.nan)
    w.wave("Belt", belt)
    w.wave("Heart rate (bpm)", (hr, 10, w.start), TEAL)
    if estimate.polarity is not None:
        w.title += f" ({estimate.polarity:+d})"
    diag.keep("schumann", float(estimate.polarity is not None) + estimate.confidence, w)


def write_scoreboard(out, table, mode):
    indexed = table.set_index(["dataset", "comparison", "metric"])
    rows = []
    sizes = {}

    def score(ds, comparison, metrics, prefix="", sample=""):
        vals = []
        for metric in metrics.split():
            key = ds, comparison, metric
            if key not in indexed.index:
                vals.append("—")
                continue
            r = indexed.loc[key]
            vals.append(f"{r.value:.0f}" if metric.endswith("_ms") else f"{r.value:.2f}")
            size = f"{int(r.n_units)} {r.unit}s"
            if metric == "roc_auc" or metric == "cohen_kappa":
                size += f", {int(r.n_observations)} runs"
            if metric in ("sensitivity", "motion_specificity", "dual_rip_accuracy"):
                size += f", {int(r.denominator)} events"
            sizes.setdefault(sample or ds, [])
            if size not in sizes[sample or ds]:
                sizes[sample or ds].append(size)
        return (prefix + " " if prefix else "") + " / ".join(vals)

    def row(name, truth, value, bar):
        sample = "<br>".join(k + " " + ", ".join(v) for k, v in sizes.items())
        rows.append([name, truth, value, bar, sample or "—"])
        sizes.clear()

    land = "f1 median_absolute_onset_error_ms"
    row(
        "Capnogram onsets",
        "CapnoBase rater",
        "<br>".join(score("capnobase", "rater:co2_start" + k, land, k) for k in ("exp", "insp")),
        "Rater onsets ±500 ms",
    )
    row(
        "Airflow onsets",
        "Canterbury publisher",
        score("canterbury", "publisher_inspiratory_index", land),
        "Publisher onsets ±500 ms",
    )
    row(
        "Belt-to-airflow landmarks",
        "Time-aligned spirometry",
        "<br>".join(
            score(ds, site + " RIP vs airflow", land, ds.upper() + " " + site)
            for ds in ("cpap", "peep")
            for site in ("chest", "abdomen")
        ),
        "Phrenic airflow onsets ±500 ms",
    )
    row(
        "Unknown-belt polarity",
        "Expansion sign · native orientation",
        "<br>".join(
            [
                score(
                    ds,
                    site + " / waveform alone / native",
                    "accuracy_among_resolved",
                    ds.upper() + " " + site,
                )
                for ds in ("cpap", "peep")
                for site in ("chest", "abdomen")
            ]
            + [
                "Coverage (%) "
                + ds
                + " "
                + " / ".join(
                    score(ds, "belt / " + m + " / native", "coverage_pct")
                    for m in ("waveform alone", "with ECG")
                )
                for ds in ("schumann", "fantasia")
            ]
        ),
        "Coverage without / with ECG",
    )
    reference = ("hcp", "Figure 4 reference", "selected_run_fraction")
    panel_size = (
        f" ({int(indexed.loc[reference].denominator):,} rated runs)" if reference in indexed.index else ""
    )
    for pattern, label in [
        ("deep_breath", "Isolated deep breaths"),
        ("burst", "Tapering bursts"),
    ]:

        def hcp(method, pattern=pattern):
            return (
                score("hcp", pattern + " / " + method, "sensitivity", sample="S1")
                + " / "
                + score(
                    "hcp",
                    pattern + " / " + method + " vs consensus",
                    "roc_auc",
                    sample="Concordant",
                )
            )

        row(
            label,
            "HCP Table S1 recall / Figure 4 concordant ROC-AUC" + panel_size,
            hcp("phrenic"),
            "Lynch belt "
            + hcp("lynch_belt")
            + "<br>JDP–CJL κ "
            + score(
                "hcp",
                pattern + " / JDP (paired runs) vs CJL",
                "cohen_kappa",
                sample="Paired",
            ),
        )
    row(
        "Motion rejection",
        "HCP marked motion controls",
        score("hcp", "phrenic", "motion_specificity"),
        "Lynch belt specificity " + score("hcp", "lynch_belt", "motion_specificity"),
    )
    row(
        "Cued breath-holds",
        "UCLA CNP / NKI-Rockland cue intervals",
        "<br>".join(
            score(
                ds,
                "belt vs cued hold",
                "f1 precision recall mean_absolute_onset_error_s",
                tag,
            )
            for ds, tag in [("ds000030", "UCLA"), ("nki_rockland", "NKI")]
        ),
        "F1 / precision / recall / onset MAE (s)",
    )
    row(
        "Apnoea / hypopnoea",
        "PSG-IPA consensus and UCDDB clinical labels",
        "<br>".join(
            [score("psg_ipa", f"phrenic vs {k}/12", "f1", f"{k}/12") for k in (9, 6)]
            + [score("ucddb", "apnoea/hypopnoea", "f1", "UCDDB")]
        ),
        "66-pair human F1 " + score("psg_ipa", "human inter-rater (66 pairs)", "f1"),
    )
    row(
        "Obstructive vs central",
        "UCDDB matched subtyped events",
        score("ucddb", "matched central/obstructive events", "dual_rip_accuracy"),
        "Clinical subtype accuracy",
    )
    row(
        "Periodic breathing",
        "UCDDB clinical intervals",
        score("ucddb", "periodic breathing", "f1"),
        "Clinical bout F1",
    )
    row(
        "Cortical arousal coupling",
        "CAP MCAP-A1 → A2 → A3",
        "<br>".join(
            label
            + " "
            + " → ".join(score("capslpdb", f"MCAP-A{i} / {kind}", "onset_enrichment") for i in (1, 2, 3))
            for label, kind in [("Burst", "tapering_burst"), ("Sigh", "sigh")]
        ),
        "Within-night expected enrichment 1.00",
    )
    lines = [
        f"# Detection scoreboard · {mode}",
        "",
        "Landmark cells give F1 / median absolute onset error (ms). A dash marks unavailable or suppressed evidence.",
        "",
        "| Capability | Reference | Phrenic | Comparator or scale | Evaluated sample |",
        "|---|---|---|---|---|",
        *["| " + " | ".join(r) + " |" for r in rows],
    ]
    (out / "SCOREBOARD.md").write_text("\n".join(lines) + "\n")


def draw_window(ax, w):
    for _, spans, color in w.shades:
        for a, b in spans:
            ax.axvspan(a, b, color=color, linewidth=0, zorder=0)
    labels, ticks = [], []
    for label, t, y, color, limits in w.traces:
        good = np.isfinite(y)
        if not good.any():
            continue
        lo, hi = limits if limits else (min(y[good]), max(y[good]))
        pos = -len(ticks)
        z = (y - lo) / (hi - lo) - 0.5 if hi > lo else y * 0
        if label.startswith("Votes"):
            ax.fill_between(t, pos - 0.415, pos + 0.83 * z, step="post", color=color, alpha=0.35)
            ax.step(t, pos + 0.83 * z, where="post", color=color, lw=0.7)
            ax.axhline(pos + 0.83 * (9 / 12 - 0.5), color=color, ls=":", lw=0.6)
        else:
            ax.plot(t, pos + 0.83 * z, color=color, lw=0.85)
        ticks.append(pos)
        labels.append(
            (label + (" (0–1)" if limits == (0, 1) else "")) if limits else f"{label}  [{lo:.3g}, {hi:.3g}]"
        )
    for label, spans, color in w.marks:
        pos = -len(ticks)
        if len(spans):
            points = spans[:, 0] == spans[:, 1]
            ax.scatter(
                spans[points, 0],
                np.full(points.sum(), pos),
                s=14,
                marker="^" if color in (GREEN, AMBER) else "|",
                color=color,
                clip_on=False,
            )
            ax.hlines(np.full((~points).sum(), pos), *spans[~points].T, color=color, lw=3)
        ticks.append(pos)
        labels.append(label)
    ax.set(
        yticks=ticks,
        yticklabels=labels,
        xlim=(0, w.duration),
        ylim=(-len(ticks) + 0.5, 0.65),
    )
    ax.tick_params(axis="y", length=0)
    ax.set_title(NAMES[w.dataset] + " · " + w.title, loc="left", fontweight="bold", fontsize=9)


def unavailable(ax, title):
    ax.set_title(title, loc="left", fontsize=9)
    ax.text(
        0.5,
        0.5,
        "No eligible example in this run",
        ha="center",
        va="center",
        transform=ax.transAxes,
        color=SLATE,
    )
    ax.set(xticks=[], yticks=[])


def render(out, diag, mode):
    from matplotlib import rc_context
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    out.mkdir(exist_ok=True)
    with rc_context(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.6,
            "xtick.major.size": 2.5,
        }
    ):
        for sheet, (title, slots) in SHEETS.items():
            fig = Figure(figsize=(12, 9), layout="constrained")
            FigureCanvasAgg(fig)
            fig.suptitle(
                title + "  ·  " + mode,
                x=0.01,
                ha="left",
                fontweight="bold",
                fontsize=15,
            )
            spontaneous = sheet == "events_spontaneous"
            residual = sheet in ("landmarks_airflow", "landmarks_capnogram")
            if spontaneous:
                grid = fig.add_gridspec(3, 2, width_ratios=[1.1, 1])
                axes = [fig.add_subplot(grid[i, 0]) for i in range(3)]
            else:
                grid = fig.add_gridspec(len(slots) + int(residual), 1)
                axes = [fig.add_subplot(grid[i]) for i in range(len(slots))]
            used = defaultdict(int)
            for ax, slot in zip(axes, slots):
                i = used[slot]
                if len(diag.slots[slot]) > i:
                    draw_window(ax, diag.slots[slot][i][1])
                else:
                    unavailable(ax, slot.capitalize())
                used[slot] += 1
            axes[-1].set_xlabel("Time in window (s)")
            if sheet == "landmarks_airflow":
                fig.supxlabel(
                    "Phase shading: inspiration (teal), expiration (blue-grey), end-volume dwells (grey).",
                    fontsize=8,
                )
            if residual:
                ax = fig.add_subplot(grid[-1])
                for (ds, label), counts in diag.histograms.items():
                    if ds == slots[0]:
                        insp = "insp" in label
                        ax.stairs(
                            counts,
                            BINS,
                            label="Inspiration" if insp else "Expiration",
                            color=TEAL if insp else AMBER,
                        )
                ax.axvline(0, lw=0.7, color=SLATE, ls="--")
                ax.set(
                    xlabel="Phrenic − reference onset (ms)",
                    ylabel="Matched onsets",
                    xlim=(-500, 500),
                )
                if ax.get_legend_handles_labels()[0]:
                    ax.legend(frameon=False, loc="upper right")
            if spontaneous:
                sub = grid[0, 1].subgridspec(3, 1, hspace=0.05)
                colors = {"burst": ORANGE, "deep_breath": TEAL, "motion": SLATE}
                profiles = [fig.add_subplot(sub[i]) for i in range(3)]
                profiles[0].set_title(
                    "HCP · participant median and IQR",
                    loc="left",
                    fontsize=9,
                    fontweight="bold",
                )
                for i, (ax, label) in enumerate(
                    zip(
                        profiles,
                        ("Envelope (RMS z)", "Burst probability", "Lynch covariance"),
                    )
                ):
                    for kind, (n, q) in diag.profiles.items():
                        ax.fill_between(ALIGNED, q[0, i], q[2, i], color=colors[kind], alpha=0.13)
                        ax.plot(ALIGNED, q[1, i], color=colors[kind], lw=1)
                    ax.axvline(0, color=SLATE, ls=":", lw=0.6)
                    ax.set(xlim=(-25, 55))
                    ax.set_ylabel(label, rotation=0, ha="right", va="center", fontsize=7)
                    if i < 2:
                        ax.tick_params(labelbottom=False)
                if diag.profiles:
                    profiles[0].legend(
                        [Line2D([], [], color=colors[k]) for k in diag.profiles],
                        [({"deep_breath":"Deep", "burst":"Burst", "motion":"Motion"}[k] + f" (n={v[0]})") for k, v in diag.profiles.items()],
                        frameon=False,
                        fontsize=7,
                        loc="lower center",
                        bbox_to_anchor=(.5, 1.30),
                        ncol=3,
                    )
                else:
                    profiles[1].text(
                        0.5,
                        0.6,
                        "Insufficient participant support",
                        transform=profiles[1].transAxes,
                        ha="center",
                    )
                profiles[-1].set_xlabel("Time from Table S1 onset (s)")
                for i, (pattern, label) in enumerate([("deep_breath", "Deep breath"), ("burst", "Burst")], 1):
                    subs = grid[i, 1].subgridspec(1, 2)
                    for j, system in enumerate(("phrenic", "lynch_belt")):
                        ax = fig.add_subplot(subs[j])
                        for vote in (0, 1):
                            entry = diag.distributions.get((pattern, system, vote))
                            if entry is None:
                                continue
                            n, q = entry
                            color = TEAL if vote else SLATE
                            ax.vlines(vote, q[0], q[4], color=color, lw=1)
                            ax.vlines(vote, q[1], q[3], color=color, lw=9)
                            ax.scatter(
                                vote, q[2], facecolor="white", edgecolor=color, marker="o", s=15, zorder=3
                            )
                            ax.text(
                                vote,
                                0.02,
                                f"n={n}",
                                transform=ax.get_xaxis_transform(),
                                ha="center",
                                fontsize=7,
                            )
                        ax.set(
                            title=label + " · " + system.replace("_", " "),
                            xticks=[0, 1],
                            xticklabels=["Absent", "Present"],
                            xlim=(-0.6, 1.6),
                            xlabel="Concordant rating",
                            ylabel="Run score" if j == 0 else "",
                        )
                        ax.margins(y=0.18)
                fig.supxlabel(
                    "HCP score bars show the median, IQR and 10th–90th percentiles.",
                    fontsize=8,
                )
            fig.savefig(out / ("sniff_" + sheet + ".png"), dpi=160)
            fig.clear()
