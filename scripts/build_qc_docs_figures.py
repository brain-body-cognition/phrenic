#!/usr/bin/env python3
"""Deterministically regenerate all real open-licence QC documentation figures in docs/figures/.

Requires local downloads of two open-licence PhysioNet datasets:
  - BIDMC PPG and Respiration Dataset (https://physionet.org/content/bidmc/1.0.0/)
  - Canterbury PEEP Development Dataset (https://physionet.org/content/peep-development/1.0.0/)

Usage:
  python scripts/build_qc_docs_figures.py \
      --bidmc-dir /path/to/bidmc_csv \
      --peep-dir /path/to/peep-development/1.0.0/Processed_Dataset
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import phrenic


def _parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--bidmc-dir",
        type=Path,
        default=Path("/Users/sl/projects/breathalyse/data/raw/bidmc-legacy-csv/bidmc_csv"),
        help="Directory containing bidmc_*_Signals.csv files.",
    )
    p.add_argument(
        "--peep-dir",
        type=Path,
        default=Path("/Users/sl/projects/breathalyse/data/raw/peep-development/1.0.0/Processed_Dataset"),
        help="Directory containing ProcessedData_Subject*.csv files.",
    )
    p.add_argument(
        "--out-dir",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "docs" / "figures",
        help="Output figure directory (default: docs/figures).",
    )
    return p.parse_args()


def main() -> None:
    args = _parse_args()
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)

    # 1. PEEP Subject 01: multi-channel airflow + chest + abdomen + 980-1060 s dropout zoom.
    peep01 = args.peep_dir / "ProcessedData_Subject01.csv"
    if not peep01.is_file():
        raise FileNotFoundError(f"Missing PEEP Subject 01 file: {peep01}")
    pdf = pd.read_csv(peep01)
    pt = pdf["Time [s]"].dropna().to_numpy(float)
    n_p = len(pt)
    pfs = (n_p - 1) / (pt[-1] - pt[0])
    r_peep = phrenic.detect_respiration(
        {
            "airflow": (pdf["Flow [L/s]"].iloc[:n_p].to_numpy(float), pfs),
            "chest": (pdf["Chest [mm]"].iloc[:n_p].to_numpy(float), pfs),
            "abdomen": (pdf["Abd [mm]"].iloc[:n_p].to_numpy(float), pfs),
        },
        run_id="PEEP_Subject01",
    )
    r_peep.plot_spectral(out / "qc_spectral_peep_multichannel.png", primary_label="airflow (PEEP S01)")
    r_peep.inspect_window(
        980.0,
        1060.0,
        output_path=out / "qc_window_peep_dropout.png",
        title="Real trace window inspection (PEEP Subject 01: clean breathing → signal dropout at 1025 s)",
    )

    # 2. BIDMC15: cardiorespiratory impedance + ECG + PPG.
    bidmc15 = args.bidmc_dir / "bidmc_15_Signals.csv"
    if not bidmc15.is_file():
        raise FileNotFoundError(f"Missing BIDMC15 file: {bidmc15}")
    bdf = pd.read_csv(bidmc15)
    bdf.columns = [c.strip() for c in bdf.columns]
    bt = bdf["Time [s]"].to_numpy(float)
    bfs = (len(bt) - 1) / (bt[-1] - bt[0])
    r_bid = phrenic.detect_respiration(
        {
            "impedance": (bdf["RESP"].to_numpy(float), bfs),
            "ecg": (bdf["II"].to_numpy(float), bfs),
            "ppg": (bdf["PLETH"].to_numpy(float), bfs),
        },
        run_id="bidmc_15",
    )
    r_bid.plot_spectral(out / "qc_spectral_bidmc_cardiorespiratory.png", primary_label="impedance (BIDMC15)")

    # 3. BIDMC Cohort 5x5 contact sheets (all available bidmc_*_Signals.csv).
    signal_files = sorted(args.bidmc_dir.glob("bidmc_*_Signals.csv"))
    records = []
    for fpath in signal_files:
        df = pd.read_csv(fpath)
        df.columns = [c.strip() for c in df.columns]
        if "RESP" not in df.columns:
            continue
        t_raw = df["Time [s]"].to_numpy(float)
        fs = (len(t_raw) - 1) / (t_raw[-1] - t_raw[0])
        rid = fpath.stem.replace("_Signals", "")
        res = phrenic.detect_respiration({"impedance": (df["RESP"].to_numpy(float), fs)}, run_id=rid)
        records.append(phrenic.qc_record(res, run_id=rid, max_trace_window_s=60.0))

    if not records:
        raise RuntimeError(f"No BIDMC signal files found in {args.bidmc_dir}")

    ordered = sorted(
        records,
        key=lambda d: (
            {"unusable": 0, "warning": 1, "advisory": 2, "pass": 3}[d.status],
            d.sqi_mean if d.sqi_mean is not None else -1.0,
        ),
    )
    for kind, fname, title in (
        (
            "trace",
            "qc_cohort_contact_traces.png",
            "Cohort 5×5 Contact Sheet — Capped-Window Breathing Traces (≤60 s, BIDMC ICU, worst-first)",
        ),
        (
            "spectrogram",
            "qc_cohort_contact_spectrogram.png",
            "Cohort 5×5 Contact Sheet — Full-Run Spectrograms & Continuous SQI (BIDMC ICU, worst-first)",
        ),
        (
            "spectral",
            "qc_cohort_contact_spectral.png",
            "Cohort 5×5 Contact Sheet — Log-Frequency Spectra & Rate SD Flags (BIDMC ICU, worst-first)",
        ),
    ):
        fig = phrenic.render_cohort_contact_sheet(ordered, kind=kind, title=title)
        fig.savefig(out / fname, dpi=155, facecolor=fig.get_facecolor())

    print(f"Regenerated 6 real open-licence QC docs figures in {out} (phrenic v{phrenic.__version__}).")
    print(phrenic.cohort_qc_methods_summary(records))


if __name__ == "__main__":
    main()

