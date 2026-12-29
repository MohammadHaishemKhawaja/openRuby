"""
OpenRuby v5 Portable Anti-Data-Leakage Governance & Pre-Unblinding Lock Guard
=============================================================================
Standalone repository version of `v5_governance_guard.py` using repo-relative
paths so cryptographic SHA-256 verification and all 177+ permanent clinical
trial quarantine checks run identically on any machine or GitHub Actions runner.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
from datetime import datetime, timezone
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
SIM_DIR = REPO_ROOT / "simulator"
VAL_DIR = SIM_DIR / "validation"
GOV_DIR = REPO_ROOT / "governance"
QUARANTINE_JSON = GOV_DIR / "PERMANENT_CLINICAL_TRIAL_QUARANTINE_REGISTRY.json"

ORIGINAL_ACCEPTANCE_THRESHOLDS = {
    "max_mae_inflam_pct_pts": 16.0,
    "max_mae_erosion_pct_pts": 18.0,
    "max_mae_jsn_pct_pts": 18.0,
    "max_mae_remission_pct_pts": 16.0,
    "requires_all_regression_tests_pass": True,
}

REQUIRED_ENDPOINT_KEYS = {
    "primary_inflam_metric",
    "primary_erosion_metric",
    "primary_jsn_metric",
    "primary_remission_metric",
}

ADDITIONAL_PRE_V5_EXCLUDED_NCTS = {
    "NCT01039688": "ORAL Start (Study RA-VI) — mTSS table observed in openFDA Xeljanz label during v4 audit.",
    "NCT01521923": "C-EARLY Period 2 — continuation of quarantined C-EARLY (NCT01519791).",
}

_NCT_RE = re.compile(r"\bNCT\d{8}\b")


def sha256_file(path: str | os.PathLike) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_v5_pre_lock_quarantine() -> dict[str, str]:
    merged = dict(ADDITIONAL_PRE_V5_EXCLUDED_NCTS)
    if QUARANTINE_JSON.exists():
        reg = json.loads(QUARANTINE_JSON.read_text(encoding="utf-8"))
        for section in ("tier1_outcome_unblinded", "tier2_metadata_or_lit_accessed"):
            for nct, reason in reg.get(section, {}).items():
                merged.setdefault(nct, reason)
    return merged


def scan_historical_workspace_ncts(repo_root: str | os.PathLike = REPO_ROOT) -> dict[str, str]:
    """
    Scans preserved pre-v5 archived papers and audit evidence inside the repository
    (excluding post-v5 reporting files) for any historically accessed NCT IDs.
    """
    root = Path(repo_root)
    hits: dict[str, str] = {}
    scan_dirs = [
        root / "audit_evidence",
        root / "papers" / "archive",
    ]
    post_v5_filenames = {
        "V5_MECHANISTIC_REBUILD_AND_UNTOUCHED_VALIDATION_REPORT.md",
        "README.md",
    }
    for sdir in scan_dirs:
        if not sdir.exists():
            continue
        for fp in sdir.rglob("*"):
            if not fp.is_file():
                continue
            if fp.suffix not in (".py", ".json", ".csv", ".md", ".txt"):
                continue
            if fp.name in post_v5_filenames or fp.name.startswith("PERMANENT_CLINICAL_TRIAL_QUARANTINE"):
                continue
            try:
                txt = fp.read_text(encoding="utf-8", errors="ignore")
            except OSError:
                continue
            for nct in _NCT_RE.findall(txt):
                if nct == "NCT99999999":
                    continue
                hits.setdefault(nct, f"Historically detected in {fp.relative_to(root)}")
    return hits


def assert_v5_holdout_clean(nct_ids) -> None:
    blacklist = load_v5_pre_lock_quarantine()
    for k, v in scan_historical_workspace_ncts().items():
        blacklist.setdefault(k, v)
    overlap = set(nct_ids).intersection(blacklist.keys())
    if overlap:
        details = [f"{k}: {blacklist[k]}" for k in sorted(overlap)]
        raise PermissionError(
            f"LEAK-01 VIOLATION: Quarantined/previously accessed trials barred from v5 holdout: {details}"
        )


def create_v5_pre_unblinding_lock(
    lock_path: str | os.PathLike,
    simulator_path: str | os.PathLike,
    predictions_csv_path: str | os.PathLike,
    holdout_trials_spec: list,
    acceptance_thresholds: dict | None = None,
) -> dict:
    if os.path.exists(lock_path):
        raise FileExistsError(
            f"LEAK-02 VIOLATION: Pre-unblinding lock {lock_path} already exists! Re-locking prohibited."
        )
    thresh = acceptance_thresholds or ORIGINAL_ACCEPTANCE_THRESHOLDS
    for k in ("max_mae_inflam_pct_pts", "max_mae_erosion_pct_pts", "max_mae_jsn_pct_pts", "max_mae_remission_pct_pts"):
        if thresh.get(k) != ORIGINAL_ACCEPTANCE_THRESHOLDS[k]:
            raise ValueError(
                f"GATE-TAMPER VIOLATION: Threshold {k}={thresh.get(k)} differs from original {ORIGINAL_ACCEPTANCE_THRESHOLDS[k]}!"
            )

    nct_ids = [t["nct_id"] for t in holdout_trials_spec]
    assert_v5_holdout_clean(nct_ids)

    for t in holdout_trials_spec:
        missing = REQUIRED_ENDPOINT_KEYS - set(t.get("locked_endpoints", {}).keys())
        if missing:
            raise ValueError(f"LEAK-03 VIOLATION: Trial {t.get('nct_id')} missing pre-registered endpoints: {missing}")

    payload = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "status": "V5_PRE_UNBLINDING_IMMUTABLE_LOCK",
        "simulator_path": str(simulator_path),
        "simulator_sha256": sha256_file(simulator_path),
        "predictions_csv_path": str(predictions_csv_path),
        "predictions_sha256": sha256_file(predictions_csv_path),
        "quarantine_registry_count": len(load_v5_pre_lock_quarantine()),
        "holdout_trials_spec": holdout_trials_spec,
        "acceptance_thresholds": thresh,
        "unblinding_executed": False,
        "validation_passed": None,
        "discovery_unlocked": False,
    }
    Path(lock_path).write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return payload


def _resolve_locked_path(raw_path: str, fallback_candidates: list[Path]) -> Path:
    """Resolve a locked file path portably without altering the frozen lockfile JSON."""
    p = Path(raw_path)
    if p.exists():
        return p
    base = Path(raw_path.replace("\\", "/")).name
    for cand in fallback_candidates:
        if cand.name == base and cand.exists():
            return cand
    raise FileNotFoundError(f"Locked artifact not found at {raw_path} or repo fallbacks {fallback_candidates}")


def verify_v5_lock_integrity(lock_path: str | os.PathLike) -> dict:
    lp = Path(lock_path)
    if not lp.exists():
        raise FileNotFoundError(f"Missing v5 lockfile: {lock_path}")
    lock = json.loads(lp.read_text(encoding="utf-8"))

    sim_file = _resolve_locked_path(
        lock["simulator_path"],
        [SIM_DIR / "v5_mechanistic_pkpd_qsp.py", lp.parent / Path(lock["simulator_path"].replace("\\", "/")).name],
    )
    pred_file = _resolve_locked_path(
        lock["predictions_csv_path"],
        [VAL_DIR / "v5_blinded_holdout_predictions_LOCKED.csv", lp.parent / Path(lock["predictions_csv_path"].replace("\\", "/")).name],
    )

    if sha256_file(sim_file) != lock["simulator_sha256"]:
        raise RuntimeError("TAMPER DETECTED: v5 simulator modified after pre-unblinding lock!")
    if sha256_file(pred_file) != lock["predictions_sha256"]:
        raise RuntimeError("TAMPER DETECTED: v5 blinded predictions CSV modified after lock!")

    hist = scan_historical_workspace_ncts()
    pre_v5_overlap = set(t["nct_id"] for t in lock["holdout_trials_spec"]).intersection(hist.keys())
    if pre_v5_overlap:
        raise PermissionError(f"LEAK-01 VIOLATION: v5 lock overlaps historical pre-v5 trials: {sorted(pre_v5_overlap)}")
    return lock


def assert_v5_discovery_unlocked(gate_status_path: str | os.PathLike) -> None:
    gp = Path(gate_status_path)
    if not gp.exists():
        raise PermissionError("CANDIDATE DISCOVERY BLOCKED: v5 external validation not completed.")
    st = json.loads(gp.read_text(encoding="utf-8"))
    if not st.get("regression_tests_passed") or not st.get("external_validation_passed") or not st.get("discovery_unlocked"):
        raise PermissionError(
            f"CANDIDATE DISCOVERY BLOCKED: v5 discovery gate remains locked ({st})."
        )
