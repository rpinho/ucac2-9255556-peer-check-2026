#!/usr/bin/env python3
"""
Blind multi-catalog data fetcher for UCAC2 9255556.
Uses CfA VizieR ASU-TSV mirror (fast, indexed), ESA Gaia Archive TAP,
and SIMBAD TAP. Logs SHA-256 checksums, exact query URLs/ADQL, and row
counts to data/metadata/manifest.json without printing target scientific values.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import requests

VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
SIMBAD_TAP = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"

TIMEOUT = 30
HEADERS = {"User-Agent": "ucac2-9255556-independent-audit/1.0"}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def parse_asu_tsv(raw: bytes) -> Tuple[List[str], List[Dict[str, str]]]:
    """Parse VizieR asu-tsv output (skipping # comments, unit line, and --- separator)."""
    text = raw.decode("utf-8", errors="replace")
    data_lines = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    if len(data_lines) < 3:
        return [], []
    # Find header / separator block: header, units, dashes
    sep_idx = None
    for i in range(min(6, len(data_lines))):
        if set(data_lines[i].replace("\t", "").replace(" ", "")) <= {"-"}:
            sep_idx = i
            break
    if sep_idx is None or sep_idx < 1:
        return [], []
    header = [c.strip() for c in data_lines[0].split("\t")]
    rows: List[Dict[str, str]] = []
    for ln in data_lines[sep_idx + 1:]:
        vals = [v.strip() for v in ln.split("\t")]
        if len(vals) < len(header):
            vals.extend([""] * (len(header) - len(vals)))
        rows.append(dict(zip(header, vals[:len(header)])))
    return header, rows


def vizier_asu_query(params: Dict[str, str], retries: int = 3) -> Tuple[Optional[bytes], Optional[str]]:
    last_err = None
    for attempt in range(retries):
        try:
            r = requests.get(VIZIER_ASU, params=params, headers=HEADERS, timeout=TIMEOUT)
            if r.status_code == 200:
                return r.content, None
            last_err = f"HTTP {r.status_code}: {r.text[:200]}"
        except Exception as exc:
            last_err = str(exc)
        time.sleep(1.0 * (attempt + 1))
    return None, last_err


def tap_query_csv(endpoint: str, adql: str, retries: int = 3) -> Tuple[Optional[bytes], Optional[str]]:
    params = {
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "csv",
        "QUERY": adql,
    }
    last_err = None
    for attempt in range(retries):
        try:
            r = requests.post(endpoint, data=params, headers=HEADERS, timeout=TIMEOUT)
            if r.status_code == 200 and not r.text.lstrip().startswith("<VOTABLE") and not r.text.lstrip().startswith("<html"):
                return r.content, None
            last_err = f"HTTP {r.status_code}: {r.text[:200].strip()}"
        except Exception as exc:
            last_err = str(exc)
        time.sleep(1.0 * (attempt + 1))
    return None, last_err


def count_csv_rows(raw: bytes) -> Tuple[int, List[str]]:
    text = raw.decode("utf-8", errors="replace")
    reader = csv.reader(io.StringIO(text))
    rows = list(reader)
    if not rows:
        return 0, []
    return max(0, len(rows) - 1), rows[0]


def parse_first_csv_row(raw: bytes) -> Optional[Dict[str, str]]:
    text = raw.decode("utf-8", errors="replace")
    reader = csv.DictReader(io.StringIO(text))
    for row in reader:
        return dict(row)
    return None


def resolve_ucac2_coords(raw_dir: Path, manifest: Dict[str, Any]) -> Tuple[float, float]:
    params = {
        "-source": "I/289/out",
        "2UCAC": "9255556",
        "-out.all": "1",
    }
    raw, err = vizier_asu_query(params)
    if raw is None:
        raise RuntimeError(f"Failed to resolve UCAC2 9255556 via VizieR ASU: {err}")

    cols, rows = parse_asu_tsv(raw)
    if not rows:
        raise RuntimeError("UCAC2 9255556 returned 0 rows from I/289/out")

    out_path = raw_dir / "vizier_ucac2.tsv"
    out_path.write_bytes(raw)
    manifest["queries"].append({
        "name": "vizier_ucac2",
        "endpoint": VIZIER_ASU,
        "params": params,
        "file": out_path.name,
        "status": "ok",
        "rows": len(rows),
        "columns": cols,
        "sha256": sha256_bytes(raw),
        "bytes": len(raw),
    })

    row = rows[0]
    ra = float(row.get("RAJ2000") or row.get("_RAJ2000"))
    dec = float(row.get("DEJ2000") or row.get("_DEJ2000"))
    return ra, dec


def run_catalog_queries(ra: float, dec: float, raw_dir: Path, manifest: Dict[str, Any]) -> None:
    r15_deg = 15.0 / 3600.0
    r30_deg = 30.0 / 3600.0
    coord_str = f"{ra:.8f} {dec:+.8f}"

    # 1. ESA Gaia Archive TAP queries
    gaia_queries = [
        (
            "gaia_dr3_source_30arcsec",
            GAIA_TAP,
            f"SELECT *, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.8f}, {dec:.8f}))*3600.0 AS sep_arcsec "
            f"FROM gaiadr3.gaia_source "
            f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.8f}, {dec:.8f}, {r30_deg:.8f})) "
            f"ORDER BY sep_arcsec ASC",
        ),
        (
            "gaia_dr2_source_15arcsec",
            GAIA_TAP,
            f"SELECT *, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.8f}, {dec:.8f}))*3600.0 AS sep_arcsec "
            f"FROM gaiadr2.gaia_source "
            f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.8f}, {dec:.8f}, {r15_deg:.8f})) "
            f"ORDER BY sep_arcsec ASC",
        ),
        (
            "gaia_dr1_source_15arcsec",
            GAIA_TAP,
            f"SELECT *, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.8f}, {dec:.8f}))*3600.0 AS sep_arcsec "
            f"FROM gaiadr1.gaia_source "
            f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.8f}, {dec:.8f}, {r15_deg:.8f})) "
            f"ORDER BY sep_arcsec ASC",
        ),
        (
            "gaia_dr1_tgas_30arcsec",
            GAIA_TAP,
            f"SELECT *, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.8f}, {dec:.8f}))*3600.0 AS sep_arcsec "
            f"FROM gaiadr1.tgas_source "
            f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.8f}, {dec:.8f}, {r30_deg:.8f})) "
            f"ORDER BY sep_arcsec ASC",
        ),
    ]

    gaia_source_id: Optional[str] = None
    for name, endpoint, adql in gaia_queries:
        raw, err = tap_query_csv(endpoint, adql)
        if raw is not None:
            out_path = raw_dir / f"{name}.csv"
            out_path.write_bytes(raw)
            nrows, cols = count_csv_rows(raw)
            manifest["queries"].append({
                "name": name,
                "endpoint": endpoint,
                "adql": adql,
                "file": out_path.name,
                "status": "ok",
                "rows": nrows,
                "columns": cols,
                "sha256": sha256_bytes(raw),
                "bytes": len(raw),
            })
            if name == "gaia_dr3_source_30arcsec" and nrows > 0:
                first = parse_first_csv_row(raw)
                if first and "source_id" in first:
                    gaia_source_id = first["source_id"]
        else:
            manifest["queries"].append({
                "name": name,
                "endpoint": endpoint,
                "adql": adql,
                "status": "error",
                "error": err,
            })

    if gaia_source_id:
        aux_tables = [
            ("gaia_dr3_nss_two_body_orbit", "gaiadr3.nss_two_body_orbit"),
            ("gaia_dr3_nss_acceleration_astro", "gaiadr3.nss_acceleration_astro"),
            ("gaia_dr3_nss_non_linear_spectro", "gaiadr3.nss_non_linear_spectro"),
            ("gaia_dr3_astrophysical_parameters", "gaiadr3.astrophysical_parameters"),
            ("gaia_dr3_astrophysical_parameters_supp", "gaiadr3.astrophysical_parameters_supp"),
            ("gaia_dr3_vari_summary", "gaiadr3.vari_summary"),
            ("gaia_dr3_binary_masses", "gaiadr3.binary_masses"),
        ]
        for name, table in aux_tables:
            adql = f"SELECT * FROM {table} WHERE source_id = {gaia_source_id}"
            raw, err = tap_query_csv(GAIA_TAP, adql)
            if raw is not None:
                out_path = raw_dir / f"{name}.csv"
                out_path.write_bytes(raw)
                nrows, cols = count_csv_rows(raw)
                manifest["queries"].append({
                    "name": name,
                    "endpoint": GAIA_TAP,
                    "adql": adql,
                    "file": out_path.name,
                    "status": "ok",
                    "rows": nrows,
                    "columns": cols,
                    "sha256": sha256_bytes(raw),
                    "bytes": len(raw),
                })
            else:
                manifest["queries"].append({
                    "name": name,
                    "endpoint": GAIA_TAP,
                    "adql": adql,
                    "status": "error",
                    "error": err,
                })

    # 2. VizieR ASU-TSV multi-epoch astrometry, photometry, spectroscopy, X-ray, variability
    vizier_catalogs = [
        ("vizier_gaiadr3_30arcsec", "I/355/gaiadr3", 30),
        ("vizier_gaiadr3_paramp", "I/355/paramp", 15),
        ("vizier_gaiadr2_15arcsec", "I/345/gaia2", 15),
        ("vizier_gaiadr1_15arcsec", "I/337/gaia", 15),
        ("vizier_gaiadr3_vari", "I/358/vclassre", 15),
        ("vizier_gaiadr3_nss_sb1", "I/357/tbosb1", 15),
        ("vizier_ucac4", "I/322A/out", 15),
        ("vizier_tycho2", "I/259/tyc2", 30),
        ("vizier_hip1", "I/239/hip_main", 30),
        ("vizier_hip2", "I/311/hip2", 30),
        ("vizier_2mass", "II/246/out", 15),
        ("vizier_allwise", "II/328/allwise", 15),
        ("vizier_catwise2020", "II/365/catwise", 15),
        ("vizier_ps1", "II/349/ps1", 15),
        ("vizier_skymapper_dr4", "II/379/smssdr4", 15),
        ("vizier_galex_ais", "II/335/galex_ais", 30),
        ("vizier_tic82", "IV/39/tic82", 15),
        ("vizier_apass9", "II/336/apass9", 15),
        ("vizier_denis", "B/denis/denis", 15),
        ("vizier_usnob1", "I/284/out", 15),
        ("vizier_ppmxl", "I/317/sample", 15),
        ("vizier_xmm_4xmm_dr13", "IX/69/xmm4d13s", 60),
        ("vizier_chandra_csc21", "IX/70/csc21", 60),
        ("vizier_erosita_erass1", "J/A+A/682/A34/erass1-m", 60),
        ("vizier_rosat_2rxs", "J/A+A/588/A103/cat2rxs", 60),
        ("vizier_asassn_var", "II/366/catv2021", 30),
        ("vizier_ztf_var", "J/ApJS/249/18/table2", 30),
        ("vizier_rave_dr6", "III/283/rave6dr", 15),
        ("vizier_galah_dr3", "J/MNRAS/506/150/catalog", 15),
        ("vizier_apogee_dr17", "III/286/catalog", 15),
        ("vizier_lamost_dr7", "V/156/dr7lrs", 15),
        ("vizier_kervella_pma", "J/A+A/657/A7/tablea1", 30),
        ("vizier_brandt_hgca", "J/ApJS/254/42/table4", 30),
        ("vizier_bailerjones_edr3", "I/352/gedr3dis", 15),
        ("vizier_gaiadr3_nss_tbo", "I/357/tbooc", 15),
        ("vizier_gaiadr3_nss_acc7", "I/357/acc7", 15),
        ("vizier_gaiadr3_nss_acc9", "I/357/acc9", 15),
    ]

    for name, source, rad_arcsec in vizier_catalogs:
        params = {
            "-source": source,
            "-c": coord_str,
            "-c.rs": str(rad_arcsec),
            "-out.all": "1",
            "-out.max": "20",
        }
        raw, err = vizier_asu_query(params)
        if raw is not None:
            out_path = raw_dir / f"{name}.tsv"
            out_path.write_bytes(raw)
            cols, rows = parse_asu_tsv(raw)
            manifest["queries"].append({
                "name": name,
                "endpoint": VIZIER_ASU,
                "params": params,
                "file": out_path.name,
                "status": "ok",
                "rows": len(rows),
                "columns": cols,
                "sha256": sha256_bytes(raw),
                "bytes": len(raw),
            })
        else:
            manifest["queries"].append({
                "name": name,
                "endpoint": VIZIER_ASU,
                "params": params,
                "status": "error",
                "error": err,
            })

    # 3. SIMBAD TAP
    adql_simbad = (
        f"SELECT main_id, otype, ra, dec, pmra, pmdec, plx_value, rvz_radvel, sp_type, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.8f}, {dec:.8f}))*3600.0 AS sep_arcsec "
        f"FROM basic "
        f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.8f}, {dec:.8f}, {r30_deg:.8f})) "
        f"ORDER BY sep_arcsec ASC"
    )
    raw, err = tap_query_csv(SIMBAD_TAP, adql_simbad)
    if raw is not None:
        out_path = raw_dir / "simbad_basic_30arcsec.csv"
        out_path.write_bytes(raw)
        nrows, cols = count_csv_rows(raw)
        manifest["queries"].append({
            "name": "simbad_basic_30arcsec",
            "endpoint": SIMBAD_TAP,
            "adql": adql_simbad,
            "file": out_path.name,
            "status": "ok",
            "rows": nrows,
            "columns": cols,
            "sha256": sha256_bytes(raw),
            "bytes": len(raw),
        })
    else:
        manifest["queries"].append({
            "name": "simbad_basic_30arcsec",
            "endpoint": SIMBAD_TAP,
            "adql": adql_simbad,
            "status": "error",
            "error": err,
        })


def main() -> int:
    parser = argparse.ArgumentParser(description="Blind multi-catalog fetcher for UCAC2 9255556")
    parser.add_argument("--out-dir", type=Path, default=Path("data"))
    parser.add_argument("--blind", action="store_true", default=True)
    args = parser.parse_args()

    raw_dir = args.out_dir / "raw"
    meta_dir = args.out_dir / "metadata"
    raw_dir.mkdir(parents=True, exist_ok=True)
    meta_dir.mkdir(parents=True, exist_ok=True)

    manifest: Dict[str, Any] = {
        "target": "UCAC2 9255556",
        "fetched_utc": datetime.now(timezone.utc).isoformat(),
        "blind_mode": bool(args.blind),
        "queries": [],
    }

    ra, dec = resolve_ucac2_coords(raw_dir, manifest)
    run_catalog_queries(ra, dec, raw_dir, manifest)

    manifest_path = meta_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")

    # Blind summary ONLY (zero scientific values printed)
    ok_count = sum(1 for q in manifest["queries"] if q["status"] == "ok")
    err_count = sum(1 for q in manifest["queries"] if q["status"] != "ok")
    print(f"Fetch complete: {ok_count} ok, {err_count} errors. Manifest: {manifest_path}")
    for q in manifest["queries"]:
        if q["status"] == "ok":
            print(f"  [OK ] {q['name']:38s} rows={q['rows']:3d}  sha256={q['sha256'][:12]}")
        else:
            print(f"  [ERR] {q['name']:38s} err={str(q.get('error', ''))[:80]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
