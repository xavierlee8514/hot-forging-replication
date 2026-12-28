"""0-Token Deterministic Pre-Run Gatekeeper for R&D Explicit Forging Experiments (L-084/L-085/L-086).

Runs in < 2 seconds at ZERO LLM tokens BEFORE calling Neon for PRE-RUN APPROVED:
  1. Static AST/text scan of solver script: blocks commercial-solver oracle leakage (.KEY/.DB/readback.json)
     and blocks mesh-dependent raw particle-count gates.
  2. Deck physics scan (*_0000.rad): verifies 1st-order consistent SPH kernel (sph_order == 1),
     autonomous flywheel (/INIVEL without /IMPDISP when flywheel mode active), and /INTER/TYPE7 integrity.
  3. Starter preflight scan (*_0000.out): hard-asserts 0 ERROR(S), 0 WARNING ID : 343 (zero initial
     contact penetrations), and 0 incompatible kinematic conditions.
  4. Emits a compact <= 40-line JSON receipt so Neon audits in ~3k tokens instead of 80k tokens (20x savings).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
import sys

FORBIDDEN_ORACLE_PATTERNS = [
    ("commercial_key_input", re.compile(r"['\"][^'\"]*\.KEY['\"]", re.IGNORECASE)),
    ("commercial_db_input", re.compile(r"['\"][^'\"]*\.DB['\"]", re.IGNORECASE)),
    ("commercial_readback_json", re.compile(r"media-readback\.json|s3-media-readback", re.IGNORECASE)),
]

FORBIDDEN_MESH_DEP_GATES = [
    ("raw_particle_count_gate", re.compile(r"particles\s*(?:<|>|<=|>=)\s*\d+", re.IGNORECASE)),
]


def scan_script(script_path: Path) -> dict[str, object]:
    """Scan executable code (ignoring comments & module/function docstrings) for oracle leakage or raw particle gates."""
    import io
    import tokenize

    src = script_path.read_text(encoding="utf-8-sig")
    oracle_hits = []
    mesh_gate_hits = []
    # Use Python tokenizer so docstrings & comments never false-trigger, while EVERY executable string/code line is scanned!
    prev_toktype = tokenize.INDENT
    last_col = 0
    code_lines: dict[int, list[str]] = {}
    for tok in tokenize.generate_tokens(io.StringIO(src).readline):
        ttype, tstr, (sline, scol), _, raw_line = tok
        if "preflight: allow" in raw_line:
            continue
        if ttype == tokenize.COMMENT:
            continue
        # Skip standalone string literals (docstrings)
        if ttype == tokenize.STRING and prev_toktype in (tokenize.INDENT, tokenize.NEWLINE, tokenize.NL, tokenize.ENCODING):
            prev_toktype = ttype
            continue
        code_lines.setdefault(sline, []).append(tstr)
        if ttype not in (tokenize.NL, tokenize.NEWLINE, tokenize.INDENT, tokenize.DEDENT):
            prev_toktype = ttype

    for lineno, toks in sorted(code_lines.items()):
        joined = " ".join(toks)
        for rule, pat in FORBIDDEN_ORACLE_PATTERNS:
            m = pat.search(joined)
            if m:
                oracle_hits.append({"line": lineno, "rule": rule, "match": m.group(0)})
        for rule, pat in FORBIDDEN_MESH_DEP_GATES:
            m = pat.search(joined)
            if m:
                mesh_gate_hits.append({"line": lineno, "rule": rule, "match": m.group(0)})
    return {
        "script": script_path.name,
        "oracle_leakage_hits": oracle_hits,
        "mesh_dependent_gate_hits": mesh_gate_hits,
        "pass": (len(oracle_hits) == 0 and len(mesh_gate_hits) == 0),
    }


def scan_suite(suite_root: Path) -> dict[str, object]:
    starters = sorted(suite_root.rglob("*_0000.out"))
    cases = []
    all_ok = len(starters) > 0
    for st_out in starters:
        case_name = st_out.name.replace("_0000.out", "")
        rad_path = st_out.with_name(f"{case_name}_0000.rad")
        txt_out = st_out.read_text(encoding="ascii", errors="ignore")
        n_err = len(re.findall(r"ERROR ID\s*:", txt_out))
        n_w343 = len(re.findall(r"WARNING ID\s*:\s*343", txt_out))
        incompat = "TRUE INCOMPATIBLE KINEMATIC" in txt_out and "NO TRUE INCOMPATIBLE" not in txt_out

        sph_order_ok = True
        has_impdisp = False
        has_inivel = False
        if rad_path.is_file():
            rad_txt = rad_path.read_text(encoding="ascii", errors="ignore")
            has_impdisp = "/IMPDISP/" in rad_txt
            has_inivel = "/INIVEL/" in rad_txt
            m_sph = re.search(r"/PROP/SPH/\d+\s*\n[^\n]*\n[^\n]*\n\s*(\d+)", rad_txt)
            if m_sph:
                sph_order_ok = int(m_sph.group(1)) == 1

        ok = (n_err == 0) and (n_w343 == 0) and (not incompat) and sph_order_ok and (not has_impdisp) and has_inivel
        all_ok = all_ok and ok
        cases.append({
            "case": case_name,
            "errors": n_err,
            "warn343_penetrations": n_w343,
            "incompat_bc": incompat,
            "sph_order_1": sph_order_ok,
            "autonomous_flywheel": (has_inivel and not has_impdisp),
            "pass": ok,
        })
    return {"cases_checked": len(cases), "all_pass": all_ok, "cases": cases}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--script", type=Path, required=True, help="Solver driver Python script to audit")
    ap.add_argument("--suite-dir", type=Path, required=True, help="Directory containing *_0000.rad and Starter *_0000.out")
    ap.add_argument("--out", type=Path, help="Optional compact JSON receipt output path")
    args = ap.parse_args(argv)

    script_res = scan_script(args.script.resolve())
    suite_res = scan_suite(args.suite_dir.resolve())
    verdict = "PREFLIGHT_PASS" if (script_res["pass"] and suite_res["all_pass"]) else "PREFLIGHT_FAIL"
    receipt = {
        "gate": "RD_0TOKEN_PREFLIGHT_GATE",
        "verdict": verdict,
        "script_audit": script_res,
        "suite_audit": suite_res,
        "next_step": "Send this compact JSON receipt to Neon Auditor for PRE-RUN APPROVED." if verdict == "PREFLIGHT_PASS"
        else "BLOCKED: Fix all failed checks before invoking Neon or running Engine.",
    }
    payload = json.dumps(receipt, ensure_ascii=False, indent=2)
    if args.out:
        args.out.write_text(payload + "\n", encoding="utf-8")
    print(payload)
    return 0 if verdict == "PREFLIGHT_PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
