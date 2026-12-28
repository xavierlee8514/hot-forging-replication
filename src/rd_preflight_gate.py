"""Check solver inputs, contact settings and starter diagnostics."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
import sys

FORBIDDEN_ORACLE_PATTERNS = [
    ("commercial_key_input", re.compile(r"['\"][^'\"]*\.KEY['\"]", re.IGNORECASE)),
    ("commercial_db_input", re.compile(r"['\"][^'\"]*\.DB['\"]", re.IGNORECASE)),
    ("commercial_readback_json", re.compile(r"readback\.json|s3-media-readback", re.IGNORECASE)),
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
    code_lines: dict[int, list[str]] = {}
    for tok in tokenize.generate_tokens(io.StringIO(src).readline):
        ttype, tstr, (sline, _), _, _ = tok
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
        # The literal denylist is itself a protective declaration.
        if "".join(toks).strip() == 'ORACLE_FORBIDDEN_SUFFIXES=(".key",".db")':
            continue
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


def scan_suite(suite_root: Path, *, deck: Path | None = None) -> dict[str, object]:
    if deck is None:
        decks = set(suite_root.rglob("*_0000.rad"))
        decks.update(log.with_suffix(".rad") for log in suite_root.rglob("*_0000.out"))
    else:
        decks = {deck}
    cases = []
    all_ok = bool(decks)
    for rad_path in sorted(decks):
        case_name = rad_path.stem.removesuffix("_0000")
        st_out = rad_path.with_suffix(".out")
        txt_out = st_out.read_text(encoding="ascii", errors="ignore").upper() if st_out.is_file() else ""
        n_err = max(len(re.findall(r"ERROR ID\s*:", txt_out)),
                    max(map(int, re.findall(r"(\d+)\s+ERROR\(S\)", txt_out)), default=0))
        is_engine_log = bool(re.search(r"\b(?:OPENCOURANT|OPENRADIOSS|RADIOSS)\s+ENGINE\b|\bENGINE\s+RUNNING\b", txt_out))
        has_starter_marker = bool(
            re.search(
                r"\b(?:OPENCOURANT|OPENRADIOSS|RADIOSS)\s+STARTER\b|\bSTARTER\s+RUNNING\b|\bSTARTER\b[^\n]*\bSUMMARY\b",
                txt_out,
            )
        )
        normal = re.search(r"\bNORMAL TERMINATION\b", txt_out)
        summary = re.search(r"\bSTARTER\b[^\n]*\bSUMMARY\b|ERROR\(S\) SUMMARY|\d+\s+WARNING\(S\)", txt_out)
        zero_errors = re.search(r"\b0\s+ERROR\(S\)", txt_out)
        complete = bool(has_starter_marker and not is_engine_log and zero_errors and (normal or summary))
        if re.search(r"\b(?:ABNORMAL TERMINATION|FATAL ERROR|NOT NORMAL TERMINATION|TERMINATION WITH ERROR)", txt_out):
            complete = False
        n_w343 = len(re.findall(r"WARNING ID\s*:\s*343", txt_out))
        incompat = "TRUE INCOMPATIBLE KINEMATIC" in txt_out and "NO TRUE INCOMPATIBLE" not in txt_out

        rad_txt = rad_path.read_text(encoding="ascii", errors="ignore") if rad_path.is_file() else ""
        lines = [line.strip() for line in rad_txt.upper().splitlines()
                 if line.strip() and not line.lstrip().startswith(("#", "$"))]
        headers = {line.split()[0] for line in lines if line.startswith("/")}
        required = ("/RBODY/", "/BCS/", "/INIVEL/", "/INTER/TYPE7/")
        missing = [card for card in required if not any(
            h.startswith(card) and h.rstrip("/").split("/")[-1].isdigit() for h in headers)]
        has_impdisp = any(h.startswith("/IMPDISP/") for h in headers)
        has_inivel = "/INIVEL/" not in missing
        sph_order_ok = False
        for i, line in enumerate(lines):
            if not re.fullmatch(r"/PROP/SPH/\d+", line):
                continue
            if i + 3 >= len(lines) or any(row.startswith("/") for row in lines[i+1:i+4]):
                sph_order_ok = False
                break
            sph_order_ok = lines[i+3].split()[0] == "1"
            if not sph_order_ok:
                break

        ok = complete and not missing and not n_err and not n_w343 and not incompat and sph_order_ok and not has_impdisp
        all_ok = all_ok and ok
        cases.append({
            "case": case_name,
            "complete": complete,
            "missing_cards": missing,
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
    ap.add_argument("--suite-dir", type=Path, help="Directory containing *_0000.rad and Starter *_0000.out")
    ap.add_argument("--out", type=Path, help="Optional compact JSON receipt output path")
    args = ap.parse_args(argv)

    script_res = scan_script(args.script.resolve())
    if args.suite_dir is None:
        print(json.dumps(dict(scope="script only", **script_res), indent=2))
        return 0 if script_res["pass"] else 2
    suite_res = scan_suite(args.suite_dir.resolve())
    verdict = "PREFLIGHT_PASS" if (script_res["pass"] and suite_res["all_pass"]) else "PREFLIGHT_FAIL"
    receipt = {
        "gate": "RD_PREFLIGHT_GATE",
        "verdict": verdict,
        "script_audit": script_res,
        "suite_audit": suite_res,
    }
    payload = json.dumps(receipt, ensure_ascii=False, indent=2)
    if args.out:
        args.out.write_text(payload + "\n", encoding="utf-8")
    print(payload)
    return 0 if verdict == "PREFLIGHT_PASS" else 2


if __name__ == "__main__":
    raise SystemExit(main())
