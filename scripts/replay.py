"""Run the offline analysis from any working directory."""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    for command in [
        ["src/rd_preflight_gate.py", "--script", "src/l1_sph_scrap_screener.py"],
        ["data/synthetic_demo/demo.py"],
        ["scripts/reproduce_all_figures.py"],
        ["-m", "unittest", "discover", "-s", "tests", "-v"],
    ]:
        subprocess.run([sys.executable, "-B", *command], cwd=ROOT, check=True)
