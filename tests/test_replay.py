import json
from pathlib import Path
import sys
import tempfile
import unittest
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import rd_preflight_gate as audit
import l1_sph_scrap_screener as screen

class Replay(unittest.TestCase):
    def test_guard_and_input(self):
        with tempfile.TemporaryDirectory() as work:
            f=Path(work)/'driver.py'
            f.write_text('ORACLE_FORBIDDEN_SUFFIXES = (".key", ".db")\n')
            self.assertTrue(audit.scan_script(f)['pass'])
            with f.open('a') as out:
                out.write('path = "x.key"\n')
            self.assertFalse(audit.scan_script(f)['pass'])
            with self.assertRaises(ValueError):
                screen.validate_no_oracle_inputs([f.with_suffix('.db')])

    def test_replay(self):
        for d in (ROOT/'data').glob('exp3[b-c]*'):
            def read(pattern):
                return json.loads(next(d.glob(pattern)).read_text(encoding='utf-8-sig'))
            for case in read('*matrix.json')['cases']:
                name=case['case_id']
                with np.load(d/(name+'.npz')) as snap:
                    self.assertEqual(snap['xyz'].shape,(len(snap['density']),3))
                    self.assertTrue(np.isfinite(snap['xyz']).all())
                    self.assertTrue((snap['density']>0).all())
                    if 'metrics' in case:
                        metrics=case['metrics']
                        target=metrics['vtk_gap_mm']
                        regions=[dict(name=n,min_fill_ratio=read('fill.json')['values'][0]) for n in metrics['regions']]
                        result=screen.evaluate_screening_gates(metrics,read('press.json'),read('gate_cfg.json'),regions)
                        self.assertEqual(result['verdict'],case['predicted'])
                    else:
                        target=read(name+'_report.json')['defect_signatures_at_gap6']['vtk_gap_mm']
                    self.assertAlmostEqual(float(snap['gap']),target,places=3)
                    self.assertEqual(case['predicted'],case['expected'])

    def test_starter_pair_required(self):
        deck = """/PROP/SPH/2
Title
0.1 0.5
1 3.0
/RBODY/1
/BCS/1
/INIVEL/TRA/1
/INTER/TYPE7/1
"""
        with tempfile.TemporaryDirectory() as temp:
            directory = Path(temp)
            rad = directory / "case_0000.rad"
            log = rad.with_suffix(".out")
            rad.write_text(deck)
            self.assertFalse(audit.scan_suite(directory)["all_pass"])
            for text in ["", "STARTER", "STARTER SUMMARY", "3 ERROR(S)", "3 ERROR(S)\nNORMAL TERMINATION",
                         "ERROR ID : 1\nNORMAL TERMINATION", "WARNING ID : 343\nNORMAL TERMINATION"]:
                log.write_text(text)
                self.assertFalse(audit.scan_suite(directory)["all_pass"])
            log.write_text("0 ERROR(S)\nNORMAL TERMINATION")
            self.assertTrue(audit.scan_suite(directory)["all_pass"])
            log.write_text("STARTER SUMMARY\n0 ERROR(S)\n4 WARNING(S)")
            self.assertTrue(audit.scan_suite(directory)["all_pass"])
            for header in ["/PROP/SPH/2", "/RBODY/1", "/BCS/1", "/INIVEL/TRA/1", "/INTER/TYPE7/1", "1 3.0"]:
                rad.write_text(deck.replace(header, ""))
                self.assertFalse(audit.scan_suite(directory)["all_pass"], header)
            rad.write_text(deck.replace("1 3.0", "2 3.0"))
            self.assertFalse(audit.scan_suite(directory)["all_pass"])

    def test_finish_gate_replay(self):
        directory = next((ROOT / "data").glob("exp3b_v3*"))
        gates = json.loads((directory / "exp3b_v3_frozen_gates.json").read_text())
        cases = json.loads(next(directory.glob("*matrix.json")).read_text())["cases"]
        self.assertEqual(len(cases), 4)
        for row in cases:
            passed = all(row[key] >= limit for key, limit in gates["minimum"].items())
            passed &= all(row[key] <= limit for key, limit in gates["maximum"].items())
            verdict = "PASS_TO_DEFORM" if passed else "REJECT_SCRAP"
            self.assertEqual(verdict, row["predicted"])
            self.assertEqual(verdict, row["expected"])

    def test_paired_error(self):
        pairs = np.loadtxt(next((ROOT / "data").rglob("exp2_paired_comparison.csv")),
                           delimiter=",", skiprows=1)
        gap, gold, sph, residual, ape = pairs.T
        np.testing.assert_array_equal(gap, np.arange(18, 5, -2))
        np.testing.assert_allclose(sph - gold, residual)
        np.testing.assert_allclose(100 * abs(residual / gold), ape)
        self.assertAlmostEqual(ape.mean(), 2.5419, places=4)
