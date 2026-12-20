"""Проверки численных настроек без WSL."""

from pathlib import Path
import tempfile
import unittest

from numerics import validate_numerics, write_numerics, write_schedule


class NumericsTests(unittest.TestCase):
    def setUp(self):
        self.config = {
            "FLOW_MODEL": "Darcy",
            "TIME": dict(end_time=1, delta_t=.1, adaptive=False),
            "OUTPUT": dict(mode="time", interval=.3),
            "PIMPLE": dict(outer_correctors=15, momentum_predictor=False),
        }

    def test_partial_and_absent(self):
        self.assertIsNone(validate_numerics({"MESH": "a.msh"}))
        for key in self.config:
            with self.subTest(key=key), self.assertRaises(ValueError):
                validate_numerics({k: v for k, v in self.config.items() if k != key})

    def test_schedule(self):
        t = self.config["TIME"]
        output = self.config["OUTPUT"]
        self.assertEqual(write_schedule(t, output), ("timeStep", 3))
        self.assertEqual(write_schedule(dict(t, adaptive=True), output), ("adjustableRunTime", .3))
        self.assertEqual(write_schedule(t, dict(mode="steps", interval=7)), ("timeStep", 7))

    def test_invalid(self):
        invalid = [
            ("TIME", dict(delta_t=0)), ("TIME", dict(adaptive=True)),
            ("TIME", dict(adaptive=True, max_delta_t=.05)),
            ("TIME", dict(max_alpha_co=float("nan"))), ("TIME", dict(max_co=-1)),
            ("TIME", dict(adaptive="yes")), ("OUTPUT", dict(interval=.23)),
            ("OUTPUT", dict(mode="steps", interval=1.5)), ("OUTPUT", dict(mode="minutes")),
            ("STOP", dict(full_value=1)), ("STOP", dict(min_grad_alpha=-1)),
            ("PIMPLE", dict(outer_correctors=0)), ("PIMPLE", dict(correctors=True)),
            ("PIMPLE", dict(non_orthogonal_correctors=-1)), ("PIMPLE", dict(nUCorrectors=1)),
            ("VOF", dict(alpha_subcycles=0)), ("VOF", dict(c_alpha=-1)),
            ("SOLVERS", dict(pressure_tolerance=float("inf"))),
            ("SOLVERS", dict(pressure_max_iter=0)),
        ]
        for key, update in invalid:
            data = {**self.config, key: {**self.config.get(key, {}), **update}}
            with self.subTest(key=key, update=update), self.assertRaises(ValueError):
                validate_numerics(data)
        with self.assertRaises(ValueError):
            validate_numerics(dict(self.config, FLOW_MODEL="Original"))

    def test_fixed(self):
        with tempfile.TemporaryDirectory() as work:
            case = Path(work)
            write_numerics(case, validate_numerics(self.config))
            control = (case / "system/controlDict").read_text()
            solution = (case / "system/fvSolution").read_text()
            self.assertIn("adjustTimeStep no;", control)
            self.assertIn("writeInterval 3;", control)
            self.assertIn("maxAlphaCo 0.3;", control)
            self.assertIn("fullValue 0.999;", control)
            self.assertIn("flowModel Darcy;", solution)
            self.assertIn("nUCorrectors 0;", solution)
            self.assertNotIn("ResidualControl", solution)
            self.assertNotIn("smoothSolver", solution)
            self.assertIn("ddt(U) steadyState;", (case / "system/fvSchemes").read_text())
            self.assertIn("value (0 0 0);", (case / "constant/g").read_text())
            self.assertIn("laminar;", (case / "constant/turbulenceProperties").read_text())

    def test_overrides(self):
        cfg = self.config
        cfg["FLOW_MODEL"] = "Brinkman"
        cfg["TIME"].update(adaptive=True, max_delta_t=.2)
        cfg["STOP"] = dict(full_value=None, min_grad_alpha=1e-5)
        cfg["PIMPLE"].update(momentum_predictor=True, non_orthogonal_correctors=1)
        cfg["SOLVERS"] = dict(pressure_max_iter=500)
        cfg["VOF"] = dict(c_alpha=0, alpha_subcycles=4)
        with tempfile.TemporaryDirectory() as work:
            case = Path(work)
            write_numerics(case, validate_numerics(cfg))
            control = (case / "system/controlDict").read_text()
            solution = (case / "system/fvSolution").read_text()
            for item in ("fullValue 2;", "minGradAlphaValue 1e-05;", "maxDeltaT 0.2;",
                         "writeControl adjustableRunTime;"):
                self.assertIn(item, control)
            for item in ("flowModel Brinkman;", "solver smoothSolver;", "maxIter 500;",
                         "nNonOrthogonalCorrectors 1;", "nAlphaSubCycles 4;", "cAlpha 0;",
                         "nAlphaCorr 1;", "tolerance 1e-10;"):
                self.assertIn(item, solution)


if __name__ == "__main__":
    unittest.main()
