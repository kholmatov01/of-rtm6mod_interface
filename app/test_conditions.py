"""Проверки условий без WSL и OpenFOAM."""

from pathlib import Path
import tempfile
import unittest

from conditions import check_patches, condition_options, patch_fields, write_conditions
from materials import prepare_boundary


class ConditionsTest(unittest.TestCase):
    def setUp(self):
        self.initial = dict(velocity=(0, 0), pressure=100000, alpha=0)
        self.bc = {
            "feed": dict(type="velocity_inlet", velocity=(.01, 0), alpha=1),
            "vent": dict(type="pressure_outlet", pressure=100000),
            "edge": dict(type="slip"),
            "top": dict(type="empty"),
            "bottom": dict(type="empty"),
        }
        self.cfg = dict(INITIAL=self.initial, BOUNDARIES=self.bc)

    def test_bad_values(self):
        for name, value in (("alpha", 1.1), ("alpha", {"layer": -1}), ("pressure", 0),
                            ("velocity", (1,)), ("velocity", (0, float("nan")))):
            with self.subTest(name=name), self.assertRaises(ValueError):
                condition_options(dict(self.cfg, INITIAL={**self.initial, name: value}))
        for invalid in (dict(type="flow_rate_inlet", flow_rate=-1, alpha=1),
                        dict(type="pressure_inlet", pressure=120000),
                        dict(type="slip", velocity=(0, 0)), dict(type="other")):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                condition_options(dict(self.cfg, BOUNDARIES={**self.bc, "feed": invalid}))

    def test_legacy_and_conflict(self):
        self.assertIsNone(condition_options(dict(EMPTY_PATCH="sides")))
        with self.assertRaises(ValueError):
            condition_options(dict(self.cfg, EMPTY_PATCH="feed"))
        with self.assertRaises(ValueError):
            condition_options(dict(INITIAL=self.initial))

    def test_missing_pressure_and_unknown_names(self):
        del self.bc["vent"]
        with self.assertRaises(ValueError):
            condition_options(self.cfg)
        with self.assertRaisesRegex(ValueError, "missing"):
            check_patches({"missing": "patch"}, self.bc)

    def test_multiple_inlets_outlets(self):
        self.bc["feed2"] = dict(type="pressure_inlet", pressure=120000, alpha=.7)
        self.bc["vent2"] = dict(type="pressure_outlet", pressure=110000)
        self.initial["alpha"] = {"b": 0, "a": 1}
        options = condition_options(self.cfg)
        with tempfile.TemporaryDirectory() as work:
            case = Path(work)
            mesh = case / "constant/polyMesh"
            mesh.mkdir(parents=True)
            (mesh / "cellZones").write_text("a { cellLabels 2(1 3); }\nb { cellLabels 2(0 2); }")
            (mesh / "boundary").write_text("\n".join(f"{p} {{ type patch; }}" for p in self.bc))
            patches = prepare_boundary(mesh, options.pop("empty_patch"))
            write_conditions(case, patches, "cells: 4\n2 solution directions (1 1 0)", **options)
            alpha = (case / "0/alpha.resin").read_text()
            self.assertIn("(\n0\n1\n0\n1\n)", alpha)
            self.assertIn("feed2 { type fixedValue; value uniform 0.7; }", alpha)
            self.assertIn("vent2 { type zeroGradient; }", alpha)
            self.assertEqual(alpha.count("type empty;"), 2)
            self.assertIn("value uniform (0.01 0 0)", (case / "0/U").read_text())
            self.assertIn("internalField uniform 0;", (case / "0/cure").read_text())

    def test_pressure_and_flux(self):
        for name in ("edge", "feed"):
            self.assertEqual(patch_fields(self.bc[name])["p_rgh"], "fixedFluxPressure")
        for p in ("p", "p_rgh"):
            self.assertEqual(patch_fields(self.bc["vent"])[p], "fixedValue; value uniform 100000")


if __name__ == "__main__":
    unittest.main()
