"""Проверки распределения материалов без запуска OpenFOAM."""

from pathlib import Path
import tempfile
import unittest

from materials import fiber_field, fluid_options, validate_material, write_fluids


class FluidTests(unittest.TestCase):
    def setUp(self):
        self.config = dict(RESIN=dict(rho=1000, mu=.1), AIR=dict(rho=1.18635, mu=1.8e-5))

    def test_inputs(self):
        self.assertIsNone(fluid_options({}))
        self.assertEqual(fluid_options(self.config)["temperature"], 300)
        for bad in ({"AIR": None}, {"RESIN": dict(rho=1000, mu=0)},
                    {"AIR": dict(rho=float("nan"), mu=.1)}, {"TEMPERATURE": -1},
                    {"TEMPERATURE": True}, {"TEMPERATURE": float("inf")}):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                fluid_options({**self.config, **bad})

    def test_fields(self):
        with tempfile.TemporaryDirectory() as work:
            case = Path(work)
            constant = case / "constant"
            constant.mkdir()
            options = fluid_options(dict(self.config, TEMPERATURE=393.15))
            write_fluids(case, {"walls": "wall", "sides": "empty"}, options)
            common = (constant / "thermophysicalProperties").read_text()
            self.assertIn("phases (resin air);", common)
            self.assertIn("pMin [1 -1 -2 0 0 0 0] 0;", common)
            for phase in ("air", "resin"):
                text = (constant / f"thermophysicalProperties.{phase}").read_text()
                self.assertIn("equationOfState rhoConst;", text)
                self.assertIn("transport const;", text)
                for key in ("mu", "rho"):
                    self.assertIn(f"{key} {options[phase][key]};", text)
            for name in ("T", "T.air", "T.resin"):
                text = (case / "0" / name).read_text()
                self.assertIn("internalField uniform 393.15;", text)
                self.assertIn("sides { type empty; }", text)


class ZoneTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.mesh = Path(tmp.name)
        self.materials = {
            "a": dict(K1=1e-9, K2=1e-10, angle=0, porosity=.4),
            "b": dict(K1=1e-9, K2=1e-10, angle=90, porosity=.6),
        }

    def generate(self, **zones):
        text = "\n".join(
            f"{name} {{ type cellZone; cellLabels List<label> {len(ids)}("
            + " ".join(map(str, ids)) + "); }" for name, ids in zones.items())
        (self.mesh / "cellZones").write_text(text)
        validate_material(self.materials)
        return fiber_field(self.mesh, "cells: 4\n2 solution directions (1 1 0)", self.materials)

    def test_interleaved(self):
        self.assertEqual(self.generate(b=[3, 1], a=[2, 0]),
                         "nonuniform List<scalar>\n4\n(\n0.6\n0.4\n0.6\n0.4\n)")

    def test_uniform(self):
        self.materials["b"]["porosity"] = .4
        self.assertEqual(self.generate(a=[0, 1], b=[2, 3]), "uniform 0.6")
        del self.materials["b"]
        self.assertEqual(self.generate(a=range(4)), "uniform 0.6")

    def test_channel_without_fibers(self):
        self.materials["a"]["porosity"] = 1.0
        self.assertEqual(self.generate(a=[0, 1], b=[2, 3]),
                         "nonuniform List<scalar>\n4\n(\n0\n0\n0.4\n0.4\n)")
        for value in (0, -0.01, 1.001, True):
            self.materials["a"]["porosity"] = value
            with self.assertRaises(ValueError):
                validate_material(self.materials)

    def test_bad_zones(self):
        for zones in (dict(a=[0, 1], b=[1, 2, 3]), dict(a=[0], b=[2, 3]),
                      dict(a=[0, 1, 2, 3]), dict(a=[0, 1], b=[2, 4]),
                      dict(a=[0, 0, 1], b=[2, 3]), dict(a=[], b=range(4))):
            with self.subTest(zones=zones), self.assertRaises(ValueError):
                self.generate(**zones)

    def test_invalid_second_material(self):
        self.materials["b"]["K1"] = 0
        with self.assertRaisesRegex(ValueError, "b:"):
            self.generate(a=[0, 1], b=[2, 3])


if __name__ == "__main__":
    unittest.main()
