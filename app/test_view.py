"""Проверки геометрии, интерполяции и управления просмотром без WSL и окна."""

import contextlib
import io
from pathlib import Path
import tempfile
import unittest

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from view import Results, Surface, Viewer, scalar_field


class ViewTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name) / "results"
        # Две ячейки шириной 1 и 2 мм. Правая ячейка имеет номер 0.
        mesh = self.folder / "constant/polyMesh"
        mesh.mkdir(parents=True)
        for name, body in {
            "points": "12(" + " ".join(f"({x} {y} {z})" for z in [0, .001]
                                       for y in [0, .001] for x in [0, .001, .003]) + ")",
            "faces": "4(4(0 3 4 1) 4(7 8 11 10) 4(1 4 5 2) 4(6 7 10 9))",
            "owner": "4(1 0 0 1)",
            "boundary": "1(planes {type empty; nFaces 4; startFace 0;})",
        }.items():
            (mesh / name).write_text("FoamFile {format ascii;}\n" + body, encoding="ascii")
        (self.folder / "system").mkdir()
        (self.folder / "system/fvSolution").write_text("PIMPLE {flowModel Brinkman;}")
        (self.folder / "log.RTMFoam").write_text(
            "Time = 1e-5\nExecutionTime = 1 s\nTime = 0.1\nExecutionTime = 1.23 s\n"
            "Time = 0.11\nExecutionTime = 2.5 s\nEnd\n")
        for t, field in [("0", "uniform 0"), ("1e-5", "nonuniform List<scalar> 2(0 1)"),
                         ("0.1", "uniform 1")]:
            (self.folder / t).mkdir()
            (self.folder / t / "alpha.resin").write_text(f"internalField {field};")
        (self.folder / "0/fiberVolFraction").write_text("internalField nonuniform List<scalar> 2(.4 .6);")

    def test_summary_and_order(self):
        r = Results.load(self.folder)
        self.assertEqual((r.model, r.steps, r.end, r.cpu), ("Brinkman", 3, .11, 2.5))
        self.assertEqual([t for t, _ in r.frames], [0, 1e-5, .1])
        np.testing.assert_allclose(r.surface.centers, [[2, .5], [.5, .5]])
        np.testing.assert_allclose(r.surface.areas, [2, 1])

    def test_filling_weighted_by_porosity_and_area(self):
        r = Results.load(self.folder)
        # 0,4 × 1 / (0,4 × 1 + 0,6 × 2) = 25%.
        for i, expected in enumerate([0, 25, 100]):
            self.assertAlmostEqual(r.surface.filling(r.alpha(i)), expected)

    def test_linear_front(self):
        r = Results.load(self.folder)
        ax = Figure().subplots()
        self.assertIsNone(r.surface.contour(ax, r.alpha(0)))
        self.assertIsNone(r.surface.contour(ax, r.alpha(2)))
        # α = 0,5 посередине между центрами с координатами 0,5 и 2 мм.
        path = r.surface.contour(ax, r.alpha(1)).get_paths()[0]
        np.testing.assert_allclose(path.vertices[:, 0], 1.25)
        self.assertAlmostEqual(path.get_extents().height, 1)

    def test_triangles_preserve_boundary(self):
        xy = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], dtype=float)
        surface = Surface(xy, [[0, 1, 2], [0, 3, 2]], np.ones(2))
        np.testing.assert_allclose(surface.areas, [.5, .5])
        front = surface.contour(Figure().subplots(), np.array([1., 0.]))
        p = front.get_paths()[0].vertices
        np.testing.assert_allclose(p[:, 0], p[:, 1], atol=1e-12)
        self.assertAlmostEqual(np.ptp(p[:, 1]), 1)

    def test_no_results_and_prepare(self):
        with self.assertRaisesRegex(ValueError, "solve"):
            Results.load(self.folder / "absent")
        (self.folder / "1e-5").rename(self.folder / "ignored")
        (self.folder / "0.1").rename(self.folder / "ignored2")
        with self.assertRaisesRegex(ValueError, "OUTPUT"):
            Results.load(self.folder)

    def test_bad_field(self):
        path = self.folder / "1e-5/alpha.resin"
        for field in ("uniform nan", "nonuniform List<scalar> 2(1)", "nonuniform List<scalar> 1(1)"):
            path.write_text(f"internalField {field};")
            with self.assertRaises(ValueError):
                scalar_field(path, 2)
        path.rename(self.folder / "missing")
        with self.assertRaisesRegex(ValueError, "кадр"):
            Results.load(self.folder)

    def test_playback(self):
        fig = Figure(figsize=(11, 7))
        FigureCanvasAgg(fig)
        v = Viewer(fig, Results.load(self.folder))
        v.toggle()
        v.advance()
        self.assertEqual((v.index, v.fill.get_text(), v.time.get_text()), (1, "25.00 %", "1e-05 с"))
        self.assertIsNotNone(v.front)
        v.toggle()
        v.advance()
        self.assertEqual(v.index, 1)
        v.change_speed()
        self.assertEqual(v.timer.interval, 250)
        v.toggle()
        v.advance()
        self.assertFalse(v.playing)
        self.assertIsNone(v.front)
        self.assertEqual(v.index, 2)
        v.toggle()
        self.assertEqual(v.index, 0)
        v.seek(1)
        self.assertFalse(v.playing)
        self.assertEqual(v.slider.val, 1)
        (self.folder / "0.1/alpha.resin").write_text("internalField uniform nan;")
        with contextlib.redirect_stderr(io.StringIO()):
            v.seek(2)
        self.assertEqual((v.index, v.slider.val), (1, 1))
        self.assertIn("Ошибка", v.counter.get_text())
