"""Проверки экспорта и замены результатов в изолированных папках."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from mesh import export_case
from run import publish


class LaunchTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.case = root / "case"
        self.results = root / "results"
        self.results.mkdir()
        (self.results / "old-data").write_bytes(b"old")
        self.new = root / "stage" / "new"
        self.new.parent.mkdir()
        for name in ("constant/polyMesh/points", "system/controlDict", "0/U",
                     "1e-07/U", "0.001/uniform/time", "log.RTMFoam"):
            f = self.case / name
            f.parent.mkdir(exist_ok=True, parents=True)
            f.write_bytes(name.encode())

    def test_export_and_replace(self):
        export_case(self.case, self.new, True)
        publish(self.new, self.results)
        self.assertFalse((self.results / "old-data").exists())
        for src in self.case.rglob("*"):
            if src.is_file():
                self.assertEqual(src.read_bytes(), (self.results / src.relative_to(self.case)).read_bytes())

    def test_corrupted_transfer(self):
        def corrupt(src, dst):
            Path(dst).write_bytes(b"x" * Path(src).stat().st_size)

        with patch("mesh.shutil.copyfile", side_effect=corrupt), self.assertRaises(OSError):
            export_case(self.case, self.new, True)
        self.assertEqual((self.results / "old-data").read_bytes(), b"old")

    def test_rollback(self):
        # Если staging-папка недоступна, возвращаем старую на её место.
        with self.assertRaises(OSError):
            publish(self.new, self.results)
        self.assertEqual((self.results / "old-data").read_bytes(), b"old")

    def test_partial_prepare(self):
        export_case(self.case, self.new, False)
        self.assertFalse((self.new / "system").exists())
        self.assertTrue((self.new / "constant/polyMesh/points").exists())


if __name__ == "__main__":
    unittest.main()
