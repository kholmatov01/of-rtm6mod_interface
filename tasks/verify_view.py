"""Интеграционная проверка просмотра на временных копиях трёх задач из Windows."""

from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

ROOT = Path(__file__).resolve().parent
APP = ROOT.parent / "app"
sys.path.insert(0, str(APP))
from view import Results, Viewer


# Изменения касаются только временных копий. Даём фронту пройти несколько ячеек
# у узкого входа и пересечь границу материалов x = 15 мм в двухзонном случае.
OVERRIDES = {
    "channel": "",
    "channel_small": """
TIME.update(end_time=0.05, delta_t=0.001)
OUTPUT.update(interval=10)
""",
    "channel_two": """
INITIAL["alpha"] = 0.0
TIME = dict(end_time=0.08, delta_t=1e-7, adaptive=True, max_delta_t=0.001, max_co=0.15)
OUTPUT = dict(mode="time", interval=0.01)
PIMPLE["outer_correctors"] = 15
""",
}


def solve(name, task):
    mesh = name + ".msh"
    shutil.copyfile(ROOT / name / mesh, task / mesh)
    cfg = (ROOT / name / "config.py").read_text(encoding="utf-8")
    (task / "config.py").write_text(cfg + "\n" + OVERRIDES[name], encoding="utf-8")
    command = [sys.executable, "-X", "utf8", str(APP / "run.py"), "--task", task.name, "--mode", "solve"]
    proc = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(proc.stdout[-2000:].decode(errors="replace"))


def verify(name, folder):
    data = Results.load(folder)
    mesh = data.surface
    assert data.model == "Darcy" and data.steps and data.cpu is not None
    assert np.isclose(data.end, data.frames[-1][0]) and np.isclose(mesh.areas.sum(), 360)
    fig = Figure(figsize=(11, 7))
    FigureCanvasAgg(fig)
    viewer = Viewer(fig, data)
    assert viewer.front is None and np.max(data.alpha(0)) == 0
    fill = []
    bounds = []
    for i, (t, _) in enumerate(data.frames):
        viewer.seek(i)
        assert viewer.index == i
        alpha = viewer.field.get_array()
        x = mesh.centers[:, 0]
        # Независимый расчёт по равным ячейкам тестовых каналов.
        porosity = np.where(x < 15, 0.4, 0.6) if name == "channel_two" else np.full(len(x), 0.5)
        fraction = np.average(alpha, weights=porosity)
        assert np.isclose(mesh.filling(alpha), 100 * fraction)
        assert viewer.fill.get_text() == f"{100 * fraction:.2f} %"
        fill.append(float(fraction))
        if viewer.front is not None:
            box = viewer.front.get_paths()[0].get_extents()
            bounds.append(box)
            assert 0 <= box.xmin <= box.xmax <= 30.00001
            assert -1e-6 <= box.ymin <= box.ymax <= 12.00001
            if name in ("channel", "channel_two"):
                assert box.width < 1e-3 and np.isclose(box.height, 12)
                # Центр изолинии и эквивалентная по объёму длина могут
                # различаться внутри одной ячейки (шаг по X равен 1 мм).
                assert abs(box.xmin - 30 * np.mean(alpha)) < 1
        if name == "channel_small":
            # Q = 40 мм³/с, объём пор 30 × 12 × 1 × 0,5 мм³.
            assert np.isclose(fraction, t * 40 / 180, rtol=0.01, atol=1e-10)
    assert np.all(np.diff(fill) > 0) and bounds
    last = bounds[-1]
    print(f"{name}: {len(fill)} кадров, {data.steps} шагов, {fill[-1]*100:.5f} %, "
          f"X = {last.xmin:.5f}…{last.xmax:.5f} мм, Y = {last.ymin:.5f}…{last.ymax:.5f} мм")
    if name == "channel":
        assert len(bounds) == 5 and abs(last.xmin - 14.14) < 0.1
    elif name == "channel_two":
        assert any(b.xmax < 15 for b in bounds) and last.xmin > 15
    else:
        assert 0.25 < last.xmax < 3 and last.height < 10
    viewer.seek(0)
    assert viewer.front is None and viewer.index == 0


if __name__ == "__main__":
    for name in OVERRIDES:
        print(f"Проверка {name}…", flush=True)
        with tempfile.TemporaryDirectory(dir=ROOT, prefix=".verify-view-") as tmp:
            task = Path(tmp)
            solve(name, task)
            verify(name, task / "results")
